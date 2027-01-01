"""Autonomous applier for cross-check verdicts (the trust model's write side).

The cross-check engine (``.claude/workflows/cross-check.js``) re-verifies each
``functional_claim`` against its cited primary source and emits a verdict per claim
(see its ``VERDICT_SCHEMA``). This tool executes those verdicts against the canonical
part JSONs, turning ``analysis_status`` / ``cross_checked`` / ``confidence`` /
``usefulness`` into *earned* state instead of asserted labels. See the trust model in
``guides/CLAIM-MODEL.md``.

Guardrails (git is the only undo; *never destroy, always supersede*):

* **none / fix_metadata** -> in-place, reversible. A confirmed claim becomes
  ``verified`` and its quote is upgraded to the verbatim primary sentence the verifier
  read (``quote_source="primary"``); ``fix_metadata`` also re-points a wrong
  pmid/doi/section that the verifier corrected.
* **supersede** -> a NEW claim (``<id>__v2``) carrying the corrected label/value AND
  its own primary quote supersedes the old; the old is RETAINED, ``flagged`` and
  ``superseded_by`` the new (auditable in the data, not just in git). If the proposed
  correction can't be parsed into a clean label/value, it safely falls back to
  ``downgrade_comment`` rather than write a guess.
* **downgrade_comment** -> keep the claim, lower ``confidence``, attach the
  uncertainty note as ``comment``; ``flagged``.
* **source unreachable** (``source_accessed`` abstract/inaccessible, not verified) ->
  ``sources-pending`` + a request is noted via
  ``plasmidpedia/sources/papers.py request`` (store-aware + self-pruning) so the same
  ``/open-requests`` -> ``/incoming`` loop unblocks it. This is the only human step.

Dry-run by default (mirrors ``author/merge_part.py``); ``--write`` applies. Stdlib only.
"""
from __future__ import annotations

import argparse
import copy
import datetime
import json
import subprocess
import sys
from pathlib import Path

from plasmidpedia.parts import part_file, write_part
from plasmidpedia.paths import ROOT

from plasmidpedia.author.merge_part import _fresh_id  # the one __vN claim-id convention


UNREACHABLE = {"abstract_only", "metadata_only", "inaccessible"}
SOURCE_FIELDS = {"pmid", "doi", "url", "section", "figure", "table", "page"}


# ----------------------------------------------------------------------------- io
def load_verdicts(path: Path) -> list[dict]:
    """Accept the workflow result in any of its shapes: a bare list, ``{verdicts}``,
    or the full task output ``{result: {verdicts}}``."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        if isinstance(data.get("verdicts"), list):
            return data["verdicts"]
        res = data.get("result")
        if isinstance(res, dict) and isinstance(res.get("verdicts"), list):
            return res["verdicts"]
    raise SystemExit(f"no verdicts array found in {path}")


# ------------------------------------------------------------------- field helpers
def _parse_field(field: str | None) -> tuple[str | None, str | None]:
    """Map a verdict ``proposed_change.field`` to a (root, key) we can safely set.
    root is 'source' or 'value'; unknown shapes return (None, None)."""
    if not field:
        return (None, None)
    f = str(field).strip()
    for prefix, root in (("source.", "source"), ("value.", "value"),
                         ("claim_value.", "value")):
        if f.startswith(prefix):
            return (root, f[len(prefix):])
    if f in SOURCE_FIELDS or f in ("quote", "quote_source"):
        return ("source", f)
    return (None, None)


def _set_verified_quote(claim: dict, quote: str) -> None:
    """Upgrade a claim's quote to the verbatim primary sentence the verifier read."""
    src = claim.setdefault("source", {})
    src["quote"] = quote
    src["quote_source"] = "primary"


def _source_changes(change: dict) -> dict:
    """The source fields a verdict corrects, in any of the shapes verifiers use:
    ``{field, to}``, ``{"source.pmid": ...}`` or ``{"source": {...}}``."""
    out = {k: v for k, v in (change.get("source") or {}).items()} if isinstance(change.get("source"), dict) else {}
    out |= {k[len("source."):]: v for k, v in change.items() if k.startswith("source.")}
    root, key = _parse_field(change.get("field"))
    if root == "source" and change.get("to") is not None:
        out[key] = change["to"]
    if change.get("quote"):
        out["quote"] = change["quote"]
    return {k: v for k, v in out.items() if k in SOURCE_FIELDS | {"quote"} and isinstance(v, str)}


def _apply_source_fix(claim: dict, change: dict, evidence_quote: str = "") -> str | None:
    """Apply a source correction. A claim re-pointed to another paper keeps nothing of
    the old one: not its DOI, section or figure, and not a passage quoted from it.
    Returns a human note describing what changed, or None."""
    new = _source_changes(change)
    src = claim.setdefault("source", {})
    # filling in a missing DOI is not another paper; changing one that is there is
    if any(new.get(k) and src.get(k) and new[k] != src[k] for k in ("pmid", "doi")) \
            or ((new.get("pmid") or new.get("doi")) and not (src.get("pmid") or src.get("doi"))):
        claim["source"] = src = {}
        new.setdefault("quote", evidence_quote)
    if new.get("quote"):
        src["quote_source"] = "primary"
    src.update({k: v for k, v in new.items() if v})
    return ", ".join(f"source.{k}->{v}" for k, v in new.items() if k in SOURCE_FIELDS) or None


def _settle_quote(claim: dict, verdict: dict) -> None:
    """A passage the verifier did not find word for word in the paper is not shown as
    the paper's: the passage they did copy replaces it, or it is marked as our words."""
    src = claim.get("source") or {}
    if verdict.get("quote_check") == "verbatim_in_primary" or not src.get("quote"):
        return
    if verdict.get("evidence_quote"):
        _set_verified_quote(claim, verdict["evidence_quote"])
    elif verdict.get("source_accessed") == "full_text":
        src["quote_source"] = "catalog-doc"


def _corrected_label_value(claim: dict, change: dict) -> tuple[str, dict] | None:
    """Best-effort extraction of a corrected (label, value) from a supersede's
    free-form proposed_change. Returns None if nothing clean can be parsed (caller
    then falls back to downgrade_comment rather than writing a guess)."""
    label = change.get("new_label") or change.get("label")
    value = change.get("new_value")
    if value is None and isinstance(change.get("value"), dict):
        value = change["value"]
    base_value = dict(claim.get("value") or {})
    # A targeted value-field edit, e.g. {field: "value.Kd", to: "..."}.
    root, key = _parse_field(change.get("field"))
    if root == "value" and key and change.get("to") is not None:
        base_value[key] = change["to"]
        return (label or claim.get("label", ""), base_value)
    if label or value is not None:
        return (label or claim.get("label", ""),
                value if value is not None else base_value)
    return None


# ----------------------------------------------------------------------- requests
def _file_request(claim: dict, verdict: dict, *, write: bool, report: list) -> bool:
    """Note a request for an unreachable claim source, reusing the
    command ``papers request``. Returns True if a request was (or would be) filed."""
    src = claim.get("source") or {}
    pmid, doi = src.get("pmid"), src.get("doi")
    if not (pmid or doi):
        report.append("    (no pmid/doi on claim -> cannot file a paper request)")
        return False
    unblocks = f"{verdict['part']}/{verdict['claim_id']}"
    barrier = verdict.get("source_accessed") or "no-access"
    report.append(f"    -> wanted papers: unblocks {unblocks} "
                  f"({'pmid ' + pmid if pmid else 'doi ' + doi}, barrier {barrier})")
    if not write:
        return True
    cmd = [sys.executable, "-m", "plasmidpedia", "papers", "request",
           "--unblocks", unblocks, "--barrier", barrier]
    if pmid:
        cmd += ["--pmid", pmid]
    if doi:
        cmd += ["--doi", doi]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
    if res.returncode != 0:
        report.append(f"    ! the request failed: {res.stderr.strip()}")
        return False
    return True


# -------------------------------------------------------------------- core per-claim
def _annotate_axes(claim: dict, verdict: dict, date: str) -> None:
    """The always-applied orthogonal axes + re-typing (independent of correction)."""
    if verdict.get("usefulness"):
        claim["usefulness"] = verdict["usefulness"]
    if verdict.get("usefulness_rationale"):
        claim["usefulness_rationale"] = verdict["usefulness_rationale"]
    if verdict.get("recommended_confidence"):
        claim["confidence"] = verdict["recommended_confidence"]
    if verdict.get("claim_type_changed") and verdict.get("claim_type"):
        claim["type"] = verdict["claim_type"]
    claim["last_checked"] = date
    if verdict.get("source_accessed"):
        claim["source_read"] = {"full_text": "full_text", "abstract_only": "abstract"}.get(
            verdict["source_accessed"], "none")


def _verified_ok(verdict: dict) -> bool:
    """A claim can be marked verified only if the verifier confirmed it against the
    primary source AND captured a verbatim quote to satisfy the verified gate."""
    return bool(verdict.get("cross_checked")) and bool(verdict.get("evidence_quote"))


def _non_verified_status(verdict: dict, claim: dict, *, write: bool,
                         report: list, file_requests: bool) -> str:
    """Status for a claim that did not earn 'verified': sources-pending (+request) if
    the source was unreachable, else flagged."""
    if verdict.get("source_accessed") in UNREACHABLE:
        if file_requests:
            _file_request(claim, verdict, write=write, report=report)
        return "sources-pending"
    if verdict.get("verdict") == "confirmed":        # right, but read in a review only
        claim["comment"] = "Confirmed by the cited review; the primary paper has not been read."
        return "sources-pending"
    return "flagged"


def apply_verdict(rec: dict, verdict: dict, *, date: str, write: bool,
                  file_requests: bool, report: list):
    """Apply one verdict to its part record (mutated in place). Returns the outcome
    tag ('verified' / 'sources-pending' / 'flagged' / 'superseded') or ``False`` if
    the claim was not found. Appends human-readable lines to ``report``."""
    cid, action = verdict.get("claim_id"), verdict.get("correction_action") or "none"
    claim = next((c for c in rec.get("functional_claims") or [] if c.get("id") == cid), None)
    head = f"  {verdict['part']}/{cid} [{verdict.get('correction_action')}]"
    if claim is None:
        report.append(f"{head}: SKIP (claim id not found)")
        return False

    def status(of: dict) -> str:
        return _non_verified_status(verdict, of, write=write, report=report, file_requests=file_requests)

    _annotate_axes(claim, verdict, date)
    if action == "supersede":
        corrected = _corrected_label_value(claim, verdict.get("proposed_change") or {})
        if corrected:
            new, fixed = _supersede(rec, claim, verdict, corrected, status)
            report += [f"{head}: {fixed}"] * bool(fixed)
            report.append(f"{head}: superseded -> {new['id']} ({new['analysis_status']}); old flagged")
            return "superseded"
        action = "downgrade_comment"                # nothing clean to write: say so on the claim instead
        report.append(f"{head}: supersede had no parseable correction -> downgrade_comment")

    told, note = "", {"comment": verdict["uncertainty_note"]} if verdict.get("uncertainty_note") else {}
    if action == "fix_metadata":
        fixed = _apply_source_fix(claim, verdict.get("proposed_change") or {}, verdict.get("evidence_quote") or "")
        told = f"; {fixed}" if fixed else ""
        if not _verify(claim, verdict, status):
            if not fixed:
                _settle_quote(claim, verdict)
            claim |= note
    elif action == "downgrade_comment":
        _settle_quote(claim, verdict)
        claim |= note
        claim |= {"analysis_status": status(claim), "cross_checked": False}
        told = " (comment attached)"
    elif not _verify(claim, verdict, status) and claim["analysis_status"] == "flagged":
        claim |= note
    report.append(f"{head}: {claim['analysis_status']}{told}")
    return claim["analysis_status"]


def _verify(claim: dict, verdict: dict, status) -> bool:
    """Mark the claim verified, with the passage the verifier copied, when the verdict earns it; else give it the
    status it deserves."""
    if not _verified_ok(verdict):
        claim |= {"analysis_status": status(claim), "cross_checked": False}
        return False
    _set_verified_quote(claim, verdict["evidence_quote"])
    claim |= {"analysis_status": "verified", "cross_checked": True}
    return True


def _supersede(rec: dict, claim: dict, verdict: dict, corrected: tuple[str, dict], status) -> tuple[dict, str | None]:
    """Add the corrected claim, and keep the old one, flagged and linked to it. Returns the new claim and what
    changed in its source."""
    quote, verified = verdict.get("evidence_quote") or "", _verified_ok(verdict)
    new = copy.deepcopy(claim)
    new["id"] = _fresh_id(f"{claim['id']}__v2", {c.get("id") for c in rec["functional_claims"]})
    new["label"], new["value"] = corrected
    if verdict.get("claim_type"):
        new["type"] = verdict["claim_type"]
    if quote:
        _set_verified_quote(new, quote)
    elif new.get("source", {}).get("quote_source") == "catalog-doc":      # our old wording says what was wrong
        new["source"].pop("quote", None)
        new["source"].pop("quote_source")
    fixed = _apply_source_fix(new, verdict.get("proposed_change") or {}, quote)
    new |= {"supersedes": claim["id"], "superseded_by": None}
    new |= {"analysis_status": "verified" if verified else status(new), "cross_checked": verified}
    claim |= {"analysis_status": "flagged", "cross_checked": False, "superseded_by": new["id"],
              "comment": f"superseded by {new['id']}: {verdict.get('uncertainty_note') or 'corrected'}"}
    rec["functional_claims"].append(new)
    return new, fixed


# ------------------------------------------------------------------------- driver
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--verdicts", required=True,
                    help="JSON file of cross-check verdicts (bare list, {verdicts}, "
                         "or the full workflow {result:{verdicts}})")
    ap.add_argument("--write", action="store_true",
                    help="apply changes (default: dry-run report)")
    ap.add_argument("--date", default=datetime.date.today().isoformat(),
                    help="last_checked date stamp (YYYY-MM-DD; default today)")
    ap.add_argument("--no-requests", action="store_true",
                    help="do not note requests for unreachable sources")
    args = ap.parse_args()

    verdicts = load_verdicts(Path(args.verdicts))
    by_part: dict[str, list[dict]] = {}
    for v in verdicts:
        by_part.setdefault(v["part"], []).append(v)

    report: list[str] = []
    summary = {"parts": 0, "claims_changed": 0, "skipped": 0,
               "verified": 0, "sources_pending": 0, "flagged": 0, "superseded": 0}

    for slug in sorted(by_part):
        path = part_file(slug)
        report.append(f"\n{slug}  ({path.parent.name if path else 'NOT FOUND'})")
        if path is None:
            summary["skipped"] += len(by_part[slug])
            report.append("  SKIP (part file not found)")
            continue
        rec = json.loads(path.read_text(encoding="utf-8"))
        changed_any = False
        for v in by_part[slug]:
            outcome = apply_verdict(rec, v, date=args.date, write=args.write,
                                    file_requests=not args.no_requests, report=report)
            if not outcome:
                summary["skipped"] += 1
                continue
            summary["claims_changed"] += 1
            changed_any = True
            summary[{"verified": "verified", "sources-pending": "sources_pending",
                     "flagged": "flagged", "superseded": "superseded"}[outcome]] += 1
        if changed_any:
            summary["parts"] += 1
            if args.write:
                write_part(rec, path)

    print("\n".join(report))
    print("\n" + ("APPLIED" if args.write else "DRY RUN") + " — "
          + ", ".join(f"{k}={v}" for k, v in summary.items()))
    if not args.write:
        print("re-run with --write to apply, then regenerate artifacts + run gates "
              "(plasmidpedia check)")
