"""Additive, review-status-aware merge of a proposed part record into an existing one.

The ``/add-part`` capability (see ``AUTHORING.md``) runs a proposal-only research workflow and then MERGES its output into the canonical
``parts/<status>/<slug>.json``. Re-running on a candidate/validated part is where a
machine pass can silently destroy human-reviewed knowledge, so the merge policy is
specified once -- here -- and this is the only thing that writes claims into an
existing record.

Policy (trust model: guides/CLAIM-MODEL.md):

* Protection axis: a claim is **protected** once it has been independently verified
  (``cross_checked == true``). Verified knowledge is what a machine merge must never
  silently destroy.
* ``functional_claims`` merge by stable ``id``; two claims are *content-equal* when
  ``(type, label, value, source)`` match. Per proposed claim P matched to existing E:

  - no E                       -> add (unless P duplicates an existing claim's content)
  - E is not cross_checked      -> overwrite in place (the fresh extraction wins)
  - E is cross_checked          -> E is IMMUTABLE; a *differing* P is appended as a new
                                  claim (fresh id ``<id>__v2``) that ``supersedes`` E
                                  and is flagged; an *identical* P is dropped.

  So a machine merge only ever overwrites a claim that has not been verified.
* ``sequence`` must match (a mismatch is a hard ``MergeError`` -- the Source phase,
  not a merge, changes sequences).
* ``provenance.sequence_source`` is never silently overwritten (a differing value is
  parked under ``sequence_source_proposed`` and flagged).
* ``references`` are unioned; ``features`` are kept by default
  (``replace_features=True`` to apply).

Pure ``merge_records()`` + a dry-run-by-default CLI. Stdlib only.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from plasmidpedia.parts import write_part


class MergeError(ValueError):
    """A merge that must not proceed silently (e.g. a sequence mismatch)."""


def _is_protected(claim: dict) -> bool:
    """A claim is protected from in-place overwrite once it has been independently
    verified against its primary source (the new trust model: CLAIM-MODEL.md)."""
    return bool(claim.get("cross_checked"))


def _with_lifecycle(claim: dict) -> dict:
    """Ensure an incoming (proposed) claim carries the required verification-lifecycle
    fields. A freshly authored claim is ``pending`` / not ``cross_checked`` -- only the
    independent cross-check pass earns ``verified``. Non-destructive: respects any status
    the producer already set (e.g. annotate-part stamps ``sources-pending``)."""
    c = _copy(claim)
    c.setdefault("analysis_status", "pending")
    c.setdefault("cross_checked", False)
    return c


def _assertion(claim: dict) -> str:
    """Canonical key for a claim's substantive content.

    Ignores trust/provenance/id so a re-extraction of the same fact is recognised
    as content-equal regardless of how it was produced."""
    return json.dumps({k: claim.get(k) for k in ("type", "label", "value", "source")},
                      sort_keys=True, ensure_ascii=False)


def _doi(ref: dict) -> str:
    comment = ref.get("comment") or ""
    return comment[4:].strip() if comment.startswith("doi:") else ""


def _ref_key(ref: dict) -> str:
    return (ref.get("pubmed_id") or _doi(ref) or ref.get("title")
            or json.dumps(ref, sort_keys=True)).strip().lower()


def _fresh_id(base: str, taken: set[str]) -> str:
    if base not in taken:
        return base
    n = 2
    while f"{base}__v{n}" in taken:
        n += 1
    return f"{base}__v{n}"


def _copy(obj):
    return json.loads(json.dumps(obj))


def merge_records(existing: dict, proposed: dict, *,
                  replace_features: bool = False) -> tuple[dict, dict]:
    """Merge ``proposed`` into ``existing``; return ``(merged, report)``.

    ``existing`` is the on-disk canonical record; ``proposed`` is the workflow's
    schema-shaped output for the same slug. The merge is additive and protects
    verified (``cross_checked``) claims (see the module docstring).
    Neither input is mutated. Raises ``MergeError`` on a sequence mismatch."""
    _same_sequence(existing, proposed)
    merged = _copy(existing)
    report: dict = {
        "slug": existing.get("slug"),
        "claims": {"added": [], "overwritten": [], "preserved": [],
                   "flagged_superseding": [], "dropped_duplicate": []},
        "references_added": [],
        "flags": [],
    }
    for key, value in (("functional_claims", _merge_claims(existing, proposed, report)),
                       ("references", _merge_references(existing, proposed, report)),
                       ("provenance", _merge_provenance(existing, proposed, report))):
        if value:
            merged[key] = value
    if proposed.get("features") and proposed["features"] != existing.get("features"):
        if replace_features:
            merged["features"] = _copy(proposed["features"])
            report["features"] = "replaced"
        else:
            report["features"] = "kept (proposed differs; pass --replace-features to apply)"
            report["flags"].append("proposed features differ from the stored annotation; kept existing")
    return merged, report


def _same_sequence(existing: dict, proposed: dict) -> None:
    old, new = ((x.get("sequence") or "").upper() for x in (existing, proposed))
    if old and new and old != new:
        raise MergeError(
            f"sequence mismatch for {existing.get('slug')!r}: the proposed sequence "
            f"differs from the stored one ({len(new)} vs {len(old)} bp). A merge "
            "must not rewrite a sourced sequence -- resolve it via the Source phase.")


def _merge_claims(existing: dict, proposed: dict, report: dict) -> list[dict]:
    """The stored claims with the proposed ones merged in. A verified claim is never changed: one that corrects it
    is added beside it, for a person to look at."""
    claims = [_copy(c) for c in existing.get("functional_claims") or []]
    stored = {c.get("id"): i for i, c in enumerate(claims)}
    said = {_assertion(c): c.get("id") for c in claims}
    taken, told = set(stored), report["claims"]
    for p in map(_with_lifecycle, proposed.get("functional_claims") or []):
        pid = p.get("id")
        if pid not in stored:
            if (same := said.get(_assertion(p))) is not None:       # the same fact under another id
                told["dropped_duplicate"].append({"id": pid, "duplicate_of": same})
                continue
            claims.append(p)
            taken.add(pid)
            told["added"].append(pid)
            continue
        old = claims[stored[pid]]
        if not _is_protected(old):
            claims[stored[pid]] = p
            told["overwritten"].append(pid)
        elif _assertion(p) == _assertion(old):
            told["preserved"].append(pid)
        else:
            p["id"], p["supersedes"] = _fresh_id(pid, taken), pid
            claims.append(p)
            taken.add(p["id"])
            told["flagged_superseding"].append({"id": p["id"], "supersedes": pid})
            report["flags"].append(f"claim {p['id']!r} proposes a correction to a verified (cross_checked) claim {pid!r}; needs human review")
    return claims


def _merge_references(existing: dict, proposed: dict, report: dict) -> list[dict]:
    refs = [_copy(r) for r in existing.get("references") or []]
    known = {_ref_key(r) for r in refs}
    for r in proposed.get("references") or []:
        if (key := _ref_key(r)) not in known:
            known.add(key)
            refs.append(_copy(r))
            report["references_added"].append(key)
    return refs


def _merge_provenance(existing: dict, proposed: dict, report: dict) -> dict:
    """New keys are added; a stored ``sequence_source`` stays, and another one is kept beside it."""
    prov = dict(existing.get("provenance") or {})
    for key, val in (proposed.get("provenance") or {}).items():
        if key not in prov:
            prov[key] = val
        elif key == "sequence_source" and prov[key] and prov[key] != val:
            prov["sequence_source_proposed"] = val
            report["flags"].append(f"provenance.sequence_source differs (kept {prov[key]!r}, proposed {val!r}); recorded under sequence_source_proposed")
    return prov


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Additively merge a proposed part record into an existing "
                    "canonical .json (review-status-safe, dry-run by default).")
    ap.add_argument("--into", required=True,
                    help="the existing parts/<status>/<slug>.json to merge into")
    ap.add_argument("--proposed", required=True,
                    help="the workflow's proposed record JSON")
    ap.add_argument("--replace-features", action="store_true",
                    help="apply the proposed features (default: keep existing)")
    ap.add_argument("--write", action="store_true",
                    help="write the merge back to --into (default: print to stdout)")
    args = ap.parse_args()

    into = Path(args.into)
    existing = json.loads(into.read_text(encoding="utf-8"))
    proposed = json.loads(Path(args.proposed).read_text(encoding="utf-8"))
    try:
        merged, report = merge_records(existing, proposed,
                                       replace_features=args.replace_features)
    except MergeError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, indent=2))
        sys.exit(1)

    if args.write:
        write_part(merged, into)
        report["written"] = str(into)
    else:
        report["dry_run"] = True
    print(json.dumps(report, indent=2, ensure_ascii=False))
