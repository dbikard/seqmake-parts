"""Apply part-page review findings: text edits only, exact match, guarded.

Reads a findings file (``schema/review_findings.schema.json``) that a reviewer
produced against ``schema/review_criteria.json`` (guides/REVIEW.md) and applies each
finding's ``proposed`` text in place of its ``current`` text.

What it may change: the text of ``description``, ``sequence_source``,
``closest_deposit``, the ``note`` of the part or of a feature, and the part's ``.md``. Nothing
else. It refuses a finding when:

* the criterion is unknown, only ``proposed`` (unless ``--include-proposed``),
  report-only (``fix: report``), or needs a human (``fix: review``, unless
  ``--accept-review``);
* the field is not one of the text fields above;
* ``current`` does not occur exactly once in that field (or ``.md`` section);
* the edit would leave ``description`` or ``sequence_source`` empty, drop an
  accession or an "identical over ..." statement from ``sequence_source`` /
  ``closest_deposit``, remove a required ``.md`` section, or introduce a phrase an
  agreed criterion forbids;
* after the edit, anything outside those text fields differs: the sequence, the
  slug, a name or synonym, a feature's type or coordinates, the references, the
  claims, the file name. This check runs on every edited
  record, so a bug in this tool cannot rename, re-sequence or re-delimit a part
  (standing rule: no rename, or sequence change unless a
  gate requires it or the owner says so).

Dry run by default: prints a unified diff of every file it would change and a
summary. ``--write`` applies. Exit 1 if a finding was refused by a guard or not
found (findings skipped by policy, e.g. a proposed criterion, do not fail).

    plasmidpedia apply-review --findings review.json            # dry run, diff
    plasmidpedia apply-review --findings review.json --write
"""
from __future__ import annotations

import argparse
import copy
import difflib
import json
import re
from pathlib import Path

from plasmidpedia.check import text as rt
from plasmidpedia.parts import as_written, part_file, read_file
from plasmidpedia.paths import ROOT

FIELD_RX = re.compile(r"^(description|(sequence_source|closest_deposit)|"
                      r"note|features\[(\d+)\]\.note|md(?:#(.+))?)$")
IDENTITY_RX = re.compile(r"\bidentical\b|\b100\s*%|\bidentity\b", re.IGNORECASE)


class Refused(Exception):
    """A guard refused the finding."""


# ----------------------------------------------------------------------------- io
def load_findings(path: Path) -> tuple[dict, list[dict]]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        return {}, data
    if isinstance(data, dict):
        if isinstance(data.get("findings"), list):
            return data, data["findings"]
        res = data.get("result")
        if isinstance(res, dict) and isinstance(res.get("findings"), list):
            return res, res["findings"]
    raise SystemExit(f"no findings array in {path}")


# --------------------------------------------------------------------- protection
def protected(rec: dict) -> dict:
    """Everything apply_review must never change: the record minus the editable
    text fields."""
    r = copy.deepcopy(rec)
    r.pop("description", None)
    prov = r.get("provenance") or {}
    for k in rt.PROVENANCE_TEXT:
        prov.pop(k, None)
    for ft in r.get("features") or []:
        (ft.get("qualifiers") or {}).pop("note", None)
    return r


def accessions(text: str) -> set[str]:
    return set(rt.ACCESSION.findall(text))


def agreed_patterns(criteria: dict):
    """(criterion id, compiled pattern, fields it does not apply to) for the agreed
    criteria that check/text.py can detect."""
    out = []
    if criteria["by_id"].get("no-change-history", {}).get("status") == "agreed":
        out += [("no-change-history", rx, ()) for rx in rt.HISTORY]
    if criteria["by_id"].get("provenance-in-sequence-source", {}).get("status") == "agreed":
        out.append(("provenance-in-sequence-source", rt.EXTRACTED,
                    ("sequence_source",)))
    return out


# ---------------------------------------------------------------------- one edit
def _replace_once(text: str, current: str, proposed: str, where: str) -> str:
    """Replace the one occurrence of ``current``, then fix the spacing at the two
    junctions (a deletion must not leave a double space or a space before a full
    stop). Text away from the edit is never touched."""
    n = text.count(current)
    if n != 1:
        raise Refused(f"'current' occurs {n} times in {where} (must be exactly once)")
    i = text.index(current)
    left, right = text[:i], text[i + len(current):]
    if proposed == "":
        if left.endswith((" ", "\t")) and (right[:1] in (" ", "\t", "") or right[:1] in ".,;:)"):
            left = left.rstrip(" \t")
        if left.endswith("\n") and right[:1] in (" ", "\t"):
            right = right.lstrip(" \t")
        if left.endswith("(") and right[:1] in (" ",):
            right = right.lstrip(" ")
    return left + proposed + right


def _guard(field: str, old: str, new: str, patterns) -> None:
    """Refuse a new text that brings in what an agreed criterion forbids, or that loses what the field must say."""
    for cid, rx, exempt in patterns:
        before = {x.group(0).lower() for x in rx.finditer(old)}
        for x in () if field in exempt else rx.finditer(new):
            if x.group(0).lower() not in before:
                raise Refused(f"the new text introduces '{x.group(0)}' ({cid})")
    if field in rt.PROVENANCE_TEXT:
        if lost := accessions(old) - accessions(new):
            raise Refused(f"would drop accession(s) {sorted(lost)} from {field}")
        if len(IDENTITY_RX.findall(new)) < len(IDENTITY_RX.findall(old)):
            raise Refused(f"would drop an identity statement from {field}")
    if field in ("description", "sequence_source") and not new.strip():
        raise Refused(f"would leave {field} empty")


def apply_one(rec: dict, md: str | None, f: dict, patterns) -> tuple[dict, str | None, str]:
    """Return (rec, md, description-of-edit) after one finding, or raise Refused."""
    field = f["field"] or ""
    m = FIELD_RX.match(field)
    if not m:
        raise Refused(f"field '{field}' is not an editable text field")

    def edited(old: str) -> str:
        new = _replace_once(old, f["current"], f["proposed"], field)
        new = new if field.startswith("md") else new.strip()
        _guard(field, old, new, patterns)
        return new

    if field == "description":
        rec["description"] = edited(rec.get("description") or "")
    elif field in rt.PROVENANCE_TEXT:
        old = (rec.get("provenance") or {}).get(m[2])
        if not isinstance(old, str):
            raise Refused(f"{field} is absent")
        rec["provenance"][m[2]] = edited(old)
    elif field.endswith("note"):       # in the record, the part itself is the first feature
        field = f"{field}[{_edit_note(rec, int(m[3]) + 1 if m[3] else 0, f['current'], field, edited)}]"
    else:
        md = _edit_page(md, m[4], edited)
    return rec, md, field


def _edit_note(rec: dict, i: int, current: str, field: str, edited) -> int:
    """Edit the one note of feature ``i`` that holds ``current``; a note left empty goes. Returns which note it was."""
    feats = rec.get("features") or []
    if i >= len(feats):
        raise Refused(f"no such feature: {field}")
    notes = (feats[i].get("qualifiers") or {}).get("note") or []
    total = sum(n.count(current) for n in notes)
    if total != 1:
        raise Refused(f"'current' occurs {total} times in {field} (must be exactly once)")
    j = next(j for j, n in enumerate(notes) if current in n)
    if text := edited(notes[j]):
        notes[j] = text
    else:
        del notes[j]
        if not notes:
            del feats[i]["qualifiers"]["note"]
    return j


def _edit_page(md: str | None, heading: str | None, edited) -> str:
    """Edit the part's ``.md``, or the one section named ``heading``; no required section may go."""
    if md is None:
        raise Refused("the part has no .md")
    s, e = 0, len(md)
    if heading is not None:
        spans = [(s, e) for h, s, e in rt.md_sections(md) if h == heading or rt.section_key(h) == rt.section_key(heading)]
        if len(spans) != 1:
            raise Refused(f"no single .md section '{heading}'")
        s, e = spans[0]
    new = md[:s] + edited(md[s:e]) + md[e:]
    before, after = ({rt.section_key(h) for h, _, _ in rt.md_sections(x) if h} for x in (md, new))
    gone = [x for x in map(str.lower, rt.MD_REQUIRED) if x in before - after]
    if gone:
        raise Refused(f"would remove required .md section(s) {gone}")
    return new


# ----------------------------------------------------------------------- driver
def _set_aside(f: dict, criteria: dict, args) -> tuple[str, str, str] | None:
    """Why a finding is not applied: (what to count it as, how the line begins, the reason). None when it is to be applied."""
    c = criteria["by_id"].get(f.get("criterion"))
    if f.get("apply") is False:
        return "skipped", "skipped", "apply=false"
    if f.get("proposed") is None:
        return "report_only", "report ", f.get("rationale", "")
    if c is None:
        return "refused", "REFUSED", "unknown criterion"
    if c["status"] != "agreed" and not args.include_proposed:
        return "skipped", "skipped", f"criterion is {c['status']}, not agreed"
    if c["fix"] == "report":
        return "skipped", "skipped", "criterion is report-only"
    if c["fix"] == "review" and not args.accept_review:
        return "skipped", "held   ", "needs human review (--accept-review)"
    return None


def _review_part(path: Path, findings: list[dict], criteria: dict, patterns, args, tally: dict, lines: list[str]) -> dict[Path, tuple[str, str]]:
    """Apply the findings on one part. Returns the files that change: path -> (text before, text after)."""
    page = path.with_suffix(".md")
    before = {f: f.read_text(encoding="utf-8") for f in (path, page) if f.exists()}
    rec, md = read_file(path), before.get(page)
    keep = protected(rec)
    for f in findings:
        tag = f"{path.stem} {f.get('criterion')} {f.get('field')}"
        if aside := _set_aside(f, criteria, args):
            tally[aside[0]] += 1
            lines.append(f"{aside[1]} {tag}: {aside[2]}")
            continue
        try:
            new, new_md, where = apply_one(copy.deepcopy(rec), md, f, patterns)
            if protected(new) != keep:
                raise Refused("the edit would change something other than text")
        except Refused as exc:
            tally["refused"] += 1
            lines.append(f"REFUSED {tag}: {exc}")
            continue
        rec, md = new, new_md
        tally["applied"] += 1
        lines.append(f"applied {path.stem} {f.get('criterion')} {where}")
    after = {path: as_written(rec, path.parent), page: md}
    return {f: (old, after[f]) for f, old in before.items() if after[f] != old}


def _arguments(argv: list[str] | None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--findings", required=True, help="findings JSON file")
    ap.add_argument("--write", action="store_true", help="apply (default: dry run)")
    ap.add_argument("--include-proposed", action="store_true",
                    help="also apply findings for criteria not yet agreed")
    ap.add_argument("--accept-review", action="store_true",
                    help="apply findings whose criterion needs human review "
                         "(you have reviewed them)")
    ap.add_argument("--criterion", action="append", help="only this criterion (repeatable)")
    ap.add_argument("--part", action="append", help="only this part (repeatable)")
    ap.add_argument("--no-diff", action="store_true", help="summary only")
    ap.add_argument("--root", type=Path, default=ROOT, help=argparse.SUPPRESS)
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _arguments(argv)
    criteria = rt.load_criteria()
    meta, findings = load_findings(Path(args.findings))
    if meta.get("criteria_version") and meta["criteria_version"] != criteria["version"]:
        print(f"note: findings use criteria v{meta['criteria_version']}, "
              f"current is v{criteria['version']}")
    patterns = agreed_patterns(criteria)
    by_part: dict[str, list[dict]] = {}
    for f in findings:
        if (not args.part or f.get("part") in args.part) and (not args.criterion or f.get("criterion") in args.criterion):
            by_part.setdefault(f.get("part"), []).append(f)

    tally = {"applied": 0, "refused": 0, "skipped": 0, "report_only": 0}
    lines: list[str] = []
    changed: dict[Path, tuple[str, str]] = {}
    for slug in sorted(by_part, key=str):
        path = part_file(slug, args.root) if slug else None
        if path is None:
            tally["refused"] += len(by_part[slug])
            lines += [f"REFUSED {slug} {f.get('criterion')}: part not found" for f in by_part[slug]]
        else:
            changed |= _review_part(path, by_part[slug], criteria, patterns, args, tally, lines)

    for path, (old, new) in changed.items():
        rel = path.relative_to(args.root)
        if not args.no_diff:
            print("".join(d if d.endswith("\n") else d + "\n" for d in difflib.unified_diff(
                old.splitlines(True), new.splitlines(True), f"a/{rel}", f"b/{rel}")))
        if args.write:
            path.write_text(new, encoding="utf-8")
    print("\n".join(lines))
    print(("\nAPPLIED" if args.write else "\nDRY RUN") + " - "
          + ", ".join(f"{k}={v}" for k, v in tally.items()))
    if not args.write and tally["applied"]:
        print("re-run with --write, then plasmidpedia check")
    return 1 if tally["refused"] else 0
