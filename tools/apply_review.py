#!/usr/bin/env python3
"""Apply part-page review findings: text edits only, exact match, guarded.

Reads a findings file (``schema/review_findings.schema.json``) that a reviewer
produced against ``schema/review_criteria.json`` (guides/REVIEW.md) and applies each
finding's ``proposed`` text in place of its ``current`` text.

What it may change: the text of ``description``, ``provenance.sequence_source``,
``provenance.closest_deposit``, a feature's ``note``, and the part's ``.md``. Nothing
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
  claims, the status (the file never moves). This check runs on every edited
  record, so a bug in this tool cannot rename, re-sequence or re-delimit a part
  (standing rule: no rename, sequence change or candidate/validated move unless a
  gate requires it or the owner says so).

Dry run by default: prints a unified diff of every file it would change and a
summary. ``--write`` applies. Exit 1 if a finding was refused by a guard or not
found (findings skipped by policy, e.g. a proposed criterion, do not fail).

    python tools/apply_review.py --findings review.json            # dry run, diff
    python tools/apply_review.py --findings review.json --write
"""
from __future__ import annotations

import argparse
import copy
import difflib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import review_text as rt  # noqa: E402

ROOT = rt.ROOT
FIELD_RX = re.compile(r"^(description|provenance\.(sequence_source|closest_deposit)|"
                      r"features\[(\d+)\]\.note|md(?:#(.+))?)$")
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


def json_style(text: str) -> tuple[bool, str]:
    """(ensure_ascii, trailer) that reproduce the file as written."""
    d = json.loads(text)
    for ea in (False, True):
        body = json.dumps(d, indent=2, ensure_ascii=ea)
        if text in (body + "\n", body):
            return ea, ("\n" if text.endswith("\n") else "")
    return False, "\n"


def dump_json(rec: dict, style: tuple[bool, str]) -> str:
    return json.dumps(rec, indent=2, ensure_ascii=style[0]) + style[1]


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
    criteria that review_text.py can detect."""
    out = []
    if criteria["by_id"].get("no-change-history", {}).get("status") == "agreed":
        out += [("no-change-history", rx, ()) for rx in rt.HISTORY]
    if criteria["by_id"].get("provenance-in-sequence-source", {}).get("status") == "agreed":
        out.append(("provenance-in-sequence-source", rt.EXTRACTED,
                    ("provenance.sequence_source",)))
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


def apply_one(rec: dict, md: str | None, f: dict, patterns) -> tuple[dict, str | None, str]:
    """Return (rec, md, description-of-edit) after one finding, or raise Refused."""
    field, cur, new = f["field"], f["current"], f["proposed"]
    m = FIELD_RX.match(field or "")
    if not m:
        raise Refused(f"field '{field}' is not an editable text field")

    def guard_text(fld: str, old: str, newtxt: str):
        for cid, rx, exempt in patterns:
            if fld in exempt:
                continue
            before = {x.group(0).lower() for x in rx.finditer(old)}
            for x in rx.finditer(newtxt):
                if x.group(0).lower() not in before:
                    raise Refused(f"the new text introduces '{x.group(0)}' ({cid})")
        if fld.startswith("provenance."):
            lost = accessions(old) - accessions(newtxt)
            if lost:
                raise Refused(f"would drop accession(s) {sorted(lost)} from {fld}")
            if len(IDENTITY_RX.findall(newtxt)) < len(IDENTITY_RX.findall(old)):
                raise Refused(f"would drop an identity statement from {fld}")
        if fld in ("description", "provenance.sequence_source") and not newtxt.strip():
            raise Refused(f"would leave {fld} empty")

    if field == "description":
        old = rec.get("description") or ""
        out = _replace_once(old, cur, new, field).strip()
        guard_text(field, old, out)
        rec["description"] = out
        return rec, md, field

    if field.startswith("provenance."):
        key = m.group(2)
        old = (rec.get("provenance") or {}).get(key)
        if not isinstance(old, str):
            raise Refused(f"{field} is absent")
        out = _replace_once(old, cur, new, field).strip()
        guard_text(field, old, out)
        rec["provenance"][key] = out
        return rec, md, field

    if field.startswith("features["):
        i = int(m.group(3))
        feats = rec.get("features") or []
        if i >= len(feats):
            raise Refused(f"no feature {i}")
        notes = (feats[i].get("qualifiers") or {}).get("note") or []
        hits = [j for j, n in enumerate(notes) if cur in n]
        total = sum(n.count(cur) for n in notes)
        if total != 1:
            raise Refused(f"'current' occurs {total} times in {field} (must be exactly once)")
        j = hits[0]
        out = _replace_once(notes[j], cur, new, field).strip()
        guard_text(field, notes[j], out)
        if out:
            notes[j] = out
        else:
            del notes[j]
            if not notes:
                del feats[i]["qualifiers"]["note"]
        return rec, md, f"{field}[{j}]"

    # .md
    if md is None:
        raise Refused("the part has no .md")
    heading = m.group(4)
    if heading is None:
        s, e = 0, len(md)
    else:
        spans = [(h, s, e) for h, s, e in rt.md_sections(md)
                 if h == heading or rt.section_key(h) == rt.section_key(heading)]
        if len(spans) != 1:
            raise Refused(f"no single .md section '{heading}'")
        _, s, e = spans[0]
    section = md[s:e]
    out_sec = _replace_once(section, cur, new, field)
    guard_text(field, section, out_sec)
    new_md = md[:s] + out_sec + md[e:]
    before = {rt.section_key(h) for h, _, _ in rt.md_sections(md) if h}
    after = {rt.section_key(h) for h, _, _ in rt.md_sections(new_md) if h}
    gone = [x for x in (r.lower() for r in rt.MD_REQUIRED) if x in before and x not in after]
    if gone:
        raise Refused(f"would remove required .md section(s) {gone}")
    return rec, new_md, field


# ----------------------------------------------------------------------- driver
def main(argv: list[str] | None = None) -> int:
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
    args = ap.parse_args(argv)

    criteria = rt.load_criteria()
    meta, findings = load_findings(Path(args.findings))
    if meta.get("criteria_version") and meta["criteria_version"] != criteria["version"]:
        print(f"note: findings use criteria v{meta['criteria_version']}, "
              f"current is v{criteria['version']}")
    patterns = agreed_patterns(criteria)

    by_part: dict[str, list[dict]] = {}
    for f in findings:
        if args.part and f.get("part") not in args.part:
            continue
        if args.criterion and f.get("criterion") not in args.criterion:
            continue
        by_part.setdefault(f.get("part"), []).append(f)

    tally = {"applied": 0, "refused": 0, "skipped": 0, "report_only": 0}
    lines: list[str] = []
    diffs: list[str] = []
    for slug in sorted(by_part, key=str):
        path = rt.find_part(slug, args.root) if slug else None
        if path is None:
            for f in by_part[slug]:
                tally["refused"] += 1
                lines.append(f"REFUSED {slug} {f.get('criterion')}: part not found")
            continue
        text = path.read_text(encoding="utf-8")
        style = json_style(text)
        rec = json.loads(text)
        keep = protected(rec)
        md_path = path.with_suffix(".md")
        md0 = md_path.read_text(encoding="utf-8") if md_path.exists() else None
        md = md0
        for f in by_part[slug]:
            cid = f.get("criterion")
            tag = f"{slug} {cid} {f.get('field')}"
            c = criteria["by_id"].get(cid)
            if f.get("apply") is False:
                tally["skipped"] += 1
                lines.append(f"skipped {tag}: apply=false")
                continue
            if f.get("proposed") is None:
                tally["report_only"] += 1
                lines.append(f"report  {tag}: {f.get('rationale', '')}")
                continue
            if c is None:
                tally["refused"] += 1
                lines.append(f"REFUSED {tag}: unknown criterion")
                continue
            if c["status"] != "agreed" and not args.include_proposed:
                tally["skipped"] += 1
                lines.append(f"skipped {tag}: criterion is {c['status']}, not agreed")
                continue
            if c["fix"] == "report":
                tally["skipped"] += 1
                lines.append(f"skipped {tag}: criterion is report-only")
                continue
            if c["fix"] == "review" and not args.accept_review:
                tally["skipped"] += 1
                lines.append(f"held    {tag}: needs human review (--accept-review)")
                continue
            try:
                rec2, md2, where = apply_one(copy.deepcopy(rec), md, f, patterns)
                if protected(rec2) != keep:
                    raise Refused("the edit would change something other than text")
            except Refused as exc:
                tally["refused"] += 1
                lines.append(f"REFUSED {tag}: {exc}")
                continue
            rec, md = rec2, md2
            tally["applied"] += 1
            lines.append(f"applied {slug} {cid} {where}")

        new_text = dump_json(rec, style)
        rel = path.relative_to(args.root)
        if new_text != text:
            diffs += difflib.unified_diff(text.splitlines(True), new_text.splitlines(True),
                                          f"a/{rel}", f"b/{rel}")
            if args.write:
                path.write_text(new_text, encoding="utf-8")
        if md is not None and md != md0:
            mrel = md_path.relative_to(args.root)
            diffs += difflib.unified_diff(md0.splitlines(True), md.splitlines(True),
                                          f"a/{mrel}", f"b/{mrel}")
            if args.write:
                md_path.write_text(md, encoding="utf-8")

    if diffs and not args.no_diff:
        print("".join(d if d.endswith("\n") else d + "\n" for d in diffs))
    print("\n".join(lines))
    print(("\nAPPLIED" if args.write else "\nDRY RUN") + " - "
          + ", ".join(f"{k}={v}" for k, v in tally.items()))
    if not args.write and tally["applied"]:
        print("re-run with --write, then python tools/check_all.py")
    return 1 if tally["refused"] else 0


if __name__ == "__main__":
    sys.exit(main())
