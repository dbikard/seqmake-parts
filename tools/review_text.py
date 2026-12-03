#!/usr/bin/env python3
"""Deterministic pre-check of part pages against the review criteria.

Flags the parts of ``schema/review_criteria.json`` that a pattern can detect:
change-history phrases, "extracted from ..." outside ``sequence_source``,
bare-name descriptions, curation-log phrases, missing ``.md`` sections, PMIDs
cited in the text but absent from the record, and so on. It proposes no
replacement text: deciding what the sentence should say is the reviewer's job
(REVIEW.md). Its ``--json`` output is a findings file (with ``proposed: null``)
that a reviewer can start from.

Report only, not a gate: it always exits 0 unless ``--strict`` is given (exit 1
when an *agreed* criterion is flagged), so CI can adopt it once the criteria are
agreed and the catalog is clean.

Usage::

    python tools/review_text.py                       # report, all criteria
    python tools/review_text.py --agreed              # only the agreed criteria
    python tools/review_text.py --part CMV --part p15A
    python tools/review_text.py --criterion no-change-history --json out.json
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CRITERIA_FILE = ROOT / "schema" / "review_criteria.json"
PART_DIRS = (ROOT / "parts" / "validated", ROOT / "parts" / "candidate")
PROVENANCE_TEXT = ("sequence_source", "closest_deposit")
MD_REQUIRED = ("Origin", "Properties", "Use", "References")


# --------------------------------------------------------------------- criteria
def load_criteria(path: Path = CRITERIA_FILE) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    data["by_id"] = {c["id"]: c for c in data["criteria"]}
    return data


# ----------------------------------------------------------------------- fields
def part_paths(root: Path = ROOT) -> list[Path]:
    out: list[Path] = []
    for d in ("validated", "candidate"):
        out += sorted((root / "parts" / d).glob("*.json"))
    return out


def find_part(slug: str, root: Path = ROOT) -> Path | None:
    for d in ("validated", "candidate"):
        p = root / "parts" / d / f"{slug}.json"
        if p.exists():
            return p
    return None


def md_sections(text: str) -> list[tuple[str, int, int]]:
    """Split a .md into ``(heading, start, end)`` spans. The text before the first
    ``## `` heading (title and summary paragraph) has heading ``""``."""
    heads = [(m.group(1).strip(), m.start()) for m in
             re.finditer(r"^##[ \t]+(.+?)[ \t]*$", text, re.MULTILINE)]
    spans: list[tuple[str, int, int]] = []
    first = heads[0][1] if heads else len(text)
    spans.append(("", 0, first))
    for i, (h, s) in enumerate(heads):
        e = heads[i + 1][1] if i + 1 < len(heads) else len(text)
        spans.append((h, s, e))
    return spans


def section_key(heading: str) -> str:
    """The comparable form of a heading: ``Variants (former parts ...)`` -> ``variants``."""
    return re.sub(r"\s*\(.*$", "", heading).strip().lower()


def iter_fields(rec: dict, md_text: str | None):
    """Yield ``(field, text)`` for every reviewable text of a part. ``.md`` text is
    yielded per section as ``md#<Heading>`` (``md`` for the summary)."""
    yield "description", rec.get("description") or ""
    prov = rec.get("provenance") or {}
    for k in PROVENANCE_TEXT:
        if isinstance(prov.get(k), str):
            yield f"provenance.{k}", prov[k]
    for i, ft in enumerate(rec.get("features") or []):
        for note in (ft.get("qualifiers") or {}).get("note") or []:
            yield f"features[{i}].note", note
    if md_text is not None:
        for h, s, e in md_sections(md_text):
            yield (f"md#{h}" if h else "md"), md_text[s:e]


def sentence_at(text: str, start: int, end: int) -> str:
    """The sentence (or Markdown line) around ``text[start:end]``, verbatim, so a
    reviewer can quote it as a finding's ``current``."""
    bound = re.compile(r"(?<=[.!?])\s+(?=[A-Z(`*\[])|\n")
    s, e = 0, len(text)
    for m in bound.finditer(text):
        if m.end() <= start:
            s = m.end()
        elif m.start() >= end:
            e = m.start()
            break
    return text[s:e].strip()


# ------------------------------------------------------------------------ rules
_I = re.IGNORECASE
HISTORY = [re.compile(p, _I) for p in (
    r"\bre-?delimited\b",
    r"\brefined\s+\d+\s*(?:bp|bases?|nt|aa)\b",
    r"\buntil\s+(?:19|20)\d\d(?:-\d\d){0,2}\b",
    r"\bsince\s+(?:19|20)\d\d-\d\d\b",
    r"\bin\s+(?:19|20)\d\d-\d\d\b",
    r"\((?:19|20)\d\d-\d\d(?:-\d\d)?\)",
    r"\bnow\s+(?:the|a)\s+separate\s+part\b",
    r"\bno\s+longer\s+(?:part\s+of|carried|included|in\s+(?:the|this)\s+part)\b",
    r"\bretired\s+into\b",
    r"\bformer\s+(?:candidate\s+)?parts?\b",
    r"\bthe\s+(?:old|previous|earlier)\s+(?:part|record|fragment|form|version|sequence)\b",
    r"\brenamed\b",
    r"\bcatalogued\s+as\b",
    r"\b(?:the|this)\s+part\s+(?:was|held|read|carried|lacked|had)\b",
    r"\bit\s+was\s+the\s+catalog'?s\b",
    r"\bthe\s+catalog\s+(?:called|named|held|had)\b",
    r"\bwas\s+corrected\b",
    r"\bnow\s+(?:reads|holds)\b",
    r"\b(?:was|were)\s+(?:extended|trimmed|shortened|lengthened|re-?sourced|moved|normali[sz]ed)\b",
    r"\bearlier\s+(?:\d+\s*bp\s+)?(?:version|sub-features?|forms?\s+of\s+this|annotations?\s+of\s+this|allele\s+difference)\b",
)]
EXTRACTED = re.compile(r"\b(?:extracted|excised|copied|taken|lifted|cut)\s+from\b", _I)
LAB = re.compile(r"\b(?:the|a|this|that)\s+lab'?s\b|\blab\s+collection\b|"
                 r"\blab\s+plasmids?\b|\blab-internal\b|\bin-house\b", _I)
CURATION = [re.compile(p, _I) for p in (
    r"\btools/\w+\.py\b",
    r"\bindependently\s+(?:re-?)?fetched\b",
    r"\bfetched\s+and\s+compared\b",
    r"\bbyte-verified\b",
    r"\b(?:fetched|checked|compared|verified)\s+(?:on\s+)?(?:19|20)\d\d-\d\d-\d\d\b",
    r"\bvia\s+rest\.uniprot",
    r"\bBLAST(?:ed)?\s+(?:vs\.?|against)\s+NCBI\b",
    r"\befetch\b",
)]
ACCESSION = re.compile(
    r"\b(?:[A-Z]{1,2}_?\d{5,8}(?:\.\d+)?|[A-Z]{3}\d{5,7}(?:\.\d+)?|[A-Z]{4}\d{8,}(?:\.\d+)?|"
    r"[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d[A-Z][A-Z0-9]{2}\d|\d[A-Z0-9]{3}_[A-Z]|"
    r"BBa_\w+|US\d{6,}\w*|WO\d{6,}\w*)\b")
SOURCE_WORDS = re.compile(r"PMID|doi|Addgene|SEVA|iGEM|FPbase|patent|Supplementary|Table|Fig", _I)
SPAN = re.compile(r"\d+\s*(?:\.\.|-|–)\s*\d+")
NUC_ACCESSION = re.compile(r"\b[A-Z]{1,2}_?\d{5,8}(?:\.\d+)?\b")
WHOLE_RECORD = re.compile(r"BBa_|Table|Supplementary|Fig|SEQ ID|canonical|full[- ]length|"
                          r"over (?:its |the )?full|entire", re.IGNORECASE)
PMID = re.compile(r"PMID[:\s]*(\d{6,9})|pubmed\.ncbi\.nlm\.nih\.gov/(\d{6,9})")
NOTE_MAX = 600


def _f(slug, crit, field, current, rationale):
    return {"part": slug, "criterion": crit, "field": field, "current": current,
            "proposed": None, "rationale": rationale}


def check_part(rec: dict, md_text: str | None, status: str) -> list[dict]:
    """All mechanically detectable findings for one part."""
    slug = rec["slug"]
    out: list[dict] = []
    seen: set[tuple] = set()

    def add(crit, field, text, m, why):
        cur = sentence_at(text, m.start(), m.end())
        key = (crit, field, cur)
        if key not in seen:
            seen.add(key)
            out.append(_f(slug, crit, field, cur, f"{why}: '{m.group(0)}'"))

    src_acc = set(ACCESSION.findall((rec.get("provenance") or {}).get("sequence_source") or ""))
    for field, text in iter_fields(rec, md_text):
        for rx in HISTORY:
            for m in rx.finditer(text):
                add("no-change-history", field, text, m, "states how the part changed")
        if field != "provenance.sequence_source":
            for m in EXTRACTED.finditer(text):
                # an .md sentence may restate the deposit sequence_source names
                if field.startswith("md") and src_acc & set(
                        ACCESSION.findall(sentence_at(text, m.start(), m.end()))):
                    continue
                add("provenance-in-sequence-source", field, text, m,
                    "names where the bases came from outside sequence_source")
        for m in LAB.finditer(text):
            add("no-lab-or-person", field, text, m, "points to a lab or its collection")
        for rx in CURATION:
            for m in rx.finditer(text):
                add("no-curation-log", field, text, m, "logs a curation step")

    # description: one sentence saying what the part is
    desc = (rec.get("description") or "").strip()
    q0 = ((rec.get("features") or [{}])[0].get("qualifiers") or {})
    label = (q0.get("label") or [slug])[0]
    bare = desc.rstrip(".").strip() in (label, slug)
    if bare or len(desc.split()) < 4 or desc.endswith("..") or len(desc) > 300:
        why = ("is only the part's name" if bare else
               "ends in '..'" if desc.endswith("..") else
               "is longer than one sentence" if len(desc) > 300 else
               "has fewer than four words")
        out.append(_f(slug, "description-one-sentence", "description", desc or "(empty)",
                      f"description {why}"))

    # sequence_source names a deposit and a span
    src = (rec.get("provenance") or {}).get("sequence_source") or ""
    if not (ACCESSION.search(src) or SOURCE_WORDS.search(src)):
        out.append(_f(slug, "sequence-source-complete", "provenance.sequence_source",
                      src or "(empty)", "names no accession, paper or registry entry"))
    elif (rec.get("molecule_type") == "DNA" and len(rec.get("sequence") or "") > 60
          and NUC_ACCESSION.search(src) and not WHOLE_RECORD.search(src)
          and not SPAN.search(src)):
        out.append(_f(slug, "sequence-source-complete", "provenance.sequence_source",
                      src, "gives no span (coordinates) in the cited deposit"))

    # main-feature note length
    for note in q0.get("note") or []:
        if len(note) > NOTE_MAX:
            out.append(_f(slug, "note-concise", "features[0].note", note[:80] + "...",
                          f"main-feature note is {len(note)} characters (> {NOTE_MAX})"))

    # .md sections for a validated part
    if status == "validated":
        if md_text is None:
            out.append(_f(slug, "md-sections", "md", "(missing)", "validated part has no .md"))
        else:
            have = {section_key(h) for h, _, _ in md_sections(md_text) if h}
            for sec in MD_REQUIRED:
                if sec.lower() not in have:
                    out.append(_f(slug, "md-sections", "md", "(no section)",
                                  f"no '## {sec}' section"))

    # every PMID cited in the text is in the record
    known = {str(r.get("pubmed_id")) for r in rec.get("references") or [] if r.get("pubmed_id")}
    for c in rec.get("functional_claims") or []:
        p = (c.get("source") or {}).get("pmid")
        if p:
            known.add(str(p))
    for field, text in iter_fields(rec, md_text):
        if field in ("description",) or field.startswith("provenance."):
            continue
        for m in PMID.finditer(text):
            pmid = m.group(1) or m.group(2)
            if pmid not in known:
                known.add(pmid)  # report each missing PMID once per part
                out.append(_f(slug, "cited-in-references", field, f"PMID {pmid}",
                              "cited in the text but in no reference or claim source"))
    return out


def review(slugs: list[str] | None = None, root: Path = ROOT) -> list[dict]:
    findings: list[dict] = []
    paths = [find_part(s, root) for s in slugs] if slugs else part_paths(root)
    for p in paths:
        if p is None:
            continue
        rec = json.loads(p.read_text(encoding="utf-8"))
        md = p.with_suffix(".md")
        md_text = md.read_text(encoding="utf-8") if md.exists() else None
        findings += check_part(rec, md_text, p.parent.name)
    return findings


# ----------------------------------------------------------------------- driver
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", action="append", help="review only this slug (repeatable)")
    ap.add_argument("--criterion", action="append", help="only this criterion id (repeatable)")
    ap.add_argument("--agreed", action="store_true", help="only the agreed criteria")
    ap.add_argument("--json", metavar="FILE", help="also write the findings file here")
    ap.add_argument("--strict", action="store_true",
                    help="exit 1 if an agreed criterion is flagged")
    ap.add_argument("-q", "--quiet", action="store_true", help="print the summary only")
    args = ap.parse_args(argv)

    crit = load_criteria()
    findings = review(args.part)
    if args.criterion:
        findings = [f for f in findings if f["criterion"] in set(args.criterion)]
    if args.agreed:
        findings = [f for f in findings
                    if crit["by_id"].get(f["criterion"], {}).get("status") == "agreed"]

    by_crit: dict[str, list[dict]] = {}
    for f in findings:
        by_crit.setdefault(f["criterion"], []).append(f)
    for cid in [c["id"] for c in crit["criteria"]]:
        fs = by_crit.get(cid)
        if not fs:
            continue
        c = crit["by_id"][cid]
        parts = sorted({f["part"] for f in fs})
        print(f"\n[{c['status']}] {cid}: {len(fs)} finding(s) in {len(parts)} part(s)")
        if not args.quiet:
            for f in fs:
                cur = f["current"] if len(f["current"]) <= 160 else f["current"][:157] + "..."
                print(f"  {f['part']}  {f['field']}  {cur}")
    n_agreed = sum(1 for f in findings
                   if crit["by_id"].get(f["criterion"], {}).get("status") == "agreed")
    print(f"\n{len(findings)} finding(s); {n_agreed} on agreed criteria "
          f"(criteria v{crit['version']}). Report only: see REVIEW.md to review and fix.")

    if args.json:
        out = {"criteria_version": crit["version"], "reviewer": "tools/review_text.py",
               "date": datetime.date.today().isoformat(),
               "parts_reviewed": args.part or [p.stem for p in part_paths()],
               "findings": findings}
        Path(args.json).write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n",
                                   encoding="utf-8")
    return 1 if (args.strict and n_agreed) else 0


if __name__ == "__main__":
    sys.exit(main())
