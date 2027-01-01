#!/usr/bin/env python3
"""Compare every reference with the paper it points at: title, authors, year and DOI. Says also
which papers a claim cites that are not among the references of its part.

    python tools/verify_references.py              # report the references that differ
    python tools/verify_references.py --write      # correct those with a PubMed number

A reference with a PubMed number is compared with PubMed, one with only a DOI with
Crossref. A wrong author list on a right paper is easy to write and hard to see.
Needs the network, so CI does not run it. Uses NCBI_API_KEY if it is set.
"""
from __future__ import annotations

import argparse
import difflib
import json
import os
import re
import sys
import time
import unicodedata
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from new_part import fetch_references  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def plain(s: str) -> str:
    s = re.sub(r"<[^>]+>|&\w+;", "", s or "")
    for a, b in (("ø", "o"), ("Ø", "O"), ("ß", "ss"), ("ł", "l"), ("ı", "i"), ("æ", "ae")):
        s = s.replace(a, b)
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z0-9]+", " ", s).strip()


def surnames(authors: str) -> list[str]:
    """The surnames of a reference's author line ("Meyer AJ, Voigt CA et al.")."""
    names = [re.sub(r"\bet al\.?", "", a).strip() for a in re.split(r",|;|&| and ", authors or "")]
    return [plain(re.sub(r"(\s+[A-Z][A-Za-z.-]{0,4})+$", "", a)) for a in names if len(a) > 2]


def same_name(a: str, real: set[str]) -> bool:
    # umlauts are written both ways (Müller, Mueller)
    fold = lambda x: re.sub(r"([aou])e", r"\1", x)  # noqa: E731
    return any(a in q or q in a or fold(a) == fold(q) for q in real)


def pubmed(ids: list[str]) -> dict[str, dict]:
    out = {}
    for i in range(0, len(ids), 200):
        r = requests.post("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", timeout=60, data={
            "db": "pubmed", "retmode": "json", "id": ",".join(ids[i:i + 200]),
            **({"api_key": k} if (k := os.environ.get("NCBI_API_KEY")) else {})})
        r.raise_for_status()
        for pmid, rec in r.json()["result"].items():
            if pmid != "uids" and rec.get("title"):
                out[pmid] = {"title": rec["title"], "year": rec["pubdate"][:4],
                             "doi": next((a["value"].lower() for a in rec.get("articleids") or [] if a["idtype"] == "doi"), ""),
                             "authors": [a["name"].rsplit(" ", 1)[0] for a in rec.get("authors") or []]}
        time.sleep(0.4)
    return out


def doi_of(ref: dict) -> str:
    found = re.search(r"10\.\d{4,9}/[^\s;,]+", ref.get("comment") or "")
    return found[0].rstrip(".)").lower() if found else ""


def uncited(part: dict) -> list[str]:
    """The papers its claims cite that are not among its references."""
    known = {str(r.get("pubmed_id") or "") for r in part.get("references") or []}
    return [f"claim {c['id']!r} cites PMID {p}, not among the references" for c in part.get("functional_claims") or []
            if (p := str((c.get("source") or {}).get("pmid") or "")) and p not in known]


def crossref(doi: str) -> dict | None:
    r = requests.get(f"https://api.crossref.org/works/{doi}", timeout=30)
    if r.status_code != 200:
        return None
    m = r.json()["message"]
    return {"title": (m.get("title") or [""])[0], "year": str(m["issued"]["date-parts"][0][0] or ""),
            "authors": [a.get("family") or a.get("name", "") for a in m.get("author") or []]}


def differences(ref: dict, real: dict) -> list[str]:
    out = []
    a, b = plain(ref.get("title")), plain(real["title"])
    if difflib.SequenceMatcher(None, a, b, autojunk=False).ratio() < 0.75 and a not in b and b not in a:
        out.append(f"title {ref.get('title')!r} is {real['title']!r}")
    names = {plain(x) for x in real["authors"]}
    wrong = [x for x in surnames(ref.get("authors")) if names and not same_name(x, names)]
    if wrong:
        out.append(f"authors {', '.join(wrong)} are {', '.join(real['authors'][:6])}")
    years = re.findall(r"\(((?:19|20)\d\d)\)", ref.get("journal") or "")
    if years and real["year"].isdigit() and all(abs(int(y) - int(real["year"])) > 1 for y in years):
        out.append(f"year {years[-1]} is {real['year']}")
    if real.get("doi") and doi_of(ref) and doi_of(ref) != real["doi"]:
        out.append(f"DOI {doi_of(ref)} is {real['doi']}")
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parts", nargs="*", help="slugs (default: every part)")
    ap.add_argument("--write", action="store_true", help="replace what differs with PubMed's record")
    args = ap.parse_args(argv)
    files = [f for f in sorted((ROOT / "parts").glob("*/*.json")) if not args.parts or f.stem in args.parts]
    parts = {f: json.loads(f.read_text(encoding="utf-8")) for f in files}
    refs = [(f, i, r) for f, p in parts.items() for i, r in enumerate(p.get("references") or [])]
    records = pubmed(sorted({str(r["pubmed_id"]) for _, _, r in refs if r.get("pubmed_id")}))
    dois: dict[str, dict | None] = {}
    bad = none = 0
    fixed = set()
    for f, i, r in refs:
        pmid = str(r.get("pubmed_id") or "")
        doi = doi_of(r)
        if pmid:
            real = records.get(pmid)
        elif doi:
            if doi not in dois:
                dois[doi] = crossref(doi)
            real = dois[doi]
        else:
            none += 1
            continue
        why = differences(r, real) if real else ["no such record"]
        if not why:
            continue
        bad += 1
        print(f"{f.stem}: {'PMID ' + pmid if pmid else doi}: " + "; ".join(why))
        if args.write and pmid and real:
            new = fetch_references([pmid])[0]
            parts[f]["references"][i] = {**r, **{k: new[k] for k in ("authors", "title", "journal") if new.get(k)},
                                         **({"comment": new["comment"]} if new.get("comment") else {})}
            fixed.add(f)
    for f, p in parts.items():
        for note in uncited(p):
            print(f"note  {f.stem}: {note}")
    for f in fixed:
        f.write_text(json.dumps(parts[f], indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"{len(refs)} references, {bad} differ" + (f", {len(fixed)} parts corrected" if args.write else "")
          + f"; {none} have neither a PubMed number nor a DOI")
    return 1 if bad and not args.write else 0


if __name__ == "__main__":
    sys.exit(main())
