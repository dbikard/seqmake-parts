"""Compare every paper in ``data/papers.json`` with the record it points at: title, authors, year and DOI.

    plasmidpedia check references              # report the papers that differ
    plasmidpedia check references --write      # correct those with a PubMed number, and list on each part the papers its statements cite

A paper with a PubMed number is compared with PubMed, one with only a DOI with
Crossref. A wrong author list on a right paper is easy to write and hard to see.
Needs the network, so CI does not run it. Uses NCBI_API_KEY if it is set.
"""
from __future__ import annotations

import argparse
import difflib
import os
import re
import time
import unicodedata

import requests

from plasmidpedia.check.library import cited_only
from plasmidpedia.model import cited_papers
from plasmidpedia.model.part_format import paper, paper_id
from plasmidpedia.parts import read_parts, write_papers, write_part
from plasmidpedia.sources.crossref import work
from plasmidpedia.sources.pubmed import fetch_references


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


def crossref(doi: str) -> dict | None:
    if not (m := work(doi)):
        return None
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
    if real.get("doi") and ref.get("doi") and ref["doi"] != real["doi"]:
        out.append(f"DOI {ref['doi']} is {real['doi']}")
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parts", nargs="*", help="slugs (default: every part)")
    ap.add_argument("--write", action="store_true", help="replace what differs with PubMed's record")
    args = ap.parse_args(argv)
    parts = [p for p in read_parts() if not args.parts or p["slug"] in args.parts]
    papers = cited_papers.load()
    cited = {key for p in parts for r in p["references"] if (key := paper_id(r)) in papers} if args.parts else set(papers)
    records = pubmed(sorted(k[5:] for k in cited if k.startswith("pmid:")))
    bad = 0
    for key in sorted(cited):
        kind, _, number = key.partition(":")
        real = records.get(number) if kind == "pmid" else crossref(number)
        why = differences(papers[key], real) if real else ["no such record"]
        if not why:
            continue
        bad += 1
        print(f"{key}: " + "; ".join(why))
        if args.write and kind == "pmid" and real:
            papers[key] = {**papers[key], **paper(fetch_references([number])[0])}
    if args.write:
        write_papers(papers)
    added = [p for p in parts if cited_only(p)] if args.write else []
    for p in added:
        p["references"] += fetch_references(cited_only(p))
        write_part(p)
    print(f"{len(cited)} papers, {bad} differ" + (f"; {len(added)} parts now list what their statements cite" if args.write else ""))
    return 1 if bad and not args.write else 0
