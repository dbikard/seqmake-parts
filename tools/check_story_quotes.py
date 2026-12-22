#!/usr/bin/env python3
"""Look up every quote of the part stories in the source it cites.

    python tools/check_story_quotes.py [key ...]

A quote with a PMID is searched in the PubMed record, then in the full text PubMed Central
serves. A quote found nowhere is listed: the paper may not be open, or the quote may be wrong,
and only reading the source tells which. Quotes that cite a web page or a database record are
counted, not checked. Needs the network, so CI does not run it.

A quote that exists does not make a sentence true: the sentence can still drop a qualifier or
add a cause. That check is a reader's (AUTHORING.md, "Part stories").
"""
from __future__ import annotations

import html
import json
import re
import sys
import time
import unicodedata
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?retmode=xml&"
GREEK = {"α": "alpha", "β": "beta", "λ": "lambda", "φ": "phi", "σ": "sigma", "ω": "omega", "Δ": "delta", "∆": "delta"}


def fetch(query: str) -> str:
    for _ in range(4):
        time.sleep(0.4)  # NCBI allows three requests a second
        try:
            req = urllib.request.Request(EUTILS + query, headers={"User-Agent": "python"})
            return urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "replace")
        except OSError:
            time.sleep(1.5)
    return ""


def plain(text: str) -> str:
    """Letters and digits only, so that markup, spacing and dashes do not matter."""
    text = html.unescape(re.sub(r"<[^>]+>", "", text))
    for greek, name in GREEK.items():
        text = text.replace(greek, name)
    return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKD", text).lower())


def main(keys: list[str]) -> int:
    files = [f for f in sorted((ROOT / "stories").glob("*.json")) if not keys or f.stem in keys]
    quotes = [(f.stem, q) for f in files for q in json.loads(f.read_text(encoding="utf-8"))["facts"]]
    cited = [(k, str(q["source"]["pmid"]), q) for k, q in quotes if q["source"].get("pmid")]
    pmids = sorted({p for _, p, _ in cited})
    records: dict[str, tuple[str, str | None]] = {}
    for i in range(0, len(pmids), 100):
        xml = fetch("db=pubmed&id=" + ",".join(pmids[i:i + 100]))
        for rec in re.findall(r"<PubmedArticle>.*?</PubmedArticle>", xml, re.S):
            head = rec.split("<ReferenceList>")[0]
            pmc = re.search(r'IdType="pmc">PMC(\d+)', head)
            records[re.search(r"<PMID[^>]*>(\d+)", rec)[1]] = plain(head), pmc and pmc[1]
    rest = [(k, p, q) for k, p, q in cited if plain(q["quote"]) not in records.get(p, ("", None))[0]]
    full = {n: plain(fetch(f"db=pmc&id={n}")) for n in sorted({records[p][1] for _, p, _ in rest if records.get(p, ("", None))[1]})}
    lost = [(k, p, q) for k, p, q in rest if plain(q["quote"]) not in full.get(records.get(p, ("", None))[1], "")]
    print(f"{len(quotes)} quotes: {len(cited) - len(lost)} found, {len(quotes) - len(cited)} cite a page or record "
          f"(not checked), {len(lost)} not found")
    for k, p, q in lost:
        print(f"  {k} [{q['sentence']}] PMID {p}: {q['quote'][:110]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
