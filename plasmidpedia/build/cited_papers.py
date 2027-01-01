"""``papers.json``: the papers cited for the compatibility and the copy numbers of origins, each described once.

A statement cites a paper by its PubMed number. The authors, title, journal and year are PubMed's own:

    plasmidpedia build cited-papers            # is every cited paper there, and no other? (no network)
    plasmidpedia build cited-papers --write    # fetch the missing ones from PubMed, drop the ones no longer cited
"""
from __future__ import annotations

import argparse
import html
import json
import re
import urllib.request

from plasmidpedia.model.cited_papers import FILE, load, needed, problems

SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="


def fetch(ids: list[str]) -> dict[str, dict]:
    out = {}
    for n in range(0, len(ids), 100):
        with urllib.request.urlopen(SUMMARY + ",".join(ids[n:n + 100]), timeout=30) as r:
            found = json.load(r)["result"]
        for i in ids[n:n + 100]:
            a = found[i]
            out[i] = {"authors": [x["name"] for x in a["authors"]], "title": re.sub("<[^>]+>", "", html.unescape(a["title"])).strip("[]").rstrip("."),
                      "journal": a["source"], "year": int(a["pubdate"][:4])}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="fetch what is missing from PubMed")
    if ap.parse_args().write:
        have, want = load(), needed()
        new = fetch(sorted(want - set(have), key=int))
        kept = {i: (have | new)[i] for i in sorted(want, key=int)}
        FILE.write_text(json.dumps(kept, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"papers.json: {len(new)} added, {len(set(have) - want)} removed, {len(kept)} papers")
    if bad := problems():
        print("\n".join(bad))
        return 1
    return 0
