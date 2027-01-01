"""``data/papers.json``: every paper the catalog cites, described once.

Write ``pmid:8980677`` in a part, and let this fetch the authors, title, journal and DOI from PubMed:

    plasmidpedia build cited-papers            # is every cited paper there, and no other? (no network)
    plasmidpedia build cited-papers --write    # fetch the missing ones, drop the ones no longer cited
"""
from __future__ import annotations

import argparse

from plasmidpedia.model.cited_papers import load, needed, problems
from plasmidpedia.model.part_format import paper
from plasmidpedia.parts import write_papers
from plasmidpedia.sources.crossref import reference_from_doi
from plasmidpedia.sources.pubmed import fetch_references
from plasmidpedia.sources.web import load_env


def fetch(keys: list[str]) -> dict[str, dict]:
    numbers = [k[5:] for k in keys if k.startswith("pmid:")]
    found = [r for n in range(0, len(numbers), 100) for r in fetch_references(numbers[n:n + 100])]
    return {f"pmid:{r['pubmed_id']}": paper(r) for r in found} | {k: paper(reference_from_doi(k[4:])) for k in keys if k.startswith("doi:")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="fetch what is missing from PubMed, or from Crossref for a DOI")
    if ap.parse_args().write:
        load_env()
        have, want = load(), needed()
        new = fetch(sorted(want - set(have)))
        write_papers({k: p for k, p in (have | new).items() if k in want})
        print(f"papers.json: {len(new)} added, {len(set(have) - want)} removed, {len(want)} papers")
    if bad := problems():
        print("\n".join(bad))
        return 1
    return 0
