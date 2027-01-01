"""``data/papers.json``: every paper the catalog cites, described once.

A part, a statement or the table of origins names a paper by its PubMed number (``pmid:8980677``), or by its DOI
when PubMed does not have it. ``plasmidpedia build cited-papers --write`` fetches the details of what is missing."""
from __future__ import annotations

import json
import re

from plasmidpedia.parts import part_files
from plasmidpedia.paths import DATA

FILE = DATA / "papers.json"
REQUIRED = ("title", "journal")


def load() -> dict[str, dict]:
    return json.loads(FILE.read_text(encoding="utf-8")) if FILE.exists() else {}


def by_pubmed_number() -> dict[str, dict]:
    """PubMed number -> title, list of authors, journal and year, for the pages that name a paper in a few words."""
    out = {}
    for key, p in load().items():
        journal, _, rest = p["journal"].partition(". ")
        if key.startswith("pmid:") and (year := re.match(r"\d{4}", rest)):
            out[key[5:]] = {"authors": p.get("authors", "").split(", "), "title": p["title"].rstrip("."), "journal": journal, "year": int(year[0])}
    return out


def needed() -> set[str]:
    data = json.loads((DATA / "replicons.json").read_text(encoding="utf-8"))
    out = {f"pmid:{s['pmid']}" for x in [*data["pairs"], *data["replicons"].values()]
           for s in [*x.get("sources", []), x.get("group_source", {})] if s.get("pmid")}
    for f in part_files():
        part = json.loads(f.read_text(encoding="utf-8"))
        out |= {r for r in part.get("references", []) if isinstance(r, str)} | {s["paper"] for s in part.get("statements", []) if s.get("paper")}
    return out


def problems() -> list[str]:
    have, want, how = load(), needed(), "run plasmidpedia build cited-papers --write"
    return ([f"papers.json: {i} is cited but not there: {how}" for i in sorted(want - set(have))]
            + [f"papers.json: {i} is not cited any more: {how}" for i in sorted(set(have) - want)]
            + [f"papers.json: {i} has no {k}" for i, p in have.items() for k in REQUIRED if not p.get(k)])
