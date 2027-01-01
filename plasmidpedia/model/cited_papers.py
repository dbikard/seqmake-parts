"""``data/papers.json``: the papers cited for the compatibility and the copy numbers of origins, each described once.

A statement cites a paper by its PubMed number. ``plasmidpedia build cited-papers --write`` fetches what is missing."""
from __future__ import annotations

import json

from plasmidpedia.parts import part_files
from plasmidpedia.paths import DATA

FILE = DATA / "papers.json"
FIELDS = {"authors": list, "title": str, "journal": str, "year": int}


def load() -> dict[str, dict]:
    return json.loads(FILE.read_text(encoding="utf-8")) if FILE.exists() else {}


def needed() -> set[str]:
    data = json.loads((DATA / "replicons.json").read_text(encoding="utf-8"))
    out = {s.get("pmid") for x in [*data["pairs"], *data["replicons"].values()] for s in [*x.get("sources", []), x.get("group_source", {})]}
    for f in part_files():
        text = f.read_text(encoding="utf-8")
        if '"copy_number"' in text:
            out |= {(c.get("source") or {}).get("pmid") for c in json.loads(text).get("functional_claims", []) if c.get("type") == "copy_number"}
    return out - {None, ""}


def problems() -> list[str]:
    have, want = load(), needed()
    out = [f"papers.json: PMID {i} is cited but not there: run plasmidpedia build cited-papers --write" for i in sorted(want - set(have))]
    out += [f"papers.json: PMID {i} is not cited any more: run plasmidpedia build cited-papers --write" for i in sorted(set(have) - want)]
    return out + [f"papers.json: PMID {i}: {k} is missing or of the wrong kind" for i, p in have.items()
                  for k, kind in FIELDS.items() if not isinstance(p.get(k), kind) or not p[k]]
