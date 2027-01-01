"""Compatibility of plasmid origins: reads and checks ``data/replicons.json``.

A pair of origins is written once, in that file, and every page and export takes it from there, so two pages
cannot contradict each other. ``for_part`` gives what one part's page says.
"""
from __future__ import annotations

import json
from pathlib import Path

from plasmidpedia.paths import DATA

FILE = DATA / "replicons.json"


def load(path: Path = FILE) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"replicons": {}, "pairs": []}


def source(s: dict) -> dict:
    """A source as the exports carry it: how to find it, and a link."""
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid")
           else f"https://doi.org/{s['doi']}" if s.get("doi") else s["url"])
    name = f"PMID {s['pmid']}" if s.get("pmid") else f"doi:{s['doi']}" if s.get("doi") else "vector map" if s["url"].endswith(".pdf") else "source"
    return {"name": name, "url": url}


def for_part(slug: str, data: dict) -> dict | None:
    """What is known of the replicon ``slug`` belongs to, or None: its group, and the replicons it is
    compatible and incompatible with. A replicon stands for all its parts, so each entry lists them."""
    reps = data["replicons"]
    me = next((r for r, d in reps.items() if slug in d["parts"]), None)
    if me is None:
        return None
    out = {"replicon": me, "name": reps[me]["name"], "compatible_with": [], "incompatible_with": []}
    if reps[me].get("group"):
        out |= {"group": reps[me]["group"], "group_source": source(reps[me]["group_source"])}
    if reps[me].get("note"):
        out["note"] = reps[me]["note"]
    for p in data["pairs"]:
        if me not in (p["a"], p["b"]):
            continue
        other = p["b"] if p["a"] == me else p["a"]
        out["compatible_with" if p["compatible"] else "incompatible_with"].append(
            {"replicon": other, "name": reps[other]["name"], "parts": reps[other]["parts"], "host": p["host"],
             "tested": p["tested"], "sources": [source(s) | {"tested": bool(s.get("tested"))} for s in p["sources"]]}
            | ({"note": p["note"]} if p.get("note") else {}))
    return out


def misplaced(name: str, part: dict) -> list[str]:
    """A part that says itself what its origin is compatible with: the table of origins would not know."""
    return [f"{name}: claim {c['id']!r} says which origins are compatible: write the pair in data/replicons.json instead"
            for c in part.get("functional_claims", []) if c.get("type") == "incompatibility_group"
            and {"compatible_with", "incompatible_with"} & set(c.get("value") or {})]


def problems(data: dict, slugs: set[str], hosts: set[str], schema: dict) -> list[str]:
    """What is wrong in the file: its form, a name nobody has, a pair written twice or both ways."""
    from jsonschema import Draft202012Validator
    out = [f"replicons.json: {'/'.join(map(str, e.path))}: {e.message}" for e in Draft202012Validator(schema).iter_errors(data)]
    if out:
        return out
    reps, owner, seen = data["replicons"], {}, {}
    for r, d in reps.items():
        for s in d["parts"]:
            if s not in slugs:
                out.append(f"replicons.json: {r} lists the part {s!r}, which the catalog does not have")
            if owner.setdefault(s, r) != r:
                out.append(f"replicons.json: the part {s!r} is in both {owner[s]} and {r}")
    for p in data["pairs"]:
        name = f"replicons.json: {p['a']} with {p['b']}"
        out += [f"{name}: no replicon is called {x!r}" for x in (p["a"], p["b"]) if x not in reps]
        if p["host"] not in hosts:
            out.append(f"{name}: host {p['host']!r} is not in schema/hosts.json")
        if p["a"] == p["b"] and p["compatible"]:
            out.append(f"{name}: two plasmids with one origin cannot be compatible")
        key = (frozenset((p["a"], p["b"])), p["host"])
        if key in seen:
            out.append(f"{name}: written twice for {p['host']}" + ("" if seen[key] == p["compatible"] else ", with opposite answers"))
        seen[key] = p["compatible"]
        if p["tested"] != any(s.get("tested") for s in p["sources"]):
            out.append(f"{name}: 'tested' must say whether one of its sources tested it")
    return out
