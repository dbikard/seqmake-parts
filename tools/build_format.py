#!/usr/bin/env python3
"""FORMAT.md: what our files hold, written from the schema itself, and the version of that format.

The page cannot go out of date: every table comes from ``schema/``. The version is in
``schema/format.json`` with one line per change. A fingerprint of the files that set the
format is stored beside it, so a change of the format without a new version fails the tests.

    python tools/build_format.py                              # write FORMAT.md
    python tools/build_format.py --bump minor "what changed"  # new version, then write
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import key_facts  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCHEMA = ROOT / "schema"
FORMAT = SCHEMA / "format.json"
OUT = ROOT / "FORMAT.md"
SITE = "https://plasmidpedia.github.io"


def _load(name: str) -> dict:
    return json.loads((SCHEMA / name).read_text(encoding="utf-8"))


def _shape(x):
    """A schema without its descriptions: rewording a sentence is no change of format. A property
    may itself be called 'description', so only a text under that key is one."""
    if isinstance(x, dict):
        return {k: _shape(v) for k, v in x.items() if not (k in ("description", "$comment", "title", "$id") and isinstance(v, str))}
    return [_shape(v) for v in x] if isinstance(x, list) else x


def fingerprint() -> str:
    forms = {t: d["value"] for t, d in _load("claim_types.json")["claim_types"].items() if d.get("value")}
    data = [_shape(_load("part.schema.json")), _shape(_load("replicons.schema.json")), _shape(forms)]
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()[:16]


def version() -> str:
    return _load("format.json")["version"]


def bump(kind: str, what: str) -> None:
    f = _load("format.json")
    major, minor, patch = map(int, f["version"].split("."))
    f["version"] = {"major": f"{major + 1}.0.0", "minor": f"{major}.{minor + 1}.0", "patch": f"{major}.{minor}.{patch + 1}"}[kind]
    f["fingerprint"] = fingerprint()
    f["changes"].insert(0, {"version": f["version"], "date": datetime.date.today().isoformat(), "what": what})
    FORMAT.write_text(json.dumps(f, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def _cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def _table(head: tuple, rows: list[tuple]) -> str:
    return "\n".join("| " + " | ".join(map(_cell, r)) + " |" for r in (head, ("---",) * len(head), *rows)) + "\n"


def _kind(p: dict) -> str:
    if "anyOf" in p:
        return " or ".join(_kind(x) for x in p["anyOf"])
    if "enum" in p and len(p["enum"]) <= 6:
        return "one of " + ", ".join(f"`{x}`" for x in p["enum"])
    t = [x for x in (p.get("type") if isinstance(p.get("type"), list) else [p.get("type", "string")]) if x != "null"]
    if t == ["array"]:
        items = p.get("items", {}).get("type", "string")
        return "list" if items == "object" else f"list of {'numbers' if items in ('number', 'integer') else 'texts'}"
    return {"string": "text", "integer": "whole number", "number": "number", "object": "group", "boolean": "true or false"}.get(t[0], t[0])


def _sentence(text: str) -> str:
    return text and text[0].upper() + text[1:] + ("" if text[-1] in ".:" else ".")


def _fields(o: dict, skip: tuple = ()) -> str:
    need = set(o.get("required", []))
    return _table(("Field", "Holds", "", "Meaning"),
                  [(f"`{k}`", _kind(p), "always" if k in need else "", _sentence(p.get("description", ""))) for k, p in o["properties"].items() if k not in skip])


def render() -> str:
    part, types, claims = _load("part.schema.json"), _load("part_types.json")["types"], _load("claim_types.json")
    hosts, substances, pairs = _load("hosts.json")["hosts"], _load("substances.json"), _load("replicons.schema.json")
    props, fmt = part["properties"], _load("format.json")
    feature, claim = props["features"]["items"], props["functional_claims"]["items"]
    obo = lambda kind, n: f"[{n}]({key_facts.OBO}{kind}_{n})"  # noqa: E731
    out = [f"""# The format of our files

<!-- Written by tools/build_format.py from schema/. Do not edit. -->

Every part is one JSON file, and everything else is made from it. This page is written from the schema that checks
the files, so it always matches them. This is version {fmt['version']}.

- One part: `{SITE}/parts/files/<slug>.json`
- All parts: [catalog.json]({SITE}/catalog.json), or the short list [index.json]({SITE}/index.json)
- As RDF: [catalog.ttl]({SITE}/catalog.ttl)
- Compatibility of plasmid origins: [replicons.json]({SITE}/replicons.json), and the papers it cites: [papers.json]({SITE}/papers.json)
- Where parts came from: [stories.json]({SITE}/stories.json), each story once with the parts it is about (`applies_to`)
- The schema: [part.schema.json]({SITE}/schema/part.schema.json)

Store the `slug` of a part, not its name. Renamed, changed and withdrawn parts are listed in
[changes.json](https://github.com/plasmidpedia/plasmidpedia.github.io/blob/main/changes.json).

## A part
""", _fields(part), "\n## Its features\n", _fields(feature), "\nThe `qualifiers` of a feature:\n", _fields(feature["properties"]["qualifiers"]), "\n## Its references\n", _fields(props["references"]["items"]),
           "\n## Its statements\n\nThe entries of `functional_claims`.\n", _fields(claim, ("source",)),
           "\nEvery statement also has a `source`:\n", _fields(claim["properties"]["source"]),
           "\n## Facts with a fixed form\n\nFor these kinds of statements `value` always has the same fields, so parts can be compared.\n"]
    for t, d in claims["claim_types"].items():
        if d.get("value"):
            out += [f"\n### `{t}`\n\n{d['description']}\n", _fields(d["value"])]
    out += ["\n## Compatibility of plasmid origins\n\nEach entry of `pairs` in `replicons.json`.\n", _fields(pairs["properties"]["pairs"]["items"]),
            "\n## Types of parts\n", _table(("Type", "Name", "Meaning"), [(f"`{t['id']}`", t["one"], t["definition"]) for t in types]),
            "\nSome types have narrower kinds, for `subtypes`:\n", _table(("Type", "Value", "Name", "Meaning"), [(f"`{t['id']}`", f"`{s['id']}`", s["label"], s["definition"]) for t in types for s in t.get("subtypes", ())]),
            "\n## Organisms\n\nWith their numbers in the NCBI Taxonomy.\n",
            _table(("Value", "Name", "NCBI Taxonomy"), [(f"`{k}`", h["label"], ", ".join(obo("NCBITaxon", n) for n in h["taxon"])) for k, h in hosts.items()]),
            "\n## Substances\n\nInducers and antibiotics, with their numbers in ChEBI.\n",
            _table(("Name", "ChEBI", "Selects for"), [(k, obo("CHEBI", s["chebi"].split(":")[1]) if s["chebi"] else "", ", ".join(s.get("marker", []))) for k, s in substances["substances"].items()]),
            "\n## Kinds of statements\n", _table(("Type", "Meaning"), [(f"`{t}`", d["description"]) for t, d in claims["claim_types"].items()]),
            "\n## Changes of the format\n\nThe first number goes up when a program that reads the files must be adapted, the second when something was added.\n",
            _table(("Version", "Date", "Change"), [(c["version"], c["date"], c["what"]) for c in fmt["changes"]])]
    return "\n".join(x.rstrip("\n") if x.startswith("|") else x.rstrip("\n") + "\n" for x in out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bump", nargs=2, metavar=("major|minor|patch", "WHAT"))
    a = ap.parse_args()
    if a.bump:
        if a.bump[0] not in ("major", "minor", "patch"):
            ap.error("--bump takes major, minor or patch, then what changed")
        bump(*a.bump)
    OUT.write_text(render(), encoding="utf-8")
    print(f"FORMAT.md: format {version()}")
    if _load("format.json")["fingerprint"] != fingerprint():
        print("the format changed: run python tools/build_format.py --bump minor \"what changed\"")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
