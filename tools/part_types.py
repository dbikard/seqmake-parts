"""The type of a part, in words a bench biologist uses (Promoter, Resistance gene...).

A part names its type in its own record (``part_type``); ``schema/part_types.json``
defines the types, their labels and the Sequence Ontology terms each may carry, and
``tools/validate_parts.py`` refuses a part without one. This module gives the site,
the manifest and the RDF their labels. Pure Python.
"""
from __future__ import annotations

import json
from pathlib import Path

# id -> {label (plural), one (singular), level, definition, so}, in display order
PART_TYPES: dict[str, dict] = {t["id"]: t for t in json.loads(
    (Path(__file__).resolve().parent.parent / "schema" / "part_types.json").read_text(encoding="utf-8"))["types"]}

# A chip more specific than the type's own label, by SO term.
SO_CHIP: dict[str, str] = {
    "SO:0000165": "Enhancer",
    "SO:0002205": "Response element",
    "SO:0000627": "Insulator",
    "SO:0000036": "S/MAR",
    "SO:0000204": "5' UTR",
    "SO:0000205": "3' UTR",
    "SO:0000243": "IRES",
    "SO:0000551": "polyA signal",
    "SO:0002047": "Pause site",
    "SO:0000436": "ARS",
    "SO:0000577": "Centromere",
    "SO:0000286": "LTR", "SO:0000425": "LTR", "SO:0000426": "LTR", "SO:0000848": "LTR part",
    "SO:0000715": "Packaging signal",
    "SO:0000388": "RRE",
    "SO:0000435": "Polypurine tract",
    "SO:0001979": "RNA stability element",
    "SO:0000481": "ITR",
    "SO:0000684": "cos site",
    "SO:0000420": "Transposon end", "SO:0000421": "Transposon end",
    "SO:0000101": "Transposon end",
    "SO:0000973": "Insertion sequence",
    "SO:0000164": "Splice acceptor",
    "SO:0001246": "miRNA loop",
    "SO:0000380": "Ribozyme",
    "SO:0000313": "Stem-loop",
}

# The same, where the SO term says it for one type only: a direct repeat is the border of a T-DNA, not of a plasmid.
TYPE_CHIP: dict[tuple[str, str], str] = {
    ("SO:0000314", "transposon"): "T-DNA border",
}


def type_label(part_type: str | None) -> str:
    """The plural label: a heading or a filter."""
    return PART_TYPES[part_type]["label"] if part_type in PART_TYPES else "Other parts"


def chip_label(so_term: str | None, part_type: str | None) -> str:
    """The short label shown on one part: its SO term where that says more than the type
    (IRES, polyA signal), else the type's singular."""
    t = PART_TYPES.get(part_type or "", {})
    if t.get("level") == "dna" and (so_term, part_type) in TYPE_CHIP:
        return TYPE_CHIP[so_term, part_type]
    if t.get("level") == "dna" and so_term in SO_CHIP:
        return SO_CHIP[so_term]
    return t.get("one", "Part")
