"""How the papers count the residues of a protein part, when not from its first one.

The main feature says so: ``residue_numbering`` (``start[-end]:offset``, comma-separated, from 1 in the part; published
number = position + offset) and ``numbering_source``, whose first words name the scheme: "Ambler numbering, ...",
"Counted as in wild-type GFP (UniProt P42212)". See AUTHORING.md.
"""
from __future__ import annotations

import re


def _main(part: dict) -> dict:
    return next((f["qualifiers"] for f in part.get("features", []) if "parent" not in f["qualifiers"]), {})


def ranges(part: dict) -> list[tuple[int, int, int]]:
    """``(first, last, offset)`` of each range, by position in the part."""
    said = _main(part).get("residue_numbering")
    if not said:
        return []
    size = len(part["sequence"].rstrip("*"))
    read = [re.fullmatch(r"(\d+)(?:-(\d+))?:([+-]\d+)", x).groups() for x in said[0].split(",")]
    firsts = [int(a) for a, _, _ in read[1:]] + [size + 1]
    return [(int(a), int(b) if b else after - 1, int(o)) for (a, b, o), after in zip(read, firsts)]


def published(part: dict, residue: int) -> int | None:
    """The number papers give the residue at this position; None where they give none."""
    return next((residue + o for a, b, o in ranges(part) if a <= residue <= b), None)


def scheme(part: dict) -> str:
    """Who counts so, in a reader's words."""
    said = (_main(part).get("numbering_source") or [""])[0]
    said = re.split(r"[;:]|\.(?= |$)", said)[0]
    return said[0].lower() + said[1:] if said.startswith("Counted") else said


def explained(part: dict, label: str, start: int, end: int) -> str:
    """What the residue numbers in the name of a sub-feature mean, "" when they count from the start of the part.
    ``start`` and ``end`` as in the record: 0-based, the end not included."""
    a, b = published(part, start + 1), published(part, end)
    if a in (None, start + 1) or not re.search(rf"(?<!\d){a}(?!\d)", label):
        return ""
    if end - start == 1 or not re.search(rf"(?<!\d){b}(?!\d)", label):
        return f"Number in the name: {scheme(part)}. Counted from the start of this part, it is residue {start + 1}."
    return f"Numbers in the name: {scheme(part)}. Counted from the start of this part, they are residues {start + 1} {'to' if "-" + str(b) in label else 'and'} {end}."


def missing(part: dict, label: str, start: int, end: int, note: str) -> str:
    """What the note of a sub-feature leaves unsaid about the numbers in its name."""
    told = explained(part, label, start, end)
    number = re.search(r"\d+", label)
    if not told or "umbering" in note or scheme(part) in note or f"esidue {number[0]} of" in note:
        return ""
    if re.search(rf"esidue {start + 1} of this (?:part|sequence)", note):       # only whose number it is
        return told.partition(" Counted from the start")[0]
    return told
