#!/usr/bin/env python3
"""Descriptions are written for a person (AUTHORING.md, "Writing a description").

Checks what a machine can: length, sentence length, no name repeated in front, no database talk.
The source of the sequence, the notes and the claims stand on the part page too: they name the public
record and how it compares, never the script or the steps that compared them.

    python tools/check_descriptions.py            # every part
    python tools/check_descriptions.py p15A bla   # some parts
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SHORTEST, LONGEST, SENTENCES, WORDS = 60, 360, 3, 32
_ABBREVIATION = re.compile(r"\b(?:[A-Z]|sp|spp|subsp|var|cv|approx|vs|e\.g|i\.e|no|St)\.(?= )")
FORBIDDEN = {
    "an accession number": r"\b(?!PMID|J23[01]\d\d)(?:[A-Z]\d{5}|[A-Z]{2}_?\d{6,9}|[OPQ]\d[A-Z0-9]{3}\d)(?:\.\d+)?\b",
    "a base or residue range": r"\d+\.\.\d+|\b(?:bases?|positions?|residues?|nucleotides?|nt|bp) \d+",
    "a size in parentheses": r"\(\d[\d,]* ?(?:bp|aa|nt|kb|residues)\b[^)]*\)",
    "a citation": r"\bet al\b|\bPMID\b|\bdoi\b|\((?:19|20)\d\d\)",
    "database talk": r"\b(?:records?|deposit(?:s|ed)?|catalog|retired|this part|the part|canonical|GenBank|UniProt|annotated)\b",
    "a quotation": r"(?:^|\s)['‘“\"][^'’”\"]{8,}['’”\"]",
}

WORKSHOP = re.compile(
    r"\btools/|\w\.py\b|\b(?:source_finder|BioPython|PairwiseAligner|efetch|REST (?:API|fetch))\b|\bPython (?:string|substring|script)"
    r"|\bidentity (?:1\.0|0\.\d)|\bnormali[sz]ed_\w+|canonical (?:sequence|isoform)[;,)]|\bbyte|\bseq\[\d"
    r"|\bsource-verified\b|\bindependent(?:ly)?(?: \w+)? (?:re-?)?e?fetch|\bas stored\b|\bstored (?:site|sequence|strand|form)\b"
    r"|\bstored on its\b|not a sequence_source", re.I)


def workshop_talk(part: dict) -> list[str]:
    """Texts of the part page that name our scripts or our checking instead of the public record."""
    prov = part.get("provenance") or {}
    texts = [(k, prov.get(k)) for k in ("sequence_source", "closest_deposit")]
    texts += [(f"note of feature {i}", " ".join(f["qualifiers"].get("note") or [])) for i, f in enumerate(part.get("features") or [])]
    texts += [(f"claim {i} {k}", c.get(k)) for i, c in enumerate(part.get("functional_claims") or [])
              for k in ("label", "comment", "usefulness_rationale")]
    return [f"{where}: our own checking, not the public record: {m[0]!r}" for where, x in texts
            if isinstance(x, str) and (m := WORKSHOP.search(x))]


def sentences(text: str) -> list[str]:
    masked = _ABBREVIATION.sub(lambda m: m[0][:-1] + "\0", text)
    return [s.replace("\0", ".") for s in re.split(r"(?<=[.!?])\s+", masked.strip()) if s]


def problems(name: str, text: str) -> list[str]:
    out, text = [], text.strip()
    if not SHORTEST <= len(text) <= LONGEST:
        out.append(f"{len(text)} characters, not {SHORTEST} to {LONGEST}")
    if text.lower().startswith((f"{name.lower()}:", f"{name.lower()} is", f"{name.lower()} (", f"{name.lower()},")):
        out.append("starts with the name, which stands right above it")
    ss = sentences(text)
    if len(ss) > SENTENCES:
        out.append(f"{len(ss)} sentences, more than {SENTENCES}")
    out += [f"a sentence of {n} words, more than {WORDS}" for s in ss if (n := len(s.split())) > WORDS]
    out += [f"{what}: {m[0].strip()!r}" for what, rx in FORBIDDEN.items() if (m := re.search(rx, text, re.I if what == "database talk" else 0))]
    return out


def main(slugs: list[str]) -> int:
    n = bad = 0
    for f in sorted((ROOT / "parts").glob("*/*.json")):
        if slugs and f.stem not in slugs:
            continue
        d = json.loads(f.read_text(encoding="utf-8"))
        n += 1
        found = problems(d["features"][0]["qualifiers"]["label"][0], d.get("description") or "") + workshop_talk(d)
        bad += bool(found)
        for x in found:
            print(f"{d['slug']}: {x}")
    print(f"descriptions: {bad} of {n} to rewrite")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
