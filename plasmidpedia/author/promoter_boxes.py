"""The -35 and -10 boxes of a promoter, by the criteria of ``plasmidpedia/model/promoter_boxes.py``.

Usage::

    plasmidpedia promoter-boxes --slug Pcat            # a part, its own strand
    plasmidpedia promoter-boxes --seq ACGT... [--tss 41]
    plasmidpedia promoter-boxes --scan                 # parts that would gain boxes
"""
from __future__ import annotations

import argparse
import sys

from plasmidpedia.model.part_format import is_protein
from plasmidpedia.model.promoter_boxes import predict
from plasmidpedia.parts import read_part, read_parts


def _part(slug: str) -> dict:
    return read_part(slug) or sys.exit(f"no part {slug}")


def _has_boxes(part: dict) -> bool:
    """The part already declares a -35 or a -10, by class or by name."""
    return any(f.get("regulatory_class") in ("minus_35_signal", "minus_10_signal") or "-35" in f["name"] or "-10" in f["name"]
               for f in part.get("features", []))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--slug")
    ap.add_argument("--seq")
    ap.add_argument("--tss", type=int, help="1-based position of +1 on the sequence")
    ap.add_argument("--scan", action="store_true",
                    help="list promoter parts without boxes that the criteria would give boxes")
    a = ap.parse_args()
    tss = a.tss - 1 if a.tss else None
    if a.scan:
        n = 0
        for d in read_parts():
            if d["genbank_type"] != "promoter" or is_protein(d) or _has_boxes(d):
                continue
            r, why = predict(d["sequence"])
            if r:
                n += 1
                print(f"{d['name']}: {why}")
        print(f"{n} promoter part(s) without boxes would gain predicted boxes")
        return 0
    seq = _part(a.slug)["sequence"] if a.slug else (a.seq or "")
    r, why = predict(seq, tss)
    print(("boxes may be drawn, as predicted: " if r else "draw no boxes (AUTHORING.md, \"Evidence for a sub-feature\"): ") + why)
    return 0
