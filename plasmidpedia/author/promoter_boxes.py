"""The -35 and -10 boxes of a promoter, by the criteria of ``plasmidpedia/model/promoter_boxes.py``.

Usage::

    plasmidpedia promoter-boxes --slug Pcat            # a part, its own strand
    plasmidpedia promoter-boxes --seq ACGT... [--tss 41]
    plasmidpedia promoter-boxes --scan                 # parts that would gain boxes
"""
from __future__ import annotations

import argparse
import json
import sys

from plasmidpedia.model.promoter_boxes import predict
from plasmidpedia.parts import part_files, read_part


def _part(slug: str) -> dict:
    return read_part(slug) or sys.exit(f"no part {slug}")


def _has_boxes(d: dict) -> bool:
    """The part already declares a -35 or a -10 (by class or by label)."""
    for f in d["features"][1:]:
        q = f["qualifiers"]
        if (q.get("regulatory_class") or [""])[0] in ("minus_35_signal", "minus_10_signal"):
            return True
        if any(t in (q.get("label") or [""])[0] for t in ("-35", "-10")):
            return True
    return False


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
        for jf in part_files():
            d = json.loads(jf.read_text(encoding="utf-8"))
            if d["features"][0]["type"] != "promoter" or d["molecule_type"] != "DNA" or _has_boxes(d):
                continue
            r, why = predict(d["sequence"])
            if r:
                n += 1
                print(f"{d['features'][0]['qualifiers']['label'][0]}: {why}")
        print(f"{n} promoter part(s) without boxes would gain predicted boxes")
        return 0
    seq = _part(a.slug)["sequence"] if a.slug else (a.seq or "")
    r, why = predict(seq, tss)
    print(("PREDICTED " if r else "NONE ") + why)
    return 0
