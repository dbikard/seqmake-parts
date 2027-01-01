"""Findings that follow from where the parts lie: a row of Tet operators, two ITRs of unequal length,
an att site made of two halves, a marker that is read or not.

They name and measure what is there. What a plasmid does, or needs, is not said here.
"""
from __future__ import annotations

import re

from guides import Frame, reverse_complement
from record import _size, bounds, is_piece_of_part, slug_of, top_parts

_ITR = re.compile(r"^AAV2_(vector_)?ITR")


def unequal_itrs(rec, cards: dict) -> list[dict]:
    itr = [f for f in top_parts(rec) if _ITR.match(slug_of(f)) and not is_piece_of_part(f, cards)]
    short = [f for f in itr if slug_of(f) == "AAV2_vector_ITR_119bp"]
    if len(itr) != 2 or len(short) != 1 or {slug_of(f): _size(f) for f in itr} != {"AAV2_vector_ITR_119bp": 119, "AAV2_vector_ITR": 130}:
        return []
    s, e = bounds(short[0], len(rec.seq))
    return [{"kind": "design", "tone": "found", "minor": True, "slug": slug_of(short[0]), "score": 50, "start": s, "end": e,
             "title": "One ITR is 11 bp shorter than the other",
             "text": "It lacks 11 bases of the inner hairpin, a form that many AAV vectors carry."}]


def joined_att(rec, cards: dict) -> list[dict]:
    """A piece of attP that goes on as a piece of the attB of the same phage, or the reverse: what recombination
    between the two leaves."""
    fr, out = Frame(rec), []
    half = [(m[1], m[2], f) for f in top_parts(rec) if is_piece_of_part(f, cards) and (m := re.match(r"(?!Gateway)(.+)_att([PB])", slug_of(f)))]
    for phage, kind, f in half:
        for other, kind2, g in half:
            if phage != other or kind == kind2 or f.location.strand != g.location.strand:
                continue
            (a, b), (c, d) = fr.ends(f), fr.ends(g)
            if (c - a) % fr.n < (a - c) % fr.n and (c - a) % fr.n <= _size(f) + 2 and (d - b) % fr.n < fr.n // 2 and d != b:
                out.append({"kind": "design", "tone": "found", "minor": False, "slug": slug_of(f), "score": 72, "start": a + 1, "end": (d - 1) % fr.n + 1,
                            "title": f"A {phage.replace('_', ' ')} attL or attR site",
                            "text": "Half of it is attP and half is attB, as in the sites an integrase leaves behind."})
    return out


def tet_operators(rec, cards: dict) -> list[dict]:
    """Four Tet operators or more in a row, counted."""
    fr = Frame(rec)
    ops = sorted({fr.ends(f)[0]: f for f in rec.features if f.location is not None
                  and re.match(r"tetO[12]?(_\d+)?( |$)", str(f.qualifiers.get("label", [""])[0]))}.items())
    rows, row = [], []
    for at, f in ops:
        if row and at - row[-1][0] > 100:
            rows.append(row)
            row = []
        row.append((at, f))
    rows = [x for x in rows + [row] if len(x) >= 4]
    if not rows:
        return []
    s, e = rows[0][0][0] + 1, fr.ends(rows[0][-1][1])[1]
    if len(ops) > 28:                   # an array to mark a place on a chromosome: no promoter
        return []
    return [{"kind": "design", "tone": "found", "minor": False, "slug": "tetO2" if "tetO2" in cards else "", "score": 58, "start": s, "end": e,
             "title": f"A row of {len(rows[0])} Tet operators",
             "text": "The Tet operator is the binding site of TetR."}]


def is_read(f, rec) -> bool:
    """The gene starts with ATG, or a frame that does runs into it without a stop codon: a
    ccdB behind an insert that broke its frame harms nobody."""
    n = len(rec.seq)
    minus = f.location.strand == -1
    s, e = bounds(f, n)
    ring = str(rec.seq + rec.seq).upper()
    first = ring[s - 1:s + 2] if not minus else reverse_complement(ring[e - 3:e])
    if first in ("ATG", "GTG", "TTG"):
        return True
    before = ring[(s - 1) % n + n - 900:(s - 1) % n + n] if not minus else reverse_complement(ring[e % n:e % n + 900])
    for i in range(len(before) - 3, -1, -3):
        if before[i:i + 3] in ("TAA", "TAG", "TGA"):
            return False
        if before[i:i + 3] == "ATG":
            return True
    return False


