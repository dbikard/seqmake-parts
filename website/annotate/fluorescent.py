"""Fluorescent proteins in pieces: turned round, cut in two halves, or without their chromophore."""
from __future__ import annotations

import re
from itertools import permutations

from record import (
    _names,
    _overlap_span,
    _size,
    _translate,
    as_read,
    bounds,
    finding,
    glows,
    is_piece_of_part,
    place_in_part,
    sequences_of,
    slug_of,
    top_parts,
)

PERMUTED = ("cpEGFP", "cpsfGFP")       # parts that are circularly permuted already


def dark_chromophore(f, a: int, part: tuple | None, rec) -> str:
    """The three residues of the chromophore, when residue 66 or 67 of GFP is one that makes none."""
    m = re.search(r"(?:VTT[LF]|LS[PH].F).[YWHF]G", sequences_of(part)[1])
    at = m.end() - 3 - (a - 1) // 3 if m else -1            # of the residues of the piece
    if at < 0 or (a - 1) % 3:
        return ""
    three = _translate(rec, str(f.extract(rec.seq)))[at:at + 3]
    return three if len(three) == 3 and (three[1] not in "YWHF" or three[2] != "G") else ""


def other_half(f, first: bool, parts: list, cards: dict, rec):
    """The other end of a fluorescent protein, further on in the same open frame. ``first``: ``f`` holds its beginning."""
    n, strand = len(rec.seq), f.location.strand
    for g in parts:
        card, span = cards.get(slug_of(g), {}), place_in_part(g)
        if g is f or not span or g.location.strand != strand or not glows(card):
            continue
        is_the_end, is_the_beginning = span[0] >= 380 and span[1] >= card["bp"] - 12, span[0] <= 9 and span[1] <= 560
        if not (is_the_end if first else is_the_beginning):
            continue
        beginning, end = (f, g) if first else (g, f)
        left, right = (beginning, end) if strand == 1 else (end, beginning)
        at = bounds(left, n)[1]
        between = (bounds(right, n)[0] - 1 - at) % n
        if between > 900:
            continue
        linker = str(as_read((rec.seq * 2)[at % n:at % n + between], strand))
        lead = -place_in_part(beginning)[1] % 3             # bases that finish the last codon of the beginning
        in_frame = (between - lead) % 3 == (1 - place_in_part(end)[0]) % 3
        if in_frame and "*" not in _translate(rec, linker[lead:]):
            return g
    return None


def turned_round(rec, f, a: int, b: int, rest: tuple) -> bool:
    """The end of a protein is read before its beginning, close by and in one open frame. ``a``, ``b``: the positions of the
    part that ``f`` holds; ``rest``: those of its other stretch, and where that one is."""
    n, strand = len(rec.seq), f.location.strand
    early, late = sorted([(a, b, *bounds(f, n)), rest])
    if late[0] <= early[1] or strand not in (1, -1):
        return False
    lo, hi = (late[2], early[3]) if strand == 1 else (early[2], late[3])
    size = (hi - lo) % n + 1
    apart = ((early[2] - late[3]) if strand == 1 else (late[2] - early[3])) % n
    if apart > 400 or size > 1200:
        return False
    read = str(as_read((rec.seq * 2)[lo - 1:lo - 1 + size], strand))[(1 - late[0]) % 3:]
    from_start_to_start = ((early[2] - late[2]) if strand == 1 else (late[3] - early[3])) % n
    return (from_start_to_start - early[0] + late[0]) % 3 == 0 and "*" not in _translate(rec, read)


def turned_glows(rec, cards: dict, finds: list[dict]) -> None:
    """A fluorescent protein whose second half comes first, in one reading frame: a circularly permuted one, no scraps."""
    n = len(rec.seq)
    shining = [f for f in top_parts(rec) if glows(cards.get(slug_of(f), {})) and slug_of(f) not in PERMUTED and place_in_part(f)]
    for end, beginning in permutations(shining, 2):         # as they are read here
        span = _read_as_one(rec, end, beginning)
        if span is None or any("ermuted" in z["title"] and z["start"] <= span[1] and span[0] <= z["end"] for z in finds):
            continue                    # told already, by its name
        (s, e), (x, y), slug = bounds(end, n), bounds(beginning, n), slug_of(end)
        # its own pieces, and those of other parts in between, are told no longer
        inner = [h for h in top_parts(rec) if h not in (end, beginning) and is_piece_of_part(h, cards)
                 and cards.get(slug_of(h), {}).get("coding") and _overlap_span(h, *span, n) >= 0.9 * _size(h)]
        gone = {(*bounds(h, n), slug_of(h)) for h in inner}
        finds[:] = [z for z in finds if z["kind"] != "piece" or not (
            z["slug"] == slug and z["start"] in (s, x) or (z["start"], z["end"], z["slug"]) in gone)]
        rec.features = [h for h in rec.features if h not in inner]
        finds.append(finding(
            "piece", slug, *span, "A circularly permuted fluorescent protein",
            f"Its second half comes first: what matches {_names(cards[slug], slug)} from residue {(place_in_part(end)[0] + 2) // 3} on is at {s:,}\u2013{e:,}, "
            f"and what matches its first half at {x:,}\u2013{y:,}, in one reading frame. Many fluorescent sensors are built this way. "
            "Relatives of this protein have the same stretches, so the colour is not certain.", 64))
        return


def _read_as_one(rec, end, beginning) -> tuple[int, int] | None:
    """Where a protein lies whose end is read before its beginning, or None when the two are not read as one."""
    n, strand = len(rec.seq), end.location.strand
    if slug_of(end) != slug_of(beginning) or strand != beginning.location.strand:
        return None
    if place_in_part(end)[0] < 380 or place_in_part(beginning)[1] > 560 or place_in_part(beginning)[0] > 200:
        return None
    (s, e), (x, y) = bounds(end, n), bounds(beginning, n)
    lo, hi, apart = (s, y, x - e) if strand == 1 else (x, e, s - y)
    size = (hi - lo) % n + 1
    if apart % n > 360 or size % 3:
        return None
    read = str(as_read((rec.seq * 2)[lo - 1:lo - 1 + size], strand))
    return None if "*" in _translate(rec, read[(1 - place_in_part(end)[0]) % 3:]) else (lo, hi)
