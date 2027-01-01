"""What became of the rest of a part, where only a stretch of it was found: read in another frame, put elsewhere, or cut by an intron."""
from __future__ import annotations

import re

from record import _covered_by, _overlap_span, _size, _translate, as_read, bounds, common_run, is_piece_of_part, sequences_of, top_parts

# In this module ``a`` and ``b`` are the positions of its part, from 1, that a piece ``f`` holds, and ``rest``
# is what rest_nearby gives: the positions of another stretch of that part, then its place on the plasmid.


def _circular(rec) -> bool:
    return rec.annotations.get("topology") == "circular"


def _beside(ring, f, n: int, far: int) -> tuple[str, str]:
    """The ``far`` bases in front of a feature and behind it, in its reading direction. ``ring``: three turns of the plasmid."""
    start = n + bounds(f, n)[0] - 1
    end = start + _size(f)
    left, right = (str(as_read(side, f.location.strand)) for side in (ring[start - far:start], ring[end:end + far]))
    return (left, right) if f.location.strand == 1 else (right, left)


# ---------------------------------------------------------------- another stretch of the part, near by

def rest_nearby(f, a: int, b: int, rec, part: tuple | None, cards: dict) -> tuple[int, int, int, int] | None:
    """Another stretch of the same part within 4 kb on the same strand: (its positions in the part, its place here).
    A gene with something put into it, or without its middle, is no lone piece."""
    n, strand, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    dna, protein = sequences_of(part)
    if strand not in (1, -1) or s > e or n < 2 * _size(f) or not (dna or protein):
        return None
    # compared as bases where the part has them, else as residues in each of the three frames
    wanted, seed, unit = (dna, 25, 1) if dna else (protein, 15, 3)
    first, last = (a - 1) // unit, -(-b // unit)            # what the piece holds already
    words = {wanted[i:i + seed]: i for i in [*range(first - seed + 1), *range(last, len(wanted) - seed + 1)]}
    ring, turn = (rec.seq.upper() * 3, n) if _circular(rec) else (rec.seq.upper(), 0)
    far = min(4000, (n - _size(f)) // 2)
    best, longest = None, 0
    for lo, hi in ((max(0, turn + s - 1 - far), turn + s - 1), (turn + e, min(len(ring), turn + e + far))):
        text = str(as_read(ring[lo:hi], strand))
        for shift in range(unit):
            view = text if dna else _translate(rec, text[shift:])
            for i, j, run in _shared_runs(view, wanted, words, seed):
                if run * unit > longest:
                    longest = run * unit
                    start = lo + i * unit + shift if strand == 1 else hi - (i + run) * unit - shift
                    best = (j * unit + 1, (j + run) * unit, start % n + 1, (start + longest - 1) % n + 1)
    if best is None:
        return None
    # not where it belongs to another part that is here whole
    at = best[2] - 1
    if any(g is not f and not is_piece_of_part(g, cards) and _size(g) + 3 >= longest
           and _overlap_span(g, at, at + longest, n) >= longest - 6 for g in top_parts(rec)):
        return None
    return best


def _shared_runs(view: str, wanted: str, words: dict[str, int], seed: int):
    """The stretches two sequences share, from their common ``words`` of ``seed`` letters: (place in each, length)."""
    i = 0
    while i <= len(view) - seed:
        j = words.get(view[i:i + seed])
        if j is None:
            i += 1
            continue
        run = common_run(view[i:], wanted[j:])
        yield i, j, run
        i += run


def rest_beside(f, a: int, b: int, rec, part: tuple | None) -> bool:
    """Whether residues of the missing part of a protein stand within 1.5 kb on the same strand, whatever their codons:
    then it is no half of a split protein (a sensor holds the two parts in the other order)."""
    n, (_, protein) = len(rec.seq), sequences_of(part)
    missing = protein[b // 3:] if a <= 9 else protein[:a // 3]
    if f.location.strand not in (1, -1) or len(missing) < 30:
        return False
    ring = rec.seq.upper() * 3 if _circular(rec) else "N" * n + rec.seq.upper() + "N" * n
    sides = _beside(ring, f, n, min(1500, (n - _size(f)) // 2))
    return any(len(_covered_by(missing, _translate(rec, side[shift:]), 6)) >= 0.4 * len(missing) for side in sides for shift in range(3))


def one_intron(rec, f, a: int, b: int, rest: tuple) -> bool:
    """Between two stretches of a protein, in their order, stands an intron of 40 to 150 bases: a cut from GT to AG
    leaves a reading frame of the right length."""
    strand, (s, e), (x, y, u, v) = f.location.strand, bounds(f, len(rec.seq)), rest
    if s > e or u > v:
        return False
    (begins, _, *first), (goes_on, _, *second) = sorted([(a, b, s, e), (x, y, u, v)])
    in_order = first[1] < second[0] if strand == 1 else second[1] < first[0]
    if not in_order or (begins - 1) % 3:
        return False
    text = str(as_read(rec.seq[min(s, u) - 1:max(e, v)], strand)).upper()
    second_at = (second[0] - first[0]) if strand == 1 else (first[1] - second[1])
    extra = second_at - (goes_on - begins)                  # bases here that the protein does not need
    if not 38 <= extra <= 160 or "*" not in _translate(rec, text):
        return False
    lo, hi = first[1] - first[0] - 8, second_at + 8         # the cuts lie at the edges of the two stretches, or just inside
    for m in re.finditer("(?=GT[AG])", text[lo:hi]):
        cut = lo + m.start()
        for end in range(cut + max(38, extra - 6), min(cut + extra + 6, hi) + 1):
            if text[end - 2:end] == "AG" and (extra - (end - cut)) % 3 == 0 and "*" not in _translate(rec, text[:cut] + text[end:]).rstrip("*"):
                return True
    return False


def open_between(rec, f, a: int, rest: tuple) -> bool:
    """One open frame joins the piece and the other stretch of the protein, about as far apart as in the
    protein itself: it is not broken, but another protein that shares both."""
    strand, (s, e), (x, _, u, v) = f.location.strand, bounds(f, len(rec.seq)), rest
    if s > e or u > v:
        return False
    here, there = (u - s) if strand == 1 else (e - v), x - a         # from the start of one to the start of the other
    if (here - there) % 3 or abs(here - there) > 0.15 * max(abs(there), 300):
        return False
    first = a if here > 0 else x
    text = str(as_read(rec.seq[min(s, u) - 1:max(e, v)], strand))
    return "*" not in _translate(rec, text[-(first - 1) % 3:])


# ---------------------------------------------------------------- right beside the piece

def moved_end(rec, f, a: int, b: int, card: dict, part: tuple | None) -> tuple[str, str] | None:
    """The end of a gene that a piece lacks stands right beside it, a few bases nearer or further than it should:
    the gene is all there but for the bases lost or put in where the piece begins. (what to call it, what to say)"""
    n, (_, protein) = len(rec.seq), sequences_of(part)
    if not card.get("coding") or len(protein) < 30 or f.location.strand not in (1, -1) or a == 1 and card["bp"] - b < 24:
        return None
    s, e = bounds(f, n)
    ring, start, end = rec.seq * 3, n + s - 1, n + e + (n if e < s else 0)
    if f.location.strand == -1:
        ring, start, end = ring.reverse_complement(), 3 * n - end, 3 * n - start
    beginning, ending = protein[1:(a - 1) // 3 - 1], protein[b // 3 + 2:]
    if (at := _found_at(rec, ring, beginning, start - a - 11, start)) is not None:
        if told := _bases_moved((start - at) - (a - 4), a):
            return told
    if (at := _found_at(rec, ring, ending, end - 12, end + 28 + 3 * len(ending))) is not None:
        return _bases_moved((at - end) - (3 * (b // 3 + 2) - b), b)
    return None


def _found_at(rec, ring, residues: str, lo: int, hi: int) -> int | None:
    """Where the ``residues`` are coded between two places of the ``ring``."""
    if len(residues) < 8 or lo < 0:
        return None
    found = ((shift, _translate(rec, str(ring[lo + shift:hi])).find(residues)) for shift in range(3))
    return next((lo + shift + 3 * i for shift, i in found if i >= 0), None)


def _bases_moved(more: int, at: int) -> tuple[str, str] | None:
    """What to say of a gene with ``more`` bases than its part (fewer when negative) near position ``at``."""
    if not more or abs(more) > 12:
        return None
    much, be = (f"{abs(more)} base", "is") if abs(more) == 1 else (f"{abs(more)} bases", "are")
    return (f"{much} {'too many' if more > 0 else 'missing'}",
            f"All of the gene is here, but {much} {be} {'put in' if more > 0 else 'missing'} near position {at:,}"
            + (", which breaks its reading frame." if more % 3 else "."))


def beyond_piece(f, a: int, b: int, rec, part: tuple | None) -> str:
    """What the match of a piece leaves out: the same protein written with other codons, the rest of the
    protein read in the other order, or the same bases behind a small insertion."""
    n, size, (dna, protein) = len(rec.seq), _size(f), sequences_of(part)
    if f.location.strand not in (1, -1) or size >= n or not (dna or protein):
        return ""
    before, after = _beside(rec.seq.upper() * 3, f, n, min(2400, n - size))
    if len(protein) >= 40:
        return _protein_goes_on(f, a, rec, protein, before, after)
    # each side of the piece with what the part has there, both read away from the piece
    sides = ((after, dna[b:], False), (before[::-1], dna[:a - 1][::-1], True))
    return _bases_go_on(sides, a, b) or _other_end_follows(sides, f, rec, len(dna))


def _protein_goes_on(f, a: int, rec, protein: str, before: str, after: str) -> str:
    """The residues of the protein that the piece does not match, read beside it."""
    here = str(f.extract(rec.seq)).upper()
    lead = -(a - 1) % 3                                     # bases that finish a codon begun before the piece
    tail = (len(here) - lead) % 3                           # ... and those of one that ends behind it
    first = (a - 1 + lead) // 3
    last = first + (len(here) - lead) // 3                  # the piece holds the residues protein[first:last]
    if "*" in _translate(rec, here[lead:]).rstrip("*"):
        return ""
    up = _translate(rec, (before + here[:lead])[(len(before) + lead) % 3:]).rpartition("*")[2]
    down = _translate(rec, here[len(here) - tail:] + after).partition("*")[0]

    def is_read(residues: str, side: str) -> bool:
        return len(residues) >= 25 and len(_covered_by(residues, side)) >= 0.9 * len(residues)
    permuted = " The rest of the protein, residues {:,}\u2013{:,}, is read in the same frame {} it: " \
               "all of the protein is here, with its two parts in the other order (circularly permuted)."
    if is_read(protein[:first], down):
        return permuted.format(1, first, "behind")
    if is_read(protein[last:], up):
        return permuted.format(last + 1, len(protein), "before")
    for more in range(1, 13):
        run = common_run(protein[last:], down[more:])
        if run >= 12:
            return (f" Behind {more} residue{'s' * (more > 1)} that the part does not have, "
                    f"it goes on to residue {last + run:,} of {len(protein):,}.")
    return _in_another_frame(rec, protein, last, after, (3 - tail) % 3, stops_here=not down)


def _in_another_frame(rec, protein: str, last: int, after: str, same: int, stops_here: bool) -> str:
    """Behind a base lost or added the gene goes on in another frame. ``same``: the frame it was read in before."""
    missing = protein[last:]
    for shift in (same, (same + 1) % 3, (same + 2) % 3):
        ahead = _covered_by(missing, _translate(rec, after[shift:shift + 3 * len(missing) + 12]), 12)
        if not ahead or min(ahead) > 6:
            continue
        end = min(ahead)
        while end + 1 in ahead:
            end += 1
        to = f"to residue {last + end + 1:,} of {len(protein):,}"
        if shift != same:
            return f" Behind a few bases more or less than in the part, the gene goes on in another frame, {to}."
        if stops_here:
            return f" A stop codon stands where the part has {missing[0]}{last + 1}. The residues behind it are the part's again, {to}."
        return ""
    return ""


def _bases_go_on(sides, a: int, b: int) -> str:
    """Behind up to three bases lost, added or changed the match goes on."""
    for here, wanted, back in sides:
        for more, fewer in ((1, 0), (0, 1), (2, 0), (0, 2), (3, 0), (0, 3), (1, 1)):
            run = common_run(here[more:], wanted[fewer:])
            if run >= 40:
                return f" Beyond a small change the match goes on, to position {a - fewer - run if back else b + fewer + run:,}."
    return ""


def _other_end_follows(sides, f, rec, size: int) -> str:
    """The other end of the part follows, without the stretch in between."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    for here, wanted, back in sides:
        if len(wanted) < 120 or (i := here[:1500].find(wanted[-60:])) < 0:
            continue
        end = i + 60
        run = common_run(here[:end][::-1], wanted[::-1])
        # not where it belongs to another whole part (the beginning of CAG in a CMV promoter)
        clockwise = back == (f.location.strand == -1)
        at = (e + end - run if clockwise else s - 1 - end) % n
        if any(g is not f and _size(g) > run and _overlap_span(g, at + 1, at + run, n) >= run - 6 for g in top_parts(rec)):
            continue
        if run < len(wanted) - 20:
            end_name, x, y = ("beginning", 1, run) if back else ("end", size - run + 1, size)
            return f" The {end_name} of the part, positions {x:,}\u2013{y:,}, is here too: a stretch between them is missing."
    return ""
