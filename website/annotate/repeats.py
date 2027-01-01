"""Repeats: the same bases twice on one plasmid, short sites in a row, and hairpins."""
from __future__ import annotations

import re

from Bio.Seq import Seq

from record import K, MIN_REPEAT_BP, bounds, _called, coverage_mask, finding, is_piece_of_part, _join, _overlap_span, _size, slug_of, top_parts
from stretches import gaps


def hairpin(rec, cards: dict) -> list[dict]:
    """The same 100 bases or more on both sides of an intron, in opposite directions: the
    insert of a hairpin RNA vector."""
    n = len(rec.seq)
    ring = str(rec.seq).upper() * 2
    out = []
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") != "intron" or is_piece_of_part(f, cards):
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        left, right = ring[max(0, s - 1 + n - 1500):s - 1 + n], (ring + ring)[e:e + 1500]
        back = right[::-1].translate(str.maketrans("ACGT", "TGCA"))
        words = {left[i:i + 40]: i for i in range(len(left) - 39)}
        best = (0, 0, 0)
        for j in range(len(back) - 39):
            i = words.get(back[j:j + 40])
            if i is None or j and i and back[j - 1] == left[i - 1]:
                continue
            k = 40
            while i + k < len(left) and j + k < len(back) and left[i + k] == back[j + k]:
                k += 1
            best = max(best, (k, i, j))
        size, i, j = best
        if size < 100 or len(left) + len(right) > n:
            continue
        a = (s - 1 - len(left) + i) % n
        b = (e + len(right) - j - size) % n
        # the ITRs of an AAV plasmid, or two copies of one part, are no insert of an RNA hairpin
        if any(_overlap_span(g, x, x + size, n) >= 0.5 * size and cards.get(slug_of(g), {}).get("feature_type") != "CDS"
               and re.search("ITR|LTR|TIR|IRS|repeat|lox|FRT|att|promoter|terminator|polyA", slug_of(g) + g.type) for g in top_parts(rec) for x in (a, b)):
            continue
        name = _called(f, cards)
        out.append(finding("repeat", slug_of(f), a + 1, (b + size - 1) % n + 1, f"The two arms of a hairpin around the {name}",
                           f"The same {size:,} bp start at {a + 1:,} and at {b + 1:,}, in opposite directions, with the intron between them. "
                           "RNA read through both folds back on itself, the layout used to silence a gene by RNA interference.", 75))
    return out[:1]


def repeats(rec, cards: dict) -> list[dict]:
    """Two exact copies of a long stretch, the longest. Terminal repeats (LTR, ITR) come in
    pairs by design and are left out."""
    n, circular = len(rec.seq), rec.annotations.get("topology") == "circular"
    by_design = 2 * coverage_mask([f for f in top_parts(rec) if re.search(r"LTR|ITR|R-U5|repeat|end\b", str(f.qualifiers["label"][0]))], n)
    forward, backward = str(rec.seq).upper(), str(rec.seq.reverse_complement()).upper()
    for length, same_way, a, b in sorted(_copies(forward, backward, circular), reverse=True):
        if a != b and sum(by_design[a:a + length]) <= 0.3 * length:
            return [_told(rec, cards, forward, length, same_way, a, b)]
    return []


def _copies(forward: str, backward: str, circular: bool):
    """Each pair of identical stretches: (length, whether both read the same way, where the two start, from 0)."""
    n = len(forward)
    same, turned = _shared_words(forward, backward, circular)
    for same_way, by_distance in ((True, same), (False, turned)):
        for off, places in by_distance.items():
            for start, length in _runs(places, n, circular):
                if same_way:
                    a, b = sorted((start % n, (start + off) % n))
                    length = min(length, off, n - off if circular else n)       # copies never overlap
                else:
                    a, b = (start - off) % n, (n - start - length) % n
                if length >= MIN_REPEAT_BP:
                    yield min(length, n), same_way, a, b


def _shared_words(forward: str, backward: str, circular: bool) -> tuple[dict, dict]:
    """The words of K bases that stand twice, by the distance between the two: on one strand, and on both."""
    n, over = len(forward), K - 1 if circular else 0
    text, back = forward + forward[:over], backward + backward[:over]
    first: dict[str, int] = {}
    further: dict[str, list[int]] = {}      # places of a word that is already repeated (a promoter with its enhancer twice)
    same: dict[int, list[int]] = {}
    for i in range(len(text) - K + 1):
        word = text[i:i + K]
        if word not in first:
            first[word] = i
            continue
        for j in (first[word], *further.get(word, ())):
            d = i - j
            j, d = (i, n - d) if circular and d > n - d else (j, d)         # shorter the other way round
            same.setdefault(d, []).append(j)
        if len(further.setdefault(word, [])) < 4:
            further[word].append(i)
    turned: dict[int, list[int]] = {}
    for i in range(len(back) - K + 1):
        if (j := first.get(back[i:i + K])) is not None:
            turned.setdefault((i - j) % n if circular else i - j, []).append(i)
    return same, turned


def _runs(places: list[int], n: int, circular: bool):
    """Words that follow each other base by base are one stretch: (start, length)."""
    places = sorted(set(places))
    if circular and places[0] == 0 and places[-1] == n - 1 and len(places) < n:      # a run over the origin is one run
        k = next(k for k in range(1, len(places)) if places[k] > places[k - 1] + 1)
        places = places[k:] + [p + n for p in places[:k]]
    start = prev = places[0]
    for p in places[1:]:
        if p != prev + 1:
            yield start, prev - start + K
            start = p
        prev = p
    yield start, prev - start + K


def _told(rec, cards: dict, seq: str, length: int, same_way: bool, a: int, b: int) -> dict:
    n = len(seq)
    ring = seq + (seq[:length - 1] if rec.annotations.get("topology") == "circular" else "")
    one = (seq + seq)[a:a + length]
    other = one[::-1].translate(str.maketrans("ACGT", "TGCA"))
    places = sorted({m.start() for x in (one, other) for m in re.finditer(f"(?={x})", ring)})
    score = 60 + min(20, length / 100)
    # copies that overlap are one short unit, repeated
    unit = min((y - x for x, y in zip(places, places[1:])), default=length)
    if len(places) > 2 and unit < length and all((y - x) % unit == 0 for x, y in zip(places, places[1:]) if y - x < length):
        lo, hi = places[0], places[0] + length
        while lo > 0 and seq[lo - 1] == seq[lo - 1 + unit]:
            lo -= 1
        while hi < n and seq[hi] == seq[hi - unit]:
            hi += 1
        return finding("repeat", "", lo + 1, hi, f"A unit of {unit:,} bp repeats {(hi - lo) // unit} times in a row",
                       f"From {lo + 1:,} to {hi:,} the sequence repeats itself every {unit:,} bp.", score)
    if len(places) > 2:
        both = len({one, other}) == 2 and one in ring and other in ring
        text = f"Positions {_join([f'{x + 1:,}' for x in places[:6]])} start identical stretches{', some of them in the other direction' * both}."
    else:
        text = f"Positions {a + 1:,} and {b + 1:,} start identical stretches, in {'the same direction' if same_way else 'opposite directions'}."
    return finding("repeat", "", a + 1, (a + length - 1) % n + 1, f"The same {length:,} bp appear {'twice' if len(places) <= 2 else f'{len(places)} times'}",
                   text + _what_it_holds(rec, cards, a, length), score)


def _what_it_holds(rec, cards: dict, a: int, length: int) -> str:
    """The part the stretch belongs to, or the parts that make up much of it."""
    n, circular, names = len(rec.seq), rec.annotations.get("topology") == "circular", []
    for f in top_parts(rec):
        s = bounds(f, n)[0] - 1
        if _size(f) > 1.2 * length and (a - s) % n + length <= _size(f):
            return f" It is a part of {_called(f, cards)}."
        ahead = (s - a + 5) % n if circular else s - a + 5
        if ahead >= 0 and ahead + _size(f) <= length + 10 and _size(f) >= 0.3 * length and _called(f, cards) not in names:
            names.append(_called(f, cards))
    # a part of the same name that lies only half in it would make the sentence false
    if not names or any(_overlap_span(f, a, a + length, n) < 0.9 * _size(f) for f in top_parts(rec) if _called(f, cards) in names[:3]):
        return ""
    return f" It includes {_join(names[:3])}."


def rows_of_sites(rec, left: list, seqs: dict | None = None) -> list[dict]:
    """Sixteen bases or more that stand three times or more close together where no part lies and no long frame
    is open: the target sites of a microRNA, or the sites of a DNA-binding protein. ``left`` are the unexplained stretches."""
    n = len(rec.seq)
    ring = str(rec.seq).upper() * (2 if rec.annotations.get("topology") == "circular" else 1)
    told = [g for g in left if g["orf_aa"] >= 100 or g.get("repeat")]
    found = (_gal4_sites(ring, a, b, n) or _row_of_sites(ring, a, b, n, seqs or {}) for a, b in gaps(rec, [], least=50)
             if not any((a - g["start"] + 1) % n < g["length"] for g in told))
    return [x for x in found if x]


def _gal4_sites(ring: str, a: int, b: int, n: int) -> dict | None:
    """The binding site of GAL4 is CGG, any 11 bases, CCG."""
    at = [a - 20 + m.start() for m in re.finditer(r"(?=CGG.{11}CCG)", ring[a - 20:b + 20])] if a >= 20 else []
    at = [x for i, x in enumerate(at) if any(17 <= abs(x - y) <= 60 for y in at[max(0, i - 2):i + 3])]
    if len(at) < 3 or at[-1] - at[0] > 60 * len(at):
        return None
    return finding("repeat", "GAL4_UAS", at[0] % n + 1, (at[-1] + 16) % n + 1, f"A row of {len(at)} GAL4 binding sites (UAS)",
                   "Each has the form of a GAL4 site: CGG, 11 bases, CCG.", 66)


def _row_of_sites(ring: str, a: int, b: int, n: int, seqs: dict) -> dict | None:
    """What stands in a row between ``a`` and ``b``: a CRISPR array, a linker, or sites without a name."""
    row = _longest_row(ring[a:min(b, len(ring))])
    if not row:
        return None
    row = [a + i for i in row]
    apart = [v - u for u, v in zip(row, row[1:])]
    lo, hi = 0, 16
    # a repeat may go on into the part drawn beside it
    while hi < min(*apart, 40) and row[-1] + hi < len(ring) and len({ring[i + hi] for i in row}) == 1:
        hi += 1
    while hi - lo < min(*apart, 40) and row[0] + lo > 0 and len({ring[i + lo - 1] for i in row}) == 1:
        lo -= 1
    x, y = row[0] + lo, row[-1] + hi
    whole = ring[x:row[0] + hi]
    between = [ring[u + hi:v + lo] for u, v in zip(row, row[1:])]
    if 23 <= len(whole) <= 40 and max(apart) - min(apart) <= 2 and all(24 <= len(z) <= 50 for z in between) and len(set(between)) == len(between):
        sizes = sorted({*map(len, between)})
        return finding("repeat", "", x % n + 1, (y - 1) % n + 1, f"This looks like a CRISPR array: {len(row)} repeats of {len(whole)} bases",
                       f"The repeats read {whole}, or {_other_strand(whole)} on the other strand. "
                       f"Between them stand spacers of {sizes[0]}{f' to {sizes[-1]}' if len(sizes) > 1 else ''} bases, each different. "
                       "In a CRISPR array, the spacers are what the guide RNAs carry to find their targets.", 74)
    unit, copies = whole, len(row)
    if shorter := _shorter_unit(ring, a, b, x, y, whole, copies):
        unit, copies, x, y = shorter
    both = (whole, _other_strand(whole))
    if any(z in v[0].upper() for v in seqs.values() for z in both):
        return None                     # repeats that belong to a part, such as the promoter beside them
    place = x % n + 1, (y - 1) % n + 1
    # all copies in one frame, and that frame codes for glycine and serine only
    if not any(d % 3 for d in apart) and any(set(str(Seq(z[k:len(z) - (len(z) - k) % 3]).translate())) == {"G", "S"} for z in both for k in range(3)):
        return finding("repeat", "", *place, "A linker of glycines and serines",
                       f"The same {len(unit)} bases stand here {copies} times. In one frame they code for glycine and serine only.", 40, minor=True)
    return finding("repeat", "", *place, f"The same {len(unit)} bases stand here {copies} times",
                   f"They read {unit}, or {_other_strand(unit)} on the other strand.", 62)


def _other_strand(dna: str) -> str:
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _longest_row(s: str) -> list[int]:
    """Where the word of 16 bases stands that is repeated most often in a row: without overlap, less than 100 bases apart,
    three times at least. Runs of a few bases are no such word."""
    spots: dict[str, list[int]] = {}
    for i in range(len(s) - 15):
        spots.setdefault(s[i:i + 16], []).append(i)
    best: list[int] = []
    for word, at in spots.items():
        if len(at) < 3 or len(set(word)) < 3 or len({word[k:k + 2] for k in range(15)}) < 7 or any(word[k:] == word[:-k] for k in range(1, 9)):
            continue
        rows = [[at[0]]]
        for i in at[1:]:
            if i - rows[-1][-1] > 100:
                rows.append([i])
            elif i - rows[-1][-1] >= 16:
                rows[-1].append(i)
        row = max(rows, key=len)
        if len(row) >= 3 and len(row) > len(best):
            best = row
    return best


def _shorter_unit(ring: str, a: int, b: int, x: int, y: int, unit: str, copies: int) -> tuple[str, int, int, int] | None:
    """A shorter word that stands more often between ``x`` and ``y`` is the site itself: (word, how often, from, to)."""
    for k in range(min(len(unit) - 1, 15), 8, -1):
        words = {unit[i:i + k]: len(re.findall(unit[i:i + k], ring[x:y])) for i in range(len(unit) - k + 1)}
        word = max(words, key=words.get)
        if words[word] <= copies or len(set(word)) < 3:
            continue
        # and it may stand once more beside the longer repeat
        every = [a + m.start() for m in re.finditer(word, ring[a:b])]
        first = next(i for i, v in enumerate(every) if v >= x)
        last = max(i for i, v in enumerate(every) if v + k <= y)
        while first and every[first] - every[first - 1] <= 100:
            first -= 1
        while last + 1 < len(every) and every[last + 1] - every[last] <= 100:
            last += 1
        return word, last - first + 1, every[first], every[last] + k
    return None
