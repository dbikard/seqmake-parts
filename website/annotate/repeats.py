"""Repeats: the same bases twice on one plasmid, and hairpins."""
from __future__ import annotations

import re

from record import _called, _join, _overlap_span, _size, bounds, coverage_mask, is_piece_of_part, K, MIN_REPEAT_BP, slug_of, top_parts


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
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": slug_of(f), "start": a + 1, "end": (b + size - 1) % n + 1, "score": 75,
                    "title": f"The two arms of a hairpin around the {name}",
                    "text": f"The same {size:,} bp start at {a + 1:,} and at {b + 1:,}, in opposite directions, with the intron between them. "
                            "RNA read through both folds back on itself, the layout used to silence a gene by RNA interference."})
    return out[:1]


def repeats(rec, cards: dict) -> list[dict]:
    """Two exact copies of a long stretch. Terminal repeats (LTR, ITR) come in
    pairs by design and are left out."""
    n = len(rec.seq)
    seq = str(rec.seq).upper()
    circ = rec.annotations.get("topology") == "circular"
    text = seq + (seq[:K - 1] if circ else "")
    comp = str(rec.seq.reverse_complement()).upper()
    ctext = comp + (comp[:K - 1] if circ else "")
    by_design = coverage_mask([f for f in top_parts(rec)
                               if re.search(r"LTR|ITR|R-U5|repeat|end\b", str(f.qualifiers["label"][0]))], n)
    index: dict[str, int] = {}
    more: dict[str, list[int]] = {}         # further places of a word that is already repeated (a promoter with its enhancer twice)
    direct: dict[int, list[int]] = {}       # distance between the copies -> where the first one matches
    for i in range(len(text) - K + 1):
        k = text[i:i + K]
        if k in index:
            j, d = index[k], i - index[k]
            if circ and d > n - d:          # shorter the other way round
                j, d = i, n - d
            direct.setdefault(d, []).append(j)
            for h in more.get(k, ()):
                j, d = h, i - h
                if circ and d > n - d:
                    j, d = i, n - d
                direct.setdefault(d, []).append(j)
            if len(more.setdefault(k, [])) < 4:
                more[k].append(i)
        else:
            index[k] = i
    inverted: dict[int, list[int]] = {}
    for i in range(len(ctext) - K + 1):
        j = index.get(ctext[i:i + K])
        if j is not None:
            inverted.setdefault((i - j) % n if circ else i - j, []).append(i)
    found = []
    for kind, diag in (("direct", direct), ("inverted", inverted)):
        for off, pos in diag.items():
            pos = sorted(set(pos))
            if circ and pos[0] == 0 and pos[-1] == n - 1 and len(pos) < n:      # a run over the origin is one run
                k = next(k for k in range(1, len(pos)) if pos[k] > pos[k - 1] + 1)
                pos = pos[k:] + [p + n for p in pos[:k]]
            start = prev = pos[0]
            for p in [*pos[1:], None]:
                if p is not None and p == prev + 1:
                    prev = p
                    continue
                length = prev - start + K
                if length >= MIN_REPEAT_BP:
                    if kind == "direct":
                        a, b = sorted((start % n, (start + off) % n))
                        length = min(length, off, n - off if circ else n)       # copies never overlap
                    else:
                        a, b = (start - off) % n, (n - start - length) % n
                    if length >= MIN_REPEAT_BP:
                        found.append((min(length, n), kind, a, b))
                if p is not None:
                    start = prev = p
    out, used = [], set()
    for length, kind, a, b in sorted(found, reverse=True):
        key = frozenset((a // 50, b // 50))
        if a == b or key in used or sum((by_design + by_design)[a:a + length]) > 0.3 * length:
            continue
        used.add(key)
        names = []
        for f in top_parts(rec):
            s = (bounds(f, n)[0] - 1 - a + 5) % n if circ else bounds(f, n)[0] - 1 - a + 5
            if s >= 0 and s + _size(f) <= length + 10 and _size(f) >= 0.3 * length:
                nm = _called(f, cards)
                if nm not in names:
                    names.append(nm)
        around = [_called(f, cards) for f in top_parts(rec)
                  if _size(f) > 1.2 * length and (a - bounds(f, n)[0] + 1) % n + length <= _size(f)]
        what = f" It is a part of {around[0]}." if around else f" It includes {_join(names[:3])}." if names else ""
        if not around and any(_overlap_span(f, a, a + length, n) < 0.9 * _size(f) for f in top_parts(rec) if _called(f, cards) in names[:3]):
            what = ""
        how = "in the same direction" if kind == "direct" else "in opposite directions"
        ring = seq + (seq[:length - 1] if circ else "")
        one = (seq + seq)[a:a + length]
        other = one[::-1].translate(str.maketrans("ACGT", "TGCA"))
        places = sorted({m.start() for x in (one, other) for m in re.finditer(f"(?={x})", ring)})
        if len(places) > 2:
            text = f"Positions {_join([f'{x + 1:,}' for x in places[:6]])} start identical stretches{', some of them in the other direction' if len({one, other}) == 2 and one in ring and other in ring else ''}.{what}"
        else:
            text = f"Positions {a + 1:,} and {b + 1:,} start identical stretches, {how}.{what}"
        times = "twice" if len(places) <= 2 else f"{len(places)} times"
        # copies that overlap are one short unit, repeated
        unit = min((y - x for x, y in zip(places, places[1:])), default=length)
        if len(places) > 2 and unit < length and all((y - x) % unit == 0 for x, y in zip(places, places[1:]) if y - x < length):
            lo, hi = places[0], places[0] + length
            while lo > 0 and seq[lo - 1] == seq[lo - 1 + unit]:
                lo -= 1
            while hi < n and seq[hi] == seq[hi - unit]:
                hi += 1
            out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": lo + 1, "end": hi, "score": 60 + min(20, length / 100),
                        "title": f"A unit of {unit:,} bp repeats {(hi - lo) // unit} times in a row",
                        "text": f"From {lo + 1:,} to {hi:,} the sequence repeats itself every {unit:,} bp."})
            continue
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": a + 1,
                    "end": (a + length - 1) % n + 1, "score": 60 + min(20, length / 100),
                    "title": f"The same {length:,} bp appear {times}",
                    "text": text})
    return out[:1]
