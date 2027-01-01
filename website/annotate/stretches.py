"""The stretches no part explains and the open reading frames in them."""
from __future__ import annotations

import re
from dataclasses import dataclass

from seqmake.annotate.label_format import piece_range
from seqmake.annotate.orf_detect import detect_orfs, unexplained_orfs

from record import (
    MIN_FUSED_BP, MIN_GAP_BP, MIN_ORF_AA, bounds, _called, _cells, coverage_mask, finding, glows, is_piece_of_part, _join, _label, _names,
    _overlap, _overlap_span, own_label, _size, slug_of, spans, top_parts, _translate)
from compare import SKIPPED


def gaps(rec, own=(), least: int = MIN_GAP_BP) -> list[tuple[int, int]]:
    """Stretches of at least MIN_GAP_BP that no catalog feature covers, 0-based
    half-open; on a circular record a gap over the origin has end > n."""
    n = len(rec.seq)
    mask = coverage_mask([f for f in [*rec.features, *own]
                          if f.location is not None and f.type not in ("source", "CDS_unknown")
                          and "fusion" not in f.qualifiers.get("source", [])], n)
    runs, i = [], 0
    while i < n:
        if mask[i]:
            i += 1
            continue
        j = i
        while j < n and not mask[j]:
            j += 1
        runs.append([i, j])
        i = j
    if rec.annotations.get("topology") == "circular" and len(runs) > 1 \
            and runs[0][0] == 0 and runs[-1][1] == n:
        first = runs.pop(0)
        runs[-1][1] = n + first[1]
    return [(a, b) for a, b in runs if b - a >= least]


def repeat_unit(seq: str) -> tuple[str, int] | None:
    """The unit of 2 to 12 bases that a stretch repeats over most of its length, and how often:
    telomere repeats are no gene, though one of their frames is open."""
    for k in range(2, 13):
        if len(seq) > 60 and sum(x == y for x, y in zip(seq, seq[k:])) >= 0.8 * (len(seq) - k):
            words: dict = {}
            for i in range(len(seq) - k + 1):
                words[seq[i:i + k]] = words.get(seq[i:i + k], 0) + 1
            unit = max(words, key=words.get)
            turns = [unit[i:] + unit[:i] for i in range(k)]
            unit = next((u for u in turns if u in ("TTAGGG", "CCCTAA")), unit)
            return (unit, seq.count(unit)) if len(set(unit)) > 1 else None
    return None


# protein: (name of its parts, pairs above the unpaired A, loop, the loop in words)
_COAT_SITES = {"MS2": (2, "A[ACGT][CT]A", 4, "a loop of four bases, ANYA"), "PP7": (4, "ATATGG", 6, "the loop ATATGG")}


# a target between the flanks and the loop of miR-30a, as in the shRNA libraries built on it
_MIR30 = re.compile(r"TGTTGACAGTGAGCG[ACGT]([ACGT]{21})TAGTGAAGCCACAGATGTA([ACGT]{21})[ACGT]TGCC")


def silencing_hairpin(rec) -> list[dict]:
    """The short hairpin cloned in a miR-30a backbone, with the sequence it is aimed at."""
    n, plus, flip = len(rec.seq), str(rec.seq).upper(), str.maketrans("ACGT", "TGCA")
    found = {}
    for way, one in ((1, plus), (-1, plus[::-1].translate(flip))):
        for m in _MIR30.finditer(one + (one[:120] if rec.annotations.get("topology") == "circular" else "")):
            pairs = sum(x == y for x, y in zip(m[1], m[2][::-1].translate(flip)))
            a, b = m.start(1), m.end(2)
            if pairs >= 17 and a < n:
                found[(a if way == 1 else n - b) % n] = (m[1], (b - 1) % n + 1 if way == 1 else (n - a - 1) % n + 1)
    return [finding("design", "", a + 1, e, "A hairpin in the backbone of miR-30a",
                    f"Between the flanks of the microRNA miR-30a stand two arms of 21 bases that pair, with its loop between them. One arm reads {arm}.", 80)
            for a, (arm, e) in sorted(found.items())][:2]


def coat_hairpins(rec) -> list[dict]:
    """Rows of the hairpin that the coat protein of MS2 or PP7 binds: a stem of five pairs, an unpaired A, two pairs
    or four, and a loop with bases of its own. Arrays are often made of copies with other bases in the stems, which no single sequence finds."""
    n, out = len(rec.seq), []
    pair = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
    both = ((1, str(rec.seq).upper()), (-1, str(rec.seq.reverse_complement()).upper()))
    for who, (upper, loop, size, words) in _COAT_SITES.items():
        known = [bounds(f, n) for f in rec.features if slug_of(f).startswith(who) and "coat" not in slug_of(f)]
        long = 11 + 2 * upper + size
        for st, s in both:
            at = [m.start() for m in re.finditer(rf"(?=[ACGT]{{5}}A[ACGT]{{{upper}}}{loop}[ACGT]{{{upper + 5}}})", s)
                  if all((s[m.start() + i], s[m.start() + long - 1 - i]) in pair for i in range(5))
                  and all((s[m.start() + 6 + i], s[m.start() + long - 6 - i]) in pair for i in range(upper))]
            rows, row = [], []
            for i in at:
                if row and i - row[-1] < long:
                    continue
                if row and i - row[-1] > 120:
                    rows, row = [*rows, row], []
                row.append(i)
            for row in [r for r in [*rows, row] if len(r) >= 4]:
                x, y = (row[0], row[-1] + long) if st == 1 else (n - row[-1] - long, n - row[0])
                if sum(x < e and s0 <= y for s0, e in known) >= 0.5 * len(row):
                    continue
                out.append(finding("repeat", f"{who}_stem_loop", x + 1, y, f"A row of {len(row)} hairpins that the {who} coat protein can bind",
                                   f"Each has the shape it binds: a stem with an unpaired A, and {words}. The other bases of the stems vary from copy to copy. "
                                   "In an RNA, such a row lets you follow or capture it with a fusion of the coat protein.", 72))
    return out


def _translated(dna: str, k: int) -> str:
    from Bio.Seq import Seq
    return str(Seq(dna[k:len(dna) - (len(dna) - k) % 3]).translate())


def rows_of_sites(rec, left: list, seqs: dict | None = None) -> list[dict]:
    """Sixteen bases or more that stand three times or more close together where no part lies and no long frame
    is open: the target sites of a microRNA, or the sites of a DNA-binding protein."""
    n, out = len(rec.seq), []
    ring = (rec.seq + rec.seq if rec.annotations.get("topology") == "circular" else rec.seq)
    ring = str(ring).upper()
    for a, b in gaps(rec, [], least=50):
        if any(g["orf_aa"] >= 100 and (a - g["start"] + 1) % n < g["length"] for g in left) or any(g.get("repeat") and (a - g["start"] + 1) % n < g["length"] for g in left):
            continue
        s, at = ring[a:min(b, len(ring))], {}
        # the binding site of GAL4 is CGG, any 11 bases, CCG
        gal = [a - 20 + m.start() for m in re.finditer(r"(?=CGG.{11}CCG)", ring[a - 20:b + 20])] if a >= 20 else []
        gal = [x for i, x in enumerate(gal) if any(17 <= abs(x - y) <= 60 for y in gal[max(0, i - 2):i + 3])]
        if len(gal) >= 3 and gal[-1] - gal[0] <= 60 * len(gal):
            out.append(finding("repeat", "GAL4_UAS", gal[0] % n + 1, (gal[-1] + 16) % n + 1, f"A row of {len(gal)} GAL4 binding sites (UAS)",
                               "Each has the form of a GAL4 site: CGG, 11 bases, CCG.", 66))
            continue
        for i in range(len(s) - 15):
            at.setdefault(s[i:i + 16], []).append(i)
        best = None
        for word, spots in at.items():
            rows, row = [], []
            for i in spots:             # copies that do not overlap, less than 100 bases apart
                if row and i - row[-1] < 16:
                    continue
                if row and i - row[-1] > 100:
                    rows, row = [*rows, row], []
                row.append(i)
            row = max([*rows, row], key=len)
            # no run of a few bases
            if len(row) >= 3 and len(set(word)) >= 3 and len({word[k:k + 2] for k in range(15)}) >= 7 and not any(word[k:] == word[:-k] for k in range(1, 9)) and (best is None or len(row) > len(best)):
                best = row
        if not best:
            continue
        step, lo, hi = min(y - x for x, y in zip(best, best[1:])), 0, 16
        # a repeat may go on into the part drawn beside it
        while hi < min(step, 40) and a + best[-1] + hi < len(ring) and len({ring[a + i + hi] for i in best}) == 1:
            hi += 1
        while hi - lo < min(step, 40) and a + best[0] + lo > 0 and len({ring[a + i + lo - 1] for i in best}) == 1:
            lo -= 1
        x, y = a + best[0] + lo, a + best[-1] + hi
        unit = ring[a + best[0] + lo:a + best[0] + hi]
        # repeats and spacers of one length each, no two spacers alike
        apart = [v - u for u, v in zip(best, best[1:])]
        between = [ring[a + u + hi:a + v + lo] for u, v in zip(best, best[1:])]
        if 23 <= len(unit) <= 40 and max(apart) - min(apart) <= 2 and all(24 <= len(z) <= 50 for z in between) and len(set(between)) == len(between):
            size = f"{len(between[0])}" if len({*map(len, between)}) == 1 else f"{min(map(len, between))} to {max(map(len, between))}"
            out.append(finding("repeat", "", x % n + 1, (y - 1) % n + 1, f"This looks like a CRISPR array: {len(best)} repeats of {len(unit)} bases",
                               f"The repeats read {unit}, or {unit[::-1].translate(str.maketrans('ACGT', 'TGCA'))} on the other strand. "
                               f"Between them stand spacers of {size} bases, each different. In a CRISPR array, the spacers are what the guide RNAs carry to find their targets.", 74))
            continue
        whole = unit
        # a shorter unit that stands there more often is the site itself
        span = ring[x:y]
        for k in range(min(len(unit) - 1, 15), 8, -1):
            words = {unit[i:i + k]: len(re.findall(unit[i:i + k], span)) for i in range(len(unit) - k + 1)}
            word = max(words, key=words.get)
            if words[word] > len(best) and len(set(word)) >= 3:
                # and it may stand once more beside the longer repeat
                every = [m.start() for m in re.finditer(word, ring[a:b])]
                first = next(i for i, v in enumerate(every) if a + v >= x)
                last = max(i for i, v in enumerate(every) if a + v + k <= y)
                while first and every[first] - every[first - 1] <= 100:
                    first -= 1
                while last + 1 < len(every) and every[last + 1] - every[last] <= 100:
                    last += 1
                best, unit = every[first:last + 1], word
                x, y = a + best[0], a + best[-1] + k
                break
        other = whole[::-1].translate(str.maketrans("ACGT", "TGCA"))
        if any(whole in (d := v[0].upper()) or other in d for v in (seqs or {}).values()):
            continue                    # repeats that belong to a part, such as the promoter beside them
        # all copies in one frame, and that frame codes for glycine and serine only
        if not any(v % 3 for v in apart) and any(set(_translated(z, k)) == {"G", "S"} for z in (whole, other) for k in range(3)):
            out.append(finding("repeat", "", x % n + 1, (y - 1) % n + 1, "A linker of glycines and serines",
                               f"The same {len(unit)} bases stand here {len(best)} times. In one frame they code for glycine and serine only.", 40, minor=True))
            continue
        out.append(finding("repeat", "", x % n + 1, (y - 1) % n + 1, f"The same {len(unit)} bases stand here {len(best)} times",
                           f"They read {unit}, or {unit[::-1].translate(str.maketrans('ACGT', 'TGCA'))} on the other strand.", 62))
    return out


def _past_promoters(rec, o, cards: dict):
    """A frame drawn from an ATG inside the promoter or intron that reads into it starts at the first ATG
    behind it (and behind a T7 promoter that follows it)."""
    from types import SimpleNamespace
    segs = list(o.segments or [(o.start, o.end)])
    if len(segs) > 2 or len(segs) == 2 and not (segs[0][1] == len(rec.seq) and segs[1][0] == 0):
        return o                        # exons; two pieces that meet at the origin of the circle are one
    n, at, size = len(rec.seq), 0, sum(e - s for s, e in segs)
    first = segs[0][0] if o.strand == 1 else segs[-1][1]
    spots = []
    for f in top_parts(rec):
        site = re.match("Gateway_att[LR]", slug_of(f))         # an insert starts behind the site it was cloned with
        ires = "IRES" in slug_of(f) and _size(f) >= 300        # it brings a start codon along in its last bases
        if (site or f.location.strand == o.strand and (ires or cards.get(slug_of(f), {}).get("feature_type") in ("promoter", "intron"))) and bounds(f, n)[0] <= bounds(f, n)[1]:
            x, y = bounds(f, n)
            e = ((y - first) if o.strand == 1 else (first - x + 1)) % n     # where it ends, counted along the frame
            spots.append((e - _size(f), e - (2 if site else 12 if ires else 0)))         # the ATG may begin with the last bases of a site
    for s, e in sorted(spots):
        if s <= at + (150 if at else 0) and at < e < size:
            at = e
    k = o.protein_seq.find("M", (at + 2) // 3) if at else 0
    if k <= 0 or o.length_aa - k < 60:
        return o
    cut = 3 * k
    if o.strand == 1:
        while cut >= segs[0][1] - segs[0][0]:
            cut -= segs[0][1] - segs[0][0]
            segs.pop(0)
        segs[0] = (segs[0][0] + cut, segs[0][1])
    else:
        while cut >= segs[-1][1] - segs[-1][0]:
            cut -= segs[-1][1] - segs[-1][0]
            segs.pop()
        segs[-1] = (segs[-1][0], segs[-1][1] - cut)
    return SimpleNamespace(start=segs[0][0], end=segs[-1][1], segments=segs, strand=o.strand, length_bp=size - 3 * k, length_aa=o.length_aa - k, protein_seq=o.protein_seq[k:])


def _shared(o, p) -> int:
    """The bases two reading frames have in common."""
    return sum(max(0, min(e, y) - max(s, x)) for s, e in (o.segments or [(o.start, o.end)]) for x, y in (p.segments or [(p.start, p.end)]))


# the synthetic introns of C. elegans vectors (gtaagtttaaac ... ttttcag)
_WORM_INTRON = re.compile(r"GTAAGTTTAAAC[ACGT]{20,45}TTTCAG")


def _cut_by_intron(rec, o, cards: dict) -> bool:
    """A frame that stops inside a known intron, or starts behind one and is open through the splice, is an exon:
    neither its end nor its start is that of the protein."""
    n, st = len(rec.seq), o.strand
    if o.segments and len(o.segments) > 1:
        return False
    first, last = (o.start, o.end - 1) if st == 1 else (o.end - 1, o.start)       # first and last base, 0-based
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") != "intron" or f.location.strand != st:
            continue
        s, e = bounds(f, n)
        if s > e:
            continue
        if s - 1 <= last < e and not s - 1 <= first < e and (s - 1 - first if st == 1 else first - e + 1) >= 90:
            return True
        gap = (first - e) if st == 1 else (s - 2 - first)
        if 0 <= gap <= 1500 and s > 300 and e + 300 < n:         # with the intron out, the frame goes on 100 codons further up
            joined = rec.seq[s - 301:s - 1] + rec.seq[e:first] if st == 1 else rec.seq[e:e + 300].reverse_complement() + rec.seq[first + 1:s - 1].reverse_complement()
            if "*" not in _translate(rec, str(joined[len(joined) % 3:])):
                return True
    return False


@dataclass
class Fit:
    """A reading frame that fills a stretch, alone or together with a part it runs into."""
    orf: object
    inside: int             # its bases in the stretch
    into: str = ""          # the part read in the same frame
    opens: int = 0          # where it starts, when that part has a start codon of its own
    weight: float = 1       # what speaks for it beside its length


def unexplained(rec, own=(), cards: dict | None = None, known=()) -> list[dict]:
    """The stretches the catalog does not explain, each with the longest open reading
    frame that fills it, so the visitor can look it up. A frame may run on into a known
    part (a gene fused to a fluorescent protein): then it says which, and a stretch
    shorter than MIN_GAP_BP counts too when such a frame spans it."""
    cards = cards or {}
    orfs = _frames(rec, cards)
    big = coverage_mask([f for f in top_parts(rec) if _size(f) >= 90], len(rec.seq))
    found = (_stretch(rec, a, b, orfs, big, own, cards) for a, b in gaps(rec, known, least=MIN_FUSED_BP))
    return sorted((g for g in found if g), key=lambda g: (-g["orf_aa"], -g["length"]))


def _frames(rec, cards: dict) -> list:
    """The open reading frames of the plasmid, without those that an intron cuts and what overlaps them."""
    orfs = [p for o in detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs for p in _at_2a(rec, _past_promoters(rec, o, cards))]
    exons = [o for o in orfs if _cut_by_intron(rec, o, cards)]
    return [o for o in orfs if o not in exons and not any(_shared(o, x) > 0.4 * o.length_bp for x in exons)]


def _stretch(rec, a: int, b: int, orfs: list, big: bytearray, own, cards: dict) -> dict | None:
    """What is said of the stretch from ``a`` to ``b`` (0-based, half-open); None when it is too short for a line of its own."""
    n = len(rec.seq)
    dna = (str(rec.seq).upper() * 2)[a:b]
    way = _from_site_1(rec, a, b)
    fits = [x for o in orfs if (x := _fit(rec, o, a, b, big, own, cards, way))]
    best = max(fits, key=lambda x: x.inside * x.weight, default=None)
    size, protein, into, opens, rival, on = 0, "", "", 0, 0, False
    if best:
        size, protein, into, opens = best.orf.length_aa, best.orf.protein_seq, best.into, best.opens
        rival = _rival(best, fits)
    # a frame that runs on from a part without a start codon of its own (behind a 2A peptide)
    if (run := _runs_on(rec, a, b, cards)) and 3 * len(run[0]) > 0.7 * (best.inside if best else 0):
        protein, into, size, opens, rival, on = *run, len(run[0]), 0, 0, True
    if b - a < MIN_GAP_BP and not (best and into and best.inside >= 0.8 * (b - a)):
        return None
    unit = repeat_unit(dna)
    worm = len(_WORM_INTRON.findall(dna)) or len(_WORM_INTRON.findall(dna[::-1].translate(str.maketrans("ACGT", "TGCA"))))
    if unit or worm:                    # a repeat is no gene, and read through introns, a frame says nothing of the protein
        size, protein, into, opens, rival, on = 0, "", "", 0, 0, False
    frame = best.orf if best and size and not on else None
    held = _bases_in(_segments(frame), a, b, n) if frame else 0
    yours, all_yours = _what_the_file_says(own, a, b, n)
    also = [] if on or unit or not best else ["{:,} to {:,} ({:,} amino acids)".format(*_ends(o, n), o.length_aa) for o in _other_long_frames(best, fits)]
    marker = opens and any(_names(c, k) == into and c.get("marker") and "bacteria" in _cells(c) for k, c in cards.items())
    g = {"also": also, "start": a % n + 1, "end": b if b <= n else b - n, "length": b - a, "yours": yours, "all_yours": all_yours,
         "seq": dna, "into": into, "runs_on": on, "opens": opens, "beyond": bool(frame) and held < frame.length_bp - 3, "whole": held >= b - a,
         "orf": _ends(frame, n) if frame else None, "split": getattr(frame, "split", ""), "marker": marker,
         "orf_aa": size, "protein": protein, "rival_aa": rival,
         **({"repeat": unit[0], "times": unit[1]} if unit else {}), **({"worm": worm} if worm else {})}
    g["frame"] = frame_text(g)
    if g["frame"] and also:
        g["frame"] += f" {'Another long frame lies' if len(also) == 1 else 'Other long frames lie'} in it too, from {_join(also)}."
    return g


def _segments(o) -> list:
    return o.segments or [(o.start, o.end)]


def _ends(o, n: int) -> list[int]:
    """Its first and its last base, from 1, in its reading direction."""
    return [o.start % n + 1, (o.end - 1) % n + 1][::o.strand]


def _bases_in(segs, a: int, b: int, n: int) -> int:
    """How many bases lie between ``a`` and ``b``, which may run over the origin."""
    return sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in segs for d in (0, n))


def _codes(f, rec, start: int = 0) -> str:
    """The residues a feature would encode, read from its base ``start``."""
    return str(f.extract(rec.seq)[start:_size(f) // 3 * 3].translate())


def _fit(rec, o, a: int, b: int, big: bytearray, own, cards: dict, way: int) -> Fit | None:
    """The reading frame ``o`` as an account of the stretch, or None when it has little to do with it."""
    n, segs = len(rec.seq), _segments(o)
    fit = Fit(o, _bases_in(segs, a, b, n))
    # a frame through several stretches with only short sites and tags between them is one protein
    through = fit.inside >= 0.5 * (b - a) and sum(big[i % n] for s, e in segs for i in range(s, e, 3)) < 0.03 * o.length_bp
    if fit.inside < 0.8 * o.length_bp and not through:      # it leaves the stretch: only into a part read in the same frame
        mate = _next_in_frame(rec, o, a, b, cards) if fit.inside >= max(MIN_FUSED_BP, 0.5 * (b - a)) else None
        if mate is None:
            return None
        fit.into = _mate_name(mate, cards)
        if _has_own_start(rec, mate, o.strand, a, b, cards) and not _fused_before(rec, mate, o, a, b, own, cards):
            fit.opens = _ends(o, n)[0]
    here = [f for f in top_parts(rec) if f.location.strand == o.strand and _in_orf(f, segs)]
    # a tag or a cleavage site in the same frame speaks for it
    if any(cards.get(slug_of(f), {}).get("coding") and _size(f) >= 18 and str(f.extract(rec.seq).translate()) in o.protein_seq for f in here):
        fit.weight *= 1.4
    # and so does the gene that the file draws here
    if any(f.type in ("CDS", "gene") and _drawn_in(f, o, a, b, n) and _codes(f, rec, 3).rstrip("*")[-60:] in o.protein_seq for f in own):
        fit.weight *= 3
    # of two frames of about one length, the one behind a promoter is the gene
    fit.weight *= (2 if way == o.strand else 1) if way else _expressed(rec, o.strand, segs, cards)
    return fit


def _drawn_in(f, o, a: int, b: int, n: int) -> bool:
    """A feature of the file on the strand of the frame ``o``, at least half of it in the stretch."""
    return f.location is not None and f.location.strand == o.strand and _size(f) >= 90 and _overlap_span(f, a, b, n) >= 0.5 * _size(f)


def _next_in_frame(rec, o, a: int, b: int, cards: dict):
    """The part read in the frame ``o``; of several, the one next to the stretch."""
    n = len(rec.seq)
    return min((f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("coding") and _size(f) >= 90
                and f.location.strand == o.strand and _in_orf(f, _segments(o)) and str(f.extract(rec.seq).translate())[1:21] in o.protein_seq),
               key=lambda f: min((bounds(f, n)[0] - b) % n, (a - bounds(f, n)[1]) % n), default=None)


def _mate_name(mate, cards: dict) -> str:
    card = cards[slug_of(mate)]
    name = next((r[0] for r in card.get("relatives") or [] if re.match(re.escape(r[0]) + r"(?![A-Za-z0-9.])", _label(mate))), None) or _called(mate, cards)
    return f"a piece of {name}" if is_piece_of_part(mate, cards) and _size(mate) < 0.5 * (card.get("bp") or 0) else name


def _has_own_start(rec, mate, strand: int, a: int, b: int, cards: dict) -> bool:
    """The part next to the stretch begins with a start codon of its own: an open frame before it does not make a fusion."""
    n, card = len(rec.seq), cards[slug_of(mate)]
    s, e = bounds(mate, n)
    if (piece_range(_label(mate)) or (1, 0))[0] > 7 or ((s - b) % n if strand == 1 else (a - e) % n) >= 100:
        return False
    first = str(mate.extract(rec.seq)[:3]).upper()
    if first == "ATG":
        return True
    # GTG and TTG start genes of bacteria; in EGFP and its kin GTG is the second codon
    if first in ("GTG", "TTG") and _cells(card) == ["bacteria"] and not glows(card):
        return True
    # or a residue or two behind one: a gene with a residue added after its first
    before = str(rec.seq[s - 10:s - 1] if strand == 1 else rec.seq[e:e + 9].reverse_complement()).upper() if 10 <= s <= e <= n - 9 else ""
    return "ATG" in (before[:3], before[3:6], before[6:]) and bool(card.get("met"))


def _fused_before(rec, mate, o, a: int, b: int, own, cards: dict) -> bool:
    """A tag, another known protein or a gene of the visitor's file is read in the frame ``o`` in front of the part."""
    n, card = len(rec.seq), cards[slug_of(mate)]
    if card.get("marker") and "bacteria" in _cells(card):
        return False
    s, e = bounds(mate, n)

    def ahead(f) -> bool:
        return f is not mate and f.location is not None and f.location.strand == o.strand and _in_orf(f, _segments(o)) \
            and ((s - bounds(f, n)[1]) if o.strand == 1 else (bounds(f, n)[0] - e)) % n < o.length_bp

    if any(ahead(f) and cards.get(slug_of(f), {}).get("coding") and _size(f) >= 18 and _codes(f, rec) in o.protein_seq for f in top_parts(rec)):
        return True
    for f in own:
        if f.type == "CDS" and f.location is not None and f.location.strand == o.strand and _overlap(f, mate) >= 0.9 * _size(mate) and _overlap_span(f, a, b, n) >= 90:
            return True                 # the file draws one gene over both
        named = f.type in ("CDS", "gene", "sig_peptide", "transit_peptide") or f.type == "misc_feature" and own_label(f) != f.type
        if named and ahead(f) and _drawn_in(f, o, a, b, n) and _codes(f, rec, 3).rstrip("*") in o.protein_seq:
            return True
    return False


def _rival(best: Fit, fits: list[Fit]) -> int:
    """A gene and its mirror image can both be open: neither the length nor the codons tell which is read.
    The residues of the frame on the other strand, or 0."""
    top = best.inside * best.weight
    return next((x.orf.length_aa for x in fits if x.orf.strand != best.orf.strand and not x.into and not best.into
                 and x.inside * x.weight > 0.8 * top and _shared(x.orf, best.orf) > 0.5 * x.orf.length_bp), 0)


def _other_long_frames(best: Fit, fits: list[Fit]) -> list:
    """Up to three long frames beside the first one, in the same stretch, that no longer one faces on the other strand."""
    more: list = []
    for x in sorted(fits, key=lambda x: -x.inside):
        o = x.orf
        if o is best.orf or x.into or o.length_aa < 200 or x.inside < 0.98 * o.length_bp or any(_shared(o, p) > 0.1 * o.length_bp for p in [best.orf, *more]):
            continue
        if not any(y.orf.strand != o.strand and y.orf.length_bp > 0.8 * o.length_bp and _shared(o, y.orf) > 0.5 * o.length_bp for y in fits):
            more.append(o)
    return more[:3]


def _what_the_file_says(own, a: int, b: int, n: int) -> tuple[list[str], bool]:
    """What the visitor's file calls the stretch, and whether one name covers all of it."""
    names, covered = [], 0
    for f in sorted(own, key=_size, reverse=True):
        inside, name = _bases_in(spans(f), a, b, n), own_label(f)
        if f.type not in SKIPPED - {"gene"} and _size(f) >= 60 and inside >= 0.5 * _size(f) and name != f.type and name not in names:
            names.append(name)
            covered = max(covered, inside if _size(f) <= 1.3 * (b - a) else 0)
    return names[:4], len(names) == 1 and covered >= 0.95 * (b - a)


def protein_of(rec, f) -> str:
    """The protein of a gene the visitor's file draws, read from its own first base: "" when a stop codon lies in it."""
    if f.type not in ("CDS", "gene", "mat_peptide", "sig_peptide") or not f.location.strand or _size(f) < 60:
        return ""
    residues = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
    return "" if "*" in residues or "X" in residues else residues


def known_in(rec, protein: str, parts) -> list:
    """Where the ``parts`` lie in the protein, so that a search for the rest leaves them out."""
    return [[at, at + _size(f) // 3] for f in parts for at in [protein.find(str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*"))]]


def _named_in(rec, o, theirs, cards: dict) -> list:
    """The genes of the visitor's file that lie in the frame ``o``, in its reading frame, when none of them is the gene
    of that frame: one with its stop (drawn with or without it) and its start, or a start codon of its own with no known
    protein or tag before it. What the file draws says nothing of the rest of a longer frame. [] when one is its gene."""
    n, out = len(rec.seq), []
    segs = o.segments or [(o.start, o.end)]
    size = sum(e - s for s, e in segs)
    first = o.start if o.strand == 1 else o.end
    def before(f):          # bases of the frame ahead of it
        a, b = bounds(f, n)
        return (a - 1 - first) % n if o.strand == 1 else (first - b) % n
    for f in theirs:
        if f.location.strand != o.strand or (bounds(f, n)[1] - bounds(f, n)[0]) % n + 1 != _size(f):
            continue        # another strand, or a gene in pieces
        lead = before(f)
        tail = size - lead - _size(f)
        if lead % 3 or tail < 0:
            continue
        if tail in (0, 3) and (lead == 0 or str(f.extract(rec.seq)[:3]).upper() in ("ATG", "GTG", "TTG") and not any(
                f.location.strand == o.strand and before(f) % 3 == 0 and before(f) + _size(f) <= lead + 3 for f in top_parts(rec) if _in_orf(f, segs) and cards.get(slug_of(f), {}).get("coding"))):
            return []
        out.append(f)
    return out


def open_frames(rec, cards: dict, least: int = MIN_ORF_AA, starts=("ATG",), theirs=()) -> list[dict]:
    """The open reading frames (start codon to stop) with ``least`` codons or more that lie in nothing already drawn,
    as the engine picks them (``unexplained_orfs``), each as a row for the page, with its ``location``. A frame the engine
    drew already, as a fusion of known parts and unnamed residues, keeps that feature (``location`` None) and its name.
    ``theirs``: the genes only the visitor's file has. A frame that goes on beyond them is listed too, with them in it (``yours``)."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    n = len(rec.seq)
    drawn = [f for f in rec.features if f.location is not None and f.type != "source" and "minor" not in f.qualifiers.get("tier", [])]
    made = [f for f in drawn if "fusion" in f.qualifiers.get("source", [])]
    rows = []
    explained = [f for f in drawn if f not in made]
    hits = [(o, []) for o in unexplained_orfs(rec, least, set(starts), explained)]
    if theirs:
        # the file says which reading frame is the gene's: a longer one on the other strand does not push it out
        seen, own, longest = {(o.start, o.end, o.strand) for o, _ in hits}, set(map(id, theirs)), {}
        known = [iv for f in explained if id(f) not in own for iv in spans(f)]
        for o in detect_orfs(rec, least, set(starts), dedup_alt_starts=False).orfs:       # longest first
            longest.setdefault((o.strand, o.end if o.strand == 1 else o.start), o)
        hits = [(o, _named_in(rec, o, theirs, cards)) for o, _ in hits]
        for o in longest.values():
            covered = {i for s, e in o.segments or [(o.start, o.end)] for x, y in known for i in range(max(s, x), min(e, y))}
            if (o.start, o.end, o.strand) not in seen and o.length_aa - len(covered) // 3 >= least and (held := _named_in(rec, o, theirs, cards)):
                hits.append((o, held))
    for o, held in hits:
        segs = o.segments or [(o.start, o.end)]
        size = sum(e - s for s, e in segs)
        parts = [SimpleLocation(s, e, o.strand) for s, e in segs]
        row = {"label": f"ORF ({o.length_aa:,} codons)", "start": o.start % n + 1, "end": (o.end - 1) % n + 1, "strand": "-" if o.strand == -1 else "+",
               "codons": o.length_aa, "protein": o.protein_seq, "at": [o.start % n + 1, (o.end - 1) % n + 1][::o.strand],
               "location": parts[0] if len(parts) == 1 else CompoundLocation(parts)}
        row["seq"], row["yours"] = str(row["location"].extract(rec.seq)), held
        inside = sorted((f for f in top_parts(rec) if f in drawn and cards.get(slug_of(f), {}).get("coding") and f.location.strand == o.strand and _in_orf(f, segs)
                         and str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*") in o.protein_seq), key=lambda f: (bounds(f, n)[0] - o.start) % n)
        row["holds"] = list(dict.fromkeys(_called(f, cards) for f in inside[::o.strand]))
        row["known"] = known_in(rec, o.protein_seq, inside)
        for f in made:
            if f.location.strand == o.strand and sum(max(0, min(e, y) - max(s, x)) for s, e in segs for x, y in spans(f)) >= 0.8 * size:
                row |= {"location": None, "label": _label(f), "start": bounds(f, n)[0], "end": bounds(f, n)[1]}
        rows.append(row)
    return rows


def lying_in(yours: list, left: list, n: int) -> list[dict]:
    """The features only the file has that lie in an unexplained stretch: the list shows them, so the stretch need not.
    One that covers known parts too (a "backbone") says nothing of the stretch."""
    def at(r):
        return r["start"] - 1, (r["end"] - r["start"]) % n + 1
    out = []
    for f in yours:
        a, size = at(f)
        if any(min(a + size, b + long + d) - max(a, b + d) >= 0.8 * size for b, long in map(at, left) for d in (-n, 0, n)):
            out.append(f)
    return out


def beside_frames(rec, left: list, frames: list) -> list[dict]:
    """The unexplained stretches without the frames and the file's own features drawn in them, which are in the list: what is left
    of a stretch beside them counts from MIN_GAP_BP on."""
    n, mask, out = len(rec.seq), bytearray(len(rec.seq)), []
    for r in frames:
        for s, e in [(r["start"] - 1, r["end"])] if r["start"] <= r["end"] else [(r["start"] - 1, n), (0, r["end"])]:
            mask[s:e] = b"\x01" * (e - s)
    for g in left:
        a, free = g["start"] - 1, "".join("x" if mask[i % n] else "-" for i in range(g["start"] - 1, g["start"] - 1 + g["length"]))
        if "x" not in free:
            out.append(g)
            continue
        for m in re.finditer("-{%d,}" % MIN_GAP_BP, free):
            out.append({"start": (a + m.start()) % n + 1, "end": (a + m.end() - 1) % n + 1, "length": len(m[0]), "seq": g["seq"][m.start():m.end()],
                        "yours": [], "all_yours": False, "frame": "", "orf_aa": 0, "protein": "", "rival_aa": 0})
    return out


def _at_2a(rec, o) -> list:
    """A frame with 2A peptides makes several proteins: each is a frame of its own."""
    from types import SimpleNamespace
    if len(o.segments or []) > 1:
        return [o]
    lo, hi = (o.segments or [(o.start, o.end)])[0]
    ends = sorted(bounds(f, len(rec.seq))[1 if o.strand == 1 else 0] - (0 if o.strand == 1 else 1) for f in top_parts(rec)
                  if re.match(r"[PTEF]2A", slug_of(f)) and f.location.strand == o.strand and _in_orf(f, [(lo, hi)])
                  and str(f.extract(rec.seq).translate()) in o.protein_seq)
    if not ends:
        return [o]
    out = []
    edges = [lo, *ends, hi]
    for k, (s, e) in enumerate(zip(edges, edges[1:])):
        first, last = (k == 0, k == len(edges) - 2)[::o.strand]
        at = (s - lo if o.strand == 1 else hi - e) // 3
        prot = o.protein_seq[at:at + (e - s) // 3].rstrip("*")
        if len(prot) >= 30:
            out.append(SimpleNamespace(start=s, end=e, segments=[(s, e)], strand=o.strand, length_bp=e - s, length_aa=len(prot), protein_seq=prot,
                                       split="up to" if first else "behind" if last else "between"))
    return out


def short_gaps(rec, known=()) -> list[dict]:
    """The stretches too short for a line of their own, longest first: a page that shows
    none would read as if everything had been explained."""
    n = len(rec.seq)
    found = sorted(((b - a, a, b) for a, b in gaps(rec, known, least=60) if b - a < MIN_GAP_BP), reverse=True)[:6]
    return [{"start": a % n + 1, "end": b if b <= n else b - n, "length": size} for size, a, b in sorted(found, key=lambda x: x[1])]


def _from_site_1(rec, a: int, b: int) -> int:
    """In a Gateway clone the gene reads from attB1 or attL1 to attB2 or attL2: the strand it is on, or 0."""
    n, at = len(rec.seq), {}
    for f in top_parts(rec):
        if m := re.match(r"Gateway_att[BL]([12])(?!\d)", slug_of(f)):
            s, e = bounds(f, n)
            if (a - e) % n <= 60 or (e - a) % n <= 60:
                at["left"] = m[1]
            elif (s - b) % n <= 60 or (b - s) % n <= 60:
                at["right"] = m[1]
    return {("1", "2"): 1, ("2", "1"): -1}.get((at.get("left"), at.get("right")), 0)


def _expressed(rec, strand, segs, cards: dict) -> float:
    """What speaks for this frame around it: a promoter part that reads into it or a terminator right behind it (1.4), or both (2)."""
    into = behind = False
    n = len(rec.seq)
    lo, hi = segs[0][0] + 1, segs[-1][1]
    for f in top_parts(rec):
        if f.location.strand != strand or is_piece_of_part(f, cards):
            continue
        kind = cards.get(slug_of(f), {}).get("feature_type")
        s, e = bounds(f, n)
        if kind == "promoter" and ((lo - e if strand == 1 else s - hi) % n) <= 400:
            into = True
        if (kind == "terminator" or "polyA" in slug_of(f)) and ((s - hi if strand == 1 else lo - e) % n) <= 200:
            behind = True
    return 2 if into and behind else 1.4 if into or behind else 1


def frame_text(g: dict) -> str:
    """What is said of the reading frame of a stretch: where it starts and stops and what is
    read with it, nothing on what it may be for. ``g`` is a row of ``unexplained``."""
    n, into, at = g["orf_aa"], g["into"], g.get("orf")
    where = f", from {at[0]:,} to {at[1]:,}," if at else ""
    # a 2A peptide ends one protein and starts the next: each is a piece of the frame
    one = f"An open reading frame of {n:,} codons{where}" if not g.get("split") else \
        f"A piece of an open reading frame, {n:,} codons{where.rstrip(',')} ({'between two 2A peptides' if g['split'] == 'between' else g['split'] + ' a 2A peptide'}),"
    if g.get("repeat"):
        flip = g["repeat"][::-1].translate(str.maketrans("ACGT", "TGCA"))
        return f"The {len(g['repeat'])} bases {g['repeat']} ({flip} on the other strand), repeated {g['times']} times."
    if g.get("worm"):
        return ("It holds a short intron of the kind used in C. elegans vectors." if g["worm"] == 1 else f"It holds {g['worm']} short introns of the kind used in C. elegans vectors.")
    if not n:
        return ""
    two_a = re.search(r"\b[PTEF]2A\b", into or "")
    if g["runs_on"]:
        return (f"The reading frame goes on behind the {into}, for {n:,} codons. The 2A peptide separates what is read there from the protein before it." if two_a
                else f"The reading frame of {into} goes on into this stretch.")       # not how far: an intron may end it earlier or later
    if into:
        if two_a:
            return f"{one} holds {'' if g['whole'] else 'part of '}this stretch and the {into}, which separates the proteins on either side of it."
        if into.startswith("a piece of "):
            return f"{one} holds {'' if g['whole'] else 'part of '}this stretch and {into}."
        if g["opens"] and (g.get("marker") or re.search(r"\bMob\b", into)):
            return ""                   # an open frame that runs into a gene of the backbone by chance
        if g["opens"]:
            return f"{one} leads from this stretch into {into}, which has a start codon of its own."
        return f"{one} holds {'' if g['whole'] else 'part of '}this stretch and {into}."
    # on real plasmids most frames under 200 codons are no gene, nor are those that leave the stretch or face another
    if g["rival_aa"] or not g.get("yours") and n < 200 or g["beyond"] and n < 300:
        return ""
    return (f"{one} lies partly in it." if g["beyond"]
            else f"{one} lies in it." if g.get("split") else f"An open reading frame in it{where} has {n:,} codons.")


def _runs_on(rec, a: int, b: int, cards: dict) -> tuple[str, str] | None:
    """The reading frame of a coding part that ends at the edge of the stretch, read on to its
    stop codon: (protein, name of the part). The part must be read itself, from a start codon:
    the nuclear signal in the tail of SV40 large T antigen, left behind many inserts, is not."""
    read_here = detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs
    n = len(rec.seq)
    ring = rec.seq + rec.seq if rec.annotations.get("topology") == "circular" else rec.seq
    best, closest = None, 0
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if not c.get("coding") or _size(f) % 3 or str(f.extract(rec.seq)[-3:]).upper() in ("TAA", "TAG", "TGA"):
            continue
        if slug_of(f) == "BC2_tag" and str((rec.seq + rec.seq + rec.seq)[f.location.end:f.location.end + 21].translate() if f.location.strand == 1 else "") == "QSYLDSG":
            continue                    # beta-catenin itself, from which the tag was taken
        if is_piece_of_part(f, cards) and _size(f) < 150:       # a few codons that many relatives share name no protein
            continue
        if not any(o.strand == f.location.strand and _in_orf(f, o.segments or [(o.start, o.end)]) and str(f.extract(rec.seq).translate()) in o.protein_seq for o in read_here):
            continue
        s, e = bounds(f, n)
        if f.location.strand == 1:
            at = next((x for x in (e, e + n) if -3 <= a - x <= 60), None)
            dna = str(ring[at:at + n]) if at is not None else ""
        else:
            at = next((x for x in (s - 1, s - 1 + n) if -3 <= x - b <= 60), None)
            top = None if at is None else at + n if at < n and len(ring) > n else at
            dna = str(ring[max(0, top - n):top].reverse_complement()) if at is not None else ""
        read = _translate(rec, dna).partition("*")[0]
        # behind this signal: the tail of large T antigen itself, which vectors keep between the small t intron and the poly(A) signal
        if at is None or slug_of(f) == "SV40_NLS" and read.startswith("EDPKDFP"):
            continue
        # the RNA is spliced, or cuts itself, before the ribosome gets there
        reach = (at, max(at + 3 * len(read), b) + 60) if f.location.strand == 1 else (min(top - 3 * len(read), a) - 60, top)
        if any(g.location.strand == f.location.strand and re.search("intron|ribozyme|Twister", slug_of(g)) and _overlap_span(g, *reach, n) >= 20 for g in top_parts(rec)):
            continue
        # of several parts in one frame, the one next to the stretch: behind a 2A peptide it is another protein
        far = abs(a - at) if f.location.strand == 1 else abs(at - b)
        if len(read) >= MIN_ORF_AA and 3 * len(read) <= (b - a) + 600 and (best is None or far < closest):
            best, closest = (read, _called(f, cards)), far
    return best


def _in_orf(f, segs) -> bool:
    return any(sum(max(0, min(e, y) - max(s, x)) for s, e in segs) >= 0.9 * _size(f) for x, y in spans(f))
