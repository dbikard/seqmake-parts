"""The stretches that no part explains, and the reading frame that fills each."""
from __future__ import annotations

import re
from dataclasses import dataclass

from seqmake.annotate.label_format import piece_range
from seqmake.annotate.orf_detect import detect_orfs

from compare import SKIPPED
from frames import WORM_INTRON, ends_of, lies_in, protein_frames, residues_of, segments_of, shared_bases
from record import (
    MIN_FUSED_BP,
    MIN_GAP_BP,
    MIN_ORF_AA,
    _called,
    _cells,
    _join,
    _label,
    _names,
    _overlap,
    _overlap_span,
    _size,
    _translate,
    as_read,
    bounds,
    complement,
    coverage_mask,
    glows,
    is_piece_of_part,
    own_label,
    slug_of,
    spans,
    top_parts,
)

# ---------------------------------------------------------------- where no part is

def gaps(rec, own=(), least: int = MIN_GAP_BP) -> list[tuple[int, int]]:
    """Stretches of at least ``least`` bases that no catalog feature covers, 0-based
    half-open; on a circular record a gap over the origin has end > n."""
    n = len(rec.seq)
    explains = [f for f in [*rec.features, *own] if f.location is not None and f.type not in ("source", "CDS_unknown")
                and "fusion" not in f.qualifiers.get("source", [])]
    runs = [[m.start(), m.end()] for m in re.finditer(rb"\x00+", coverage_mask(explains, n))]
    over_origin = len(runs) > 1 and runs[0][0] == 0 and runs[-1][1] == n
    if rec.annotations.get("topology") == "circular" and over_origin:
        first = runs.pop(0)
        runs[-1][1] = n + first[1]
    return [(a, b) for a, b in runs if b - a >= least]


def short_gaps(rec, known=()) -> list[dict]:
    """The stretches too short for a line of their own, longest first: a page that shows
    none would read as if everything had been explained."""
    short = sorted(((b - a, a, b) for a, b in gaps(rec, known, least=60) if b - a < MIN_GAP_BP), reverse=True)[:6]
    return [_place(rec, a, b) for _, a, b in sorted(short, key=lambda x: x[1])]


def _place(rec, a: int, b: int) -> dict:
    """A stretch as the page counts it: from 1, and start > end over the origin."""
    n = len(rec.seq)
    return {"start": a % n + 1, "end": b if b <= n else b - n, "length": b - a}


def lying_in(yours: list, left: list, n: int) -> list[dict]:
    """The features only the file has that lie in an unexplained stretch: the list shows them, so the stretch need not.
    One that covers known parts too (a "backbone") says nothing of the stretch."""
    def place(row) -> tuple[int, int]:
        return row["start"] - 1, (row["end"] - row["start"]) % n + 1

    def inside(row) -> bool:
        a, size = place(row)
        return any(min(a + size, b + length + turn) - max(a, b + turn) >= 0.8 * size
                   for b, length in map(place, left) for turn in (-n, 0, n))
    return [row for row in yours if inside(row)]


def beside_frames(rec, left: list, frames: list) -> list[dict]:
    """The unexplained stretches without the frames and the file's own features drawn in them, which are in the list: what is left
    of a stretch beside them counts from MIN_GAP_BP on."""
    n, out = len(rec.seq), []
    drawn = bytearray(n)
    for row in frames:
        s, e = row["start"] - 1, row["end"]
        for a, b in [(s, e)] if s < e else [(s, n), (0, e)]:
            drawn[a:b] = b"\x01" * (b - a)
    for g in left:
        a = g["start"] - 1
        here = bytes(drawn[i % n] for i in range(a, a + g["length"]))
        if 1 not in here:
            out.append(g)
            continue
        for m in re.finditer(rb"\x00{%d,}" % MIN_GAP_BP, here):
            out.append({"start": (a + m.start()) % n + 1, "end": (a + m.end() - 1) % n + 1, "length": len(m[0]),
                        "seq": g["seq"][m.start():m.end()], "yours": [], "all_yours": False, "frame": "",
                        "orf_aa": 0, "protein": "", "rival_aa": 0})
    return out


# ---------------------------------------------------------------- what is said of a stretch

@dataclass
class Fit:
    """A reading frame that fills a stretch, alone or together with a part it runs into."""
    orf: object
    inside: int             # its bases in the stretch
    into: str = ""          # the part read in the same frame
    opens: int = 0          # where it starts, when that part has a start codon of its own
    weight: float = 1       # what speaks for it beside its length

    @property
    def score(self) -> float:
        return self.inside * self.weight


@dataclass
class Reading:
    """What the page tells of the frame in a stretch. Empty when no frame is worth telling of."""
    protein: str = ""
    into: str = ""          # the part it holds too, or the one it comes from
    opens: int = 0
    rival: int = 0          # residues of a frame on the other strand that fits as well
    runs_on: bool = False   # it comes from a part that ends at the edge of the stretch
    frame: object = None    # the frame itself, when it starts on its own


def unexplained(rec, own=(), cards: dict | None = None, known=()) -> list[dict]:
    """The stretches the catalog does not explain, each with the longest open reading
    frame that fills it, so the visitor can look it up. A frame may run on into a known
    part (a gene fused to a fluorescent protein): then it says which, and a stretch
    shorter than MIN_GAP_BP counts too when such a frame spans it."""
    cards = cards or {}
    orfs = protein_frames(rec, cards)
    big = coverage_mask([f for f in top_parts(rec) if _size(f) >= 90], len(rec.seq))
    found = (_stretch(rec, a, b, orfs, big, own, cards) for a, b in gaps(rec, known, least=MIN_FUSED_BP))
    return sorted((g for g in found if g), key=lambda g: (-g["orf_aa"], -g["length"]))


def _stretch(rec, a: int, b: int, orfs: list, big: bytearray, own, cards: dict) -> dict | None:
    """What is said of the stretch from ``a`` to ``b`` (0-based, half-open); None when it is too short for a line of its own."""
    n = len(rec.seq)
    dna = (str(rec.seq).upper() * 2)[a:b]
    way = _from_site_1(rec, a, b)
    fits = [x for o in orfs if (x := _fit(rec, o, a, b, big, own, cards, way))]
    best = max(fits, key=lambda x: x.score, default=None)
    if b - a < MIN_GAP_BP and not (best and best.inside >= 0.8 * (b - a) and (best.into or _runs_on_instead(rec, a, b, best, cards))):
        return None
    repeat = repeat_unit(dna)
    introns = len(WORM_INTRON.findall(dna)) or len(WORM_INTRON.findall(complement(dna)))
    # a repeat is no gene, and read through introns, a frame says nothing of the protein
    reading = Reading() if repeat or introns else _reading(rec, a, b, best, fits, cards)
    others = _other_long_frames(best, fits) if best and not reading.runs_on and not repeat else []
    also = [f"{first:,} to {last:,} ({o.length_aa:,} amino acids)" for o in others for first, last in [ends_of(o, n)]]
    frame = reading.frame
    held = _bases_in(segments_of(frame), a, b, n) if frame else 0
    yours, all_yours = _what_the_file_says(own, a, b, n)
    g = {**_place(rec, a, b), "seq": dna, "yours": yours, "all_yours": all_yours, "also": also,
         "protein": reading.protein, "orf_aa": len(reading.protein), "into": reading.into, "opens": reading.opens,
         "rival_aa": reading.rival, "runs_on": reading.runs_on, "marker": reading.opens and _is_bacterial_marker(reading.into, cards),
         "orf": ends_of(frame, n) if frame else None, "split": getattr(frame, "split", ""),
         "beyond": bool(frame) and held < frame.length_bp - 3, "whole": held >= b - a}
    if repeat:
        g["repeat"], g["times"] = repeat
    if introns:
        g["worm"] = introns
    g["frame"] = frame_text(g)
    if g["frame"] and also:
        g["frame"] += f" {'Another long frame lies' if len(also) == 1 else 'Other long frames lie'} in it too, from {_join(also)}."
    return g


def _reading(rec, a: int, b: int, best: Fit | None, fits: list[Fit], cards: dict) -> Reading:
    """The frame to tell of: the one that fits best, or one that runs on from a part without a start codon of its own
    (behind a 2A peptide)."""
    if run := _runs_on_instead(rec, a, b, best, cards):
        protein, part = run
        return Reading(protein, part, runs_on=True)
    if not best:
        return Reading()
    return Reading(best.orf.protein_seq, best.into, best.opens, _rival(best, fits), frame=best.orf)


def _runs_on_instead(rec, a: int, b: int, best: Fit | None, cards: dict) -> tuple[str, str] | None:
    run = _runs_on(rec, a, b, cards)
    return run if run and 3 * len(run[0]) > 0.7 * (best.inside if best else 0) else None


def _is_bacterial_marker(name: str, cards: dict) -> bool:
    return any(_names(c, slug) == name and c.get("marker") and "bacteria" in _cells(c) for slug, c in cards.items())


def _bases_in(segments, a: int, b: int, n: int) -> int:
    """How many bases lie between ``a`` and ``b``, which may run over the origin."""
    return sum(max(0, min(e + turn, b) - max(s + turn, a)) for s, e in segments for turn in (0, n))


def _what_the_file_says(own, a: int, b: int, n: int) -> tuple[list[str], bool]:
    """What the visitor's file calls the stretch, and whether one name covers all of it."""
    names, covered = [], 0
    for f in sorted(own, key=_size, reverse=True):
        inside, name = _bases_in(spans(f), a, b, n), own_label(f)
        if f.type in SKIPPED - {"gene"} or _size(f) < 60 or inside < 0.5 * _size(f) or name == f.type or name in names:
            continue
        names.append(name)
        covered = max(covered, inside if _size(f) <= 1.3 * (b - a) else 0)
    return names[:4], len(names) == 1 and covered >= 0.95 * (b - a)


def repeat_unit(seq: str) -> tuple[str, int] | None:
    """The unit of 2 to 12 bases that a stretch repeats over most of its length, and how often:
    telomere repeats are no gene, though one of their frames is open."""
    if len(seq) <= 60:
        return None
    for k in range(2, 13):
        if sum(x == y for x, y in zip(seq, seq[k:])) < 0.8 * (len(seq) - k):
            continue
        counts: dict[str, int] = {}
        for i in range(len(seq) - k + 1):
            word = seq[i:i + k]
            counts[word] = counts.get(word, 0) + 1
        unit = max(counts, key=counts.get)
        turns = [unit[i:] + unit[:i] for i in range(k)]
        unit = next((u for u in turns if u in ("TTAGGG", "CCCTAA")), unit)      # as telomeres are written
        return (unit, seq.count(unit)) if len(set(unit)) > 1 else None
    return None


def frame_text(g: dict) -> str:
    """What is said of the reading frame of a stretch: where it starts and stops and what is
    read with it, nothing on what it may be for. ``g`` is a row of ``unexplained``."""
    if g.get("repeat"):
        unit = g["repeat"]
        return f"The {len(unit)} bases {unit} ({complement(unit)} on the other strand), repeated {g['times']} times."
    if g.get("worm"):
        introns = "a short intron" if g["worm"] == 1 else f"{g['worm']} short introns"
        return f"It holds {introns} of the kind used in C. elegans vectors."
    codons, into = g["orf_aa"], g["into"]
    if not codons:
        return ""
    two_a = re.search(r"\b[PTEF]2A\b", into or "")
    if g["runs_on"]:                    # not how far: an intron may end it earlier or later
        return (f"The reading frame goes on behind the {into}, for {codons:,} codons. "
                "The 2A peptide separates what is read there from the protein before it." if two_a
                else f"The reading frame of {into} goes on into this stretch.")
    where = f", from {g['orf'][0]:,} to {g['orf'][1]:,}," if g.get("orf") else ""
    frame = _frame_in_words(codons, where, g.get("split"))
    if into:
        return _with_a_part(g, frame, two_a)
    # on real plasmids most frames under 200 codons are no gene, nor are those that leave the stretch or face another
    if g["rival_aa"] or not g.get("yours") and codons < 200 or g["beyond"] and codons < 300:
        return ""
    if g["beyond"]:
        return f"{frame} lies partly in it."
    return f"{frame} lies in it." if g.get("split") else f"An open reading frame in it{where} has {codons:,} codons."


def _frame_in_words(codons: int, where: str, split: str | None) -> str:
    if not split:
        return f"An open reading frame of {codons:,} codons{where}"
    # a 2A peptide ends one protein and starts the next: each is a piece of the frame
    beside = "between two 2A peptides" if split == "between" else f"{split} a 2A peptide"
    return f"A piece of an open reading frame, {codons:,} codons{where.rstrip(',')} ({beside}),"


def _with_a_part(g: dict, frame: str, two_a) -> str:
    """The text on a frame that holds a part beside the stretch."""
    into, this = g["into"], "this stretch" if g["whole"] else "part of this stretch"
    if two_a:
        return f"{frame} holds {this} and the {into}, which separates the proteins on either side of it."
    if g["opens"] and not into.startswith("a piece of "):
        # an open frame that runs into a gene of the backbone does so by chance
        by_chance = g.get("marker") or re.search(r"\bMob\b", into)
        return "" if by_chance else f"{frame} leads from this stretch into {into}, which has a start codon of its own."
    return f"{frame} holds {this} and {into}."


# ---------------------------------------------------------------- which frame fills it

def _fit(rec, o, a: int, b: int, big: bytearray, own, cards: dict, way: int) -> Fit | None:
    """The reading frame ``o`` as an account of the stretch, or None when it has little to do with it.
    ``big``: a mask of the parts of 90 bases or more; ``way``: the strand that the cloning sites around it tell, or 0."""
    n, segments = len(rec.seq), segments_of(o)
    fit = Fit(o, _bases_in(segments, a, b, n))
    # a frame through several stretches with only short sites and tags between them is one protein
    in_big_parts = sum(big[i % n] for s, e in segments for i in range(s, e, 3))
    through = fit.inside >= 0.5 * (b - a) and in_big_parts < 0.03 * o.length_bp
    if fit.inside < 0.8 * o.length_bp and not through:      # it leaves the stretch: only into a part read in the same frame
        mate = _next_in_frame(rec, o, a, b, cards) if fit.inside >= max(MIN_FUSED_BP, 0.5 * (b - a)) else None
        if mate is None:
            return None
        fit.into = _mate_name(mate, cards)
        if _has_own_start(rec, mate, o.strand, a, b, cards) and not _fused_before(rec, mate, o, a, b, own, cards):
            fit.opens = ends_of(o, n)[0]
    if _holds_a_tag(rec, o, cards):
        fit.weight *= 1.4
    if _is_drawn_by_the_file(rec, o, a, b, own):
        fit.weight *= 3
    # of two frames of about one length, the one behind a promoter is the gene
    if way:
        fit.weight *= 2 if way == o.strand else 1
    else:
        fit.weight *= _expressed(rec, o.strand, segments, cards)
    return fit


def _holds_a_tag(rec, o, cards: dict) -> bool:
    """A tag or a cleavage site is read in the same frame."""
    return any(f.location.strand == o.strand and lies_in(f, segments_of(o)) and cards.get(slug_of(f), {}).get("coding")
               and _size(f) >= 18 and str(f.extract(rec.seq).translate()) in o.protein_seq for f in top_parts(rec))


def _is_drawn_by_the_file(rec, o, a: int, b: int, own) -> bool:
    """The visitor's file draws this gene here."""
    return any(f.type in ("CDS", "gene") and _drawn_in(f, o, a, b, len(rec.seq))
               and residues_of(f, rec, 3).rstrip("*")[-60:] in o.protein_seq for f in own)


def _drawn_in(f, o, a: int, b: int, n: int) -> bool:
    """A feature of the file on the strand of the frame ``o``, at least half of it in the stretch."""
    return (f.location is not None and f.location.strand == o.strand and _size(f) >= 90
            and _overlap_span(f, a, b, n) >= 0.5 * _size(f))


def _from_site_1(rec, a: int, b: int) -> int:
    """In a Gateway clone the gene reads from attB1 or attL1 to attB2 or attL2: the strand it is on, or 0."""
    n, left, right = len(rec.seq), None, None
    for f in top_parts(rec):
        if m := re.match(r"Gateway_att[BL]([12])(?!\d)", slug_of(f)):
            s, e = bounds(f, n)
            if (a - e) % n <= 60 or (e - a) % n <= 60:
                left = m[1]
            elif (s - b) % n <= 60 or (b - s) % n <= 60:
                right = m[1]
    return {("1", "2"): 1, ("2", "1"): -1}.get((left, right), 0)


def _expressed(rec, strand, segments, cards: dict) -> float:
    """What speaks for this frame around it: a promoter part that reads into it or a terminator right behind it (1.4), or both (2)."""
    promoter = terminator = False
    n = len(rec.seq)
    lo, hi = segments[0][0] + 1, segments[-1][1]
    for f in top_parts(rec):
        if f.location.strand != strand or is_piece_of_part(f, cards):
            continue
        kind = cards.get(slug_of(f), {}).get("genbank_type")
        s, e = bounds(f, n)
        ahead, behind = (lo - e, s - hi) if strand == 1 else (s - hi, lo - e)       # bases from the part to the frame
        if kind == "promoter" and ahead % n <= 400:
            promoter = True
        if (kind == "terminator" or "polyA" in slug_of(f)) and behind % n <= 200:
            terminator = True
    return 2 if promoter and terminator else 1.4 if promoter or terminator else 1


def _rival(best: Fit, fits: list[Fit]) -> int:
    """A gene and its mirror image can both be open: neither the length nor the codons tell which is read.
    The residues of the frame on the other strand, or 0."""
    if best.into:
        return 0
    return next((x.orf.length_aa for x in fits if x.orf.strand != best.orf.strand and not x.into
                 and x.score > 0.8 * best.score and shared_bases(x.orf, best.orf) > 0.5 * x.orf.length_bp), 0)


def _other_long_frames(best: Fit, fits: list[Fit]) -> list:
    """Up to three long frames beside the first one, in the same stretch, that no longer one faces on the other strand."""
    def faced(o) -> bool:
        return any(y.orf.strand != o.strand and y.orf.length_bp > 0.8 * o.length_bp
                   and shared_bases(o, y.orf) > 0.5 * o.length_bp for y in fits)
    more: list = []
    for x in sorted(fits, key=lambda x: -x.inside):
        o = x.orf
        if o is best.orf or x.into or o.length_aa < 200 or x.inside < 0.98 * o.length_bp:
            continue
        if not any(shared_bases(o, p) > 0.1 * o.length_bp for p in [best.orf, *more]) and not faced(o):
            more.append(o)
    return more[:3]


# ---------------------------------------------------------------- a frame that runs into a part, or out of one

def _next_in_frame(rec, o, a: int, b: int, cards: dict):
    """The part read in the frame ``o``; of several, the one next to the stretch."""
    n = len(rec.seq)

    def read_in_it(f) -> bool:
        return (cards.get(slug_of(f), {}).get("coding") and _size(f) >= 90 and f.location.strand == o.strand
                and lies_in(f, segments_of(o)) and str(f.extract(rec.seq).translate())[1:21] in o.protein_seq)

    def distance(f) -> int:
        s, e = bounds(f, n)
        return min((s - b) % n, (a - e) % n)
    return min(filter(read_in_it, top_parts(rec)), key=distance, default=None)


def _mate_name(mate, cards: dict) -> str:
    """What the text calls the part that a frame runs into: a named relative by its own name."""
    card, label = cards[slug_of(mate)], _label(mate)
    relatives = (r[0] for r in card.get("relatives") or [])
    name = next((r for r in relatives if re.match(re.escape(r) + r"(?![A-Za-z0-9.])", label)), None) or _called(mate, cards)
    lesser_half = is_piece_of_part(mate, cards) and _size(mate) < 0.5 * (card.get("bp") or 0)
    return f"a piece of {name}" if lesser_half else name


def _has_own_start(rec, mate, strand: int, a: int, b: int, cards: dict) -> bool:
    """The part next to the stretch begins with a start codon of its own: an open frame before it does not make a fusion."""
    n, card = len(rec.seq), cards[slug_of(mate)]
    s, e = bounds(mate, n)
    first_position = (piece_range(_label(mate)) or (1, 0))[0]
    if first_position > 7 or ((s - b) % n if strand == 1 else (a - e) % n) >= 100:
        return False
    first = str(mate.extract(rec.seq)[:3]).upper()
    if first == "ATG":
        return True
    # GTG and TTG start genes of bacteria; in EGFP and its kin GTG is the second codon
    if first in ("GTG", "TTG") and _cells(card) == ["bacteria"] and not glows(card):
        return True
    # or a residue or two behind one: a gene with a residue added after its first
    if not 10 <= s <= e <= n - 9:
        return False
    before = str(as_read(rec.seq[s - 10:s - 1] if strand == 1 else rec.seq[e:e + 9], strand)).upper()
    return "ATG" in (before[:3], before[3:6], before[6:]) and bool(card.get("met"))


def _fused_before(rec, mate, o, a: int, b: int, own, cards: dict) -> bool:
    """A tag, another known protein or a gene of the visitor's file is read in the frame ``o`` in front of the part."""
    n, card = len(rec.seq), cards[slug_of(mate)]
    if card.get("marker") and "bacteria" in _cells(card):
        return False
    s, e = bounds(mate, n)

    def ahead(f) -> bool:
        if f is mate or f.location is None or f.location.strand != o.strand or not lies_in(f, segments_of(o)):
            return False
        start, end = bounds(f, n)
        return ((s - end) if o.strand == 1 else (start - e)) % n < o.length_bp

    def draws_over_both(f) -> bool:
        return (f.type == "CDS" and f.location is not None and f.location.strand == o.strand
                and _overlap(f, mate) >= 0.9 * _size(mate) and _overlap_span(f, a, b, n) >= 90)

    def names_a_protein(f) -> bool:
        return f.type in ("CDS", "gene", "sig_peptide", "transit_peptide") or f.type == "misc_feature" and own_label(f) != f.type

    if any(ahead(f) and cards.get(slug_of(f), {}).get("coding") and _size(f) >= 18 and residues_of(f, rec) in o.protein_seq
           for f in top_parts(rec)):
        return True
    return any(draws_over_both(f) or names_a_protein(f) and ahead(f) and _drawn_in(f, o, a, b, n)
               and residues_of(f, rec, 3).rstrip("*") in o.protein_seq for f in own)


def _runs_on(rec, a: int, b: int, cards: dict) -> tuple[str, str] | None:
    """The reading frame of a coding part that ends at the edge of the stretch, read on to its
    stop codon: (protein, name of the part). Of several parts in one frame, the one next to the
    stretch: behind a 2A peptide it is another protein."""
    frames = detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs
    best, closest = None, 0
    for f in top_parts(rec):
        if not _may_run_on(rec, f, frames, cards):
            continue
        at, read = _read_behind(rec, f, a, b)
        # behind this signal: the tail of large T antigen itself, which vectors keep between the small t intron and the poly(A) signal
        if at is None or slug_of(f) == "SV40_NLS" and read.startswith("EDPKDFP") or _spliced_before(rec, f, at, a, b, len(read)):
            continue
        far = abs(a - at) if f.location.strand == 1 else abs(at - b)
        if len(read) >= MIN_ORF_AA and 3 * len(read) <= (b - a) + 600 and (best is None or far < closest):
            best, closest = (read, _called(f, cards)), far
    return best


def _may_run_on(rec, f, frames: list, cards: dict) -> bool:
    """A coding part without a stop codon that is read itself, from a start codon: the nuclear signal in the tail of
    SV40 large T antigen, left behind many inserts, is not."""
    if not cards.get(slug_of(f), {}).get("coding") or _size(f) % 3 or str(f.extract(rec.seq)[-3:]).upper() in ("TAA", "TAG", "TGA"):
        return False
    if is_piece_of_part(f, cards) and _size(f) < 150:           # a few codons that many relatives share name no protein
        return False
    if slug_of(f) == "BC2_tag" and f.location.strand == 1:
        behind = (rec.seq * 3)[f.location.end:f.location.end + 21].translate()
        if str(behind) == "QSYLDSG":    # beta-catenin itself, from which the tag was taken
            return False
    return any(o.strand == f.location.strand and lies_in(f, segments_of(o)) and str(f.extract(rec.seq).translate()) in o.protein_seq
               for o in frames)


def _read_behind(rec, f, a: int, b: int) -> tuple[int | None, str]:
    """Where a part that ends at the edge of the stretch ends, and the residues read from there to the stop codon.
    (None, "") when it ends elsewhere."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq * (2 if rec.annotations.get("topology") == "circular" else 1)
    if f.location.strand == 1:
        at = next((x for x in (e, e + n) if -3 <= a - x <= 60), None)
        dna = ring[at:at + n] if at is not None else ""
    else:
        at = next((x for x in (s - 1, s - 1 + n) if -3 <= x - b <= 60), None)
        dna = ""
        if at is not None:
            top = _on_the_ring(at, n, len(ring))
            dna = ring[max(0, top - n):top].reverse_complement()
    return at, _translate(rec, str(dna)).partition("*")[0]


def _on_the_ring(at: int, n: int, size: int) -> int:
    """A place as far along a doubled circle as it can be, so that a whole turn lies before it."""
    return at + n if at < n and size > n else at


def _spliced_before(rec, f, at: int, a: int, b: int, codons: int) -> bool:
    """The RNA is spliced, or cuts itself, before the ribosome gets to the end of a frame that goes on behind a part."""
    n = len(rec.seq)
    if f.location.strand == 1:
        reach = at, max(at + 3 * codons, b) + 60
    else:
        top = _on_the_ring(at, n, n * (2 if rec.annotations.get("topology") == "circular" else 1))
        reach = min(top - 3 * codons, a) - 60, top
    return any(g.location.strand == f.location.strand and re.search("intron|ribozyme|Twister", slug_of(g))
               and _overlap_span(g, *reach, n) >= 20 for g in top_parts(rec))
