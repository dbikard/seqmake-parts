"""Pieces of parts: what is said where only a stretch of a known part is on the plasmid."""
from __future__ import annotations

import re
from dataclasses import dataclass

from Bio.Seq import Seq
from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.qualifiers import is_minor

from exons import first_exon, split_gene
from record import (
    MIN_PIECE_BP,
    _covered,
    _covered_by,
    _frame_before,
    _join,
    _names,
    _overlap,
    _overlap_span,
    _pct,
    _runs_in,
    _size,
    _stops_after,
    _translate,
    bounds,
    coverage_mask,
    finding,
    glows,
    is_piece_of_part,
    slug_of,
    top_parts,
)

PERMUTED = ("cpEGFP", "cpsfGFP")       # parts that are circularly permuted already


def also_in(slug: str, a: int, b: int, cards: dict, seqs: dict) -> list[str]:
    """Names of the other parts that hold bases a-b (from 1) of this one: compared as
    protein when the part is kept as one, else as DNA on either strand."""
    dna, prot = seqs.get(slug, ("", ""))
    key, i = (prot[(a - 1) // 3:b // 3], 1) if prot else (dna.split("|")[0][a - 1:b], 0)
    if len(key) < 15:
        return []
    return sorted({_names(cards.get(k, {}), k) for k, v in seqs.items() if k != slug and key in v[i]})


def _changes_of_piece(f, a: int, b: int, seq: tuple | None, rec) -> str:
    """The residues in which a piece of a gene differs from the catalog's, when the two line up."""
    prot = (seq[1] or "").rstrip("*") if seq else ""
    if not prot or b > 3 * len(prot) + 3 or _size(f) != b - a + 1:
        return ""
    skip = -(a - 1) % 3
    first = (a - 1 + skip) // 3
    read = str(f.extract(rec.seq))[skip:]
    got = str(type(rec.seq)(read[:len(read) // 3 * 3]).translate())
    diff = [f"{x}{first + i + 1}{y}" for i, (x, y) in enumerate(zip(prot[first:], got)) if x != y and not (first + i == 0) and not (first + i == 1 and x + y == "VM")]      # M-S-K where the part has M-V-S-K
    # changes packed at an end: the match was carried past a gap, they are no changes of these residues
    near = lambda run: len(run) >= 4 and abs(int(run[-1][1:-1]) - int(run[0][1:-1])) <= 2 * len(run)
    last, other = first + len(got), ""
    for k in range(len(diff), 3, -1):
        if near(diff[-k:]) and last - int(diff[-1][1:-1]) <= 3:
            other = f"other residues from {diff[-k][1:-1]} on" if k >= 6 else ""
            diff = diff[:-k]
            break
        if near(diff[:k]) and int(diff[0][1:-1]) - first <= 3:
            other = f"other residues up to {diff[k - 1][1:-1]}" if k >= 6 else ""
            diff = diff[k:]
            break
    if len(diff) > max(3, len(got) // 10):
        return ""
    return _join((diff if len(diff) <= 6 else [f"{len(diff)} changed residues"]) + [other] * bool(other)) if diff or other else ""


def _one_intron(rec, f, a: int, b: int, rest: tuple) -> bool:
    """Between two stretches of a protein, in their order, stands an intron of 40 to 150 bases: a cut from GT to AG
    leaves a reading frame of the right length."""
    st, (s, e), (x, y, u, v) = f.location.strand, bounds(f, len(rec.seq)), rest
    if s > e or u > v:
        return False
    (p, q, lo, _), (p2, _, lo2, _) = sorted([(a, b, s, e), (x, y, u, v)])
    first, second = ((s, e), (u, v)) if (p, q) == (a, b) else ((u, v), (s, e))
    if st == 1 and first[1] >= second[0] or st == -1 and second[1] >= first[0] or (p - 1) % 3:
        return False
    text = rec.seq[first[0] - 1:second[1]] if st == 1 else rec.seq[second[0] - 1:first[1]].reverse_complement()
    text, want = str(text).upper(), p2 - p              # from the start of one to the start of the other, in the protein
    at = (second[0] - first[0]) if st == 1 else (first[1] - second[1])
    extra = at - want
    if not 38 <= extra <= 160 or "*" not in _translate(rec, text):
        return False
    inner = text[first[1] - first[0] - 8:at + 8]
    shift = first[1] - first[0] - 8
    for m in re.finditer("(?=GT[AG])", inner):
        for size in range(max(38, extra - 6), extra + 7):
            cut = inner[m.start():m.start() + size]
            if len(cut) == size and cut.endswith("AG") and (extra - size) % 3 == 0 \
                    and "*" not in _translate(rec, text[:shift + m.start()] + text[shift + m.start() + size:]).rstrip("*"):
                return True
    return False


def _turned_round(rec, f, a: int, b: int, rest: tuple) -> bool:
    """The end of a protein is read before its beginning, close by and in one open frame."""
    n, (s, e), st = len(rec.seq), bounds(f, len(rec.seq)), f.location.strand
    x, y, u, v = rest
    late, early = ((a, b, s, e), (x, y, u, v)) if a > x else ((x, y, u, v), (a, b, s, e))
    if late[0] <= early[1] or st not in (1, -1):
        return False
    lo, hi = (late[2], early[3]) if st == 1 else (early[2], late[3])
    size, apart = (hi - lo) % n + 1, ((early[2] - late[3]) if st == 1 else (late[2] - early[3])) % n
    if apart > 400 or size > 1200:
        return False
    read = (rec.seq + rec.seq)[lo - 1:lo - 1 + size]
    read = str(read if st == 1 else read.reverse_complement())[(1 - late[0]) % 3:]
    first = ((early[2] - late[2]) if st == 1 else (late[3] - early[3])) % n
    return (first - early[0] + late[0]) % 3 == 0 and "*" not in _translate(rec, read)


def _open_between(rec, f, a: int, rest) -> bool:
    """One open frame joins the piece and the other stretch of the protein, about as far apart as in the
    protein itself: it is not broken, but another protein that shares both."""
    x, y, u, v = rest
    st, (s, e) = f.location.strand, bounds(f, len(rec.seq))
    if s > e or u > v:
        return False
    lo, hi = min(s, u), max(e, v)
    text = rec.seq[lo - 1:hi] if st == 1 else rec.seq[lo - 1:hi].reverse_complement()
    here = (u - s) if st == 1 else (e - v)          # from the start of one to the start of the other
    first = a if here > 0 else x
    if (here - (x - a)) % 3 or abs(here - (x - a)) > 0.15 * max(abs(x - a), 300):
        return False
    return "*" not in _translate(rec, str(text)[-(first - 1) % 3:])


def _dark(f, a: int, part, rec) -> str:
    """The three residues of the chromophore, when residue 66 or 67 of GFP is one that makes none."""
    q = (part or ("", ""))[1] or ""
    m = re.search(r"(?:VTT[LF]|LS[PH].F).[YWHF]G", q)
    i = m.end() - 3 - (a - 1) // 3 if m else -1
    here = _translate(rec, str(f.extract(rec.seq))[-(a - 1) % 3:])[i:i + 3] if i >= 0 and (a - 1) % 3 == 0 else ""
    return here if len(here) == 3 and (here[1] not in "YWHF" or here[2] != "G") else ""


def _begins(f, rec) -> bool:
    """A start codon stands at the first bases of the feature or just before them, in its frame."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq + rec.seq + rec.seq
    text = str(ring[n + s - 1 - 30:n + s + 5] if f.location.strand != -1 else ring[n + e - 6:n + e + 30].reverse_complement()).upper()
    return any(text[i:i + 3] == "ATG" for i in range(0, 36, 3))


def turned_glows(rec, cards: dict, finds: list[dict]) -> None:
    """A fluorescent protein whose second half comes first, in one reading frame: a circularly permuted one, no scraps."""
    n, ring = len(rec.seq), rec.seq + rec.seq
    shining = [f for f in top_parts(rec) if glows(cards.get(slug_of(f), {})) and slug_of(f) not in PERMUTED and piece_range(str(f.qualifiers["label"][0]))]
    for f in shining:
        for g in shining:
            a, b = (piece_range(str(x.qualifiers["label"][0])) for x in (f, g))
            if f is g or slug_of(f) != slug_of(g) or f.location.strand != g.location.strand or a[0] < 380 or b[1] > 560 or b[0] > 200:
                continue
            (s, e), (x, y) = bounds(f, n), bounds(g, n)
            lo, hi = (s, y) if f.location.strand == 1 else (x, e)
            size, apart = (hi - lo) % n + 1, ((x - e) if f.location.strand == 1 else (s - y)) % n
            if apart > 360 or size % 3 or any("ermuted" in z["title"] and z["start"] <= hi and lo <= z["end"] for z in finds):
                continue                    # told already, by its name
            read = ring[lo - 1:lo - 1 + size]
            lead = (1 - a[0]) % 3
            if "*" in _translate(rec, str(read if f.location.strand == 1 else read.reverse_complement())[lead:]):
                continue
            name = _names(cards[slug_of(f)], slug_of(f))
            inner = [h for h in top_parts(rec) if h not in (f, g) and is_piece_of_part(h, cards) and cards.get(slug_of(h), {}).get("coding") and _overlap_span(h, lo, hi, n) >= 0.9 * _size(h)]
            gone = {(bounds(h, n), slug_of(h)) for h in inner}
            finds[:] = [z for z in finds if not (z["kind"] == "piece" and (z["slug"] == slug_of(f) and z["start"] in (s, x) or ((z["start"], z["end"]), z["slug"]) in gone))]
            rec.features = [h for h in rec.features if h not in inner]
            finds.append(finding("piece", slug_of(f), lo, hi, "A circularly permuted fluorescent protein",
                                 f"Its second half comes first: what matches {name} from residue {(a[0] + 2) // 3} on is at {s:,}\u2013{e:,}, "
                                 f"and what matches its first half at {x:,}\u2013{y:,}, in one reading frame. Many fluorescent sensors are built this way. "
                                 "Relatives of this protein have the same stretches, so the colour is not certain.", 64))
            return


def _with_changes(f) -> str:
    """How the copy differs, in the words of its name: ", with 38 changes"."""
    _, dna, residues = change_tokens(re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))
    told = [x for x in [*dna, *residues] if not re.fullmatch(r"\d+-\d+", x)]
    if told and told[0].endswith("%"):
        return f", {told[0]} identical"
    return f", with {_join(told)}" if told else ""


@dataclass
class Piece:
    """One part of which only stretches are here, all read on the same strand."""
    rec: object
    cards: dict
    seqs: dict
    parts: list             # every part found on the plasmid
    whole_slugs: set        # those that are here in full
    slug: str
    stretches: list         # its features, the longest first

    def __post_init__(self):
        self.card = self.cards.get(self.slug, {})
        self.name, self.bp = _names(self.card, self.slug), self.card["bp"]
        dna, protein = self.seqs.get(self.slug) or ("", "")
        self.dna, self.protein = dna.partition("|")[0].upper(), (protein or "").rstrip("*")
        self.held = self.seqs.get(self.slug)
        self.f, self.n = self.stretches[0], len(self.rec.seq)
        self.a, self.b = _at(self.f)                            # of the part, from 1
        self.start, self.end = bounds(self.f, self.n)           # on the plasmid, from 1
        self.forward = self.f.location.strand != -1
        # two copies of the same stretch count once
        self.here = len(set().union(*(range(u, v + 1) for u, v in map(_at, self.stretches))))
        self.share = min(1.0, self.here / self.bp)
        self.also_whole = self.slug in self.whole_slugs

    def told(self, title: str, text: str, score: float, **more) -> dict:
        return finding("piece", self.slug, self.start, self.end, title, text, score, **more)

    def changes(self, f=None) -> str:
        """The residues that differ in one of its stretches, the longest unless another is given."""
        f = f or self.f
        return _changes_of_piece(f, *_at(f), self.held, self.rec)

    def before(self, far: int) -> Seq:
        """The bases in front of it on a circular plasmid, in its reading direction."""
        ring, s, e, n = self.rec.seq * 3, self.start, self.end, self.n
        return ring[n + s - 1 - far:n + s - 1] if self.forward else ring[n + e:n + e + far].reverse_complement()


def _at(f) -> tuple[int, int]:
    """Which positions of its part a stretch is, from its name."""
    return piece_range(str(f.qualifiers["label"][0])) or (0, 0)


def pieces(rec, cards: dict, seqs: dict) -> list[dict]:
    """A piece of a part, where nothing whole explains the same bases."""
    n, parts = len(rec.seq), top_parts(rec)
    whole = [f for f in parts if not is_piece_of_part(f, cards)]
    whole_slugs = {slug_of(f) for f in whole if _size(f) >= 0.97 * (cards.get(slug_of(f), {}).get("bp") or 1)}
    mask = coverage_mask(whole, n)
    out = _first_exons(rec, cards, seqs, parts, whole_slugs)
    by_part: dict[tuple, list] = {}             # those read the other way are another copy
    for f in parts:
        if _stands_alone(f, parts, cards, mask, n):
            by_part.setdefault((slug_of(f), f.location.strand), []).append(f)
    for (slug, _), found in by_part.items():
        long = sorted((f for f in found if _size(f) >= MIN_PIECE_BP), key=_size, reverse=True)
        if long and cards.get(slug, {}).get("bp"):
            p = Piece(rec, cards, seqs, parts, whole_slugs, slug, long)
            out += _nearly_whole(p) if p.share >= 0.9 else _split_by_intron(p) or (_one_stretch(p) if len(long) == 1 else _several_stretches(p))
    return out


def _first_exons(rec, cards: dict, seqs: dict, parts: list, whole_slugs: set) -> list[dict]:
    """The genes whose second exon is found from the protein. Their first exon is marked as told."""
    out = []
    for f in parts:
        slug, c = slug_of(f), cards.get(slug_of(f), {})
        if c.get("feature_type") != "CDS" or not is_piece_of_part(f, cards) or f.qualifiers.get("split") or slug in whole_slugs or c.get("marker") or slug.startswith("lacZ"):
            continue
        if two := first_exon(f, (seqs.get(slug) or ("", ""))[1], rec):
            a, b, x, y, same = two
            size = len(seqs[slug][1].rstrip("*"))
            f.qualifiers["split"] = ["yes"]
            out.append(finding("piece", slug, min(a, x), max(b, y), f"{_names(c, slug)} is split by an intron",
                               f"Its first exon is at {a:,}\u2013{b:,}, its second at {x:,}\u2013{y:,}. Joined, they encode {size} residues, "
                               + ("all of them those of the catalog's part." if same == size else f"{same} of them the same as in the catalog's part."), 40, minor=True))
    return out


def _stands_alone(f, parts: list, cards: dict, mask: bytearray, n: int) -> bool:
    """A piece to be told of: not one that a whole part, a lox switch or a larger piece explains."""
    c = cards.get(slug_of(f), {})
    if not is_piece_of_part(f, cards) or c.get("mcs") or _covered(f, mask) > (0.3 if c.get("coding") else 0.6) or f.qualifiers.get("split") or slug_of(f) == "bom":
        return False
    s, e = bounds(f, n)
    # the spacer between two lox sites of a Cre switch comes from an intron
    lox = [bounds(g, n) for g in parts if re.match("(TATA)?lox", slug_of(g))]
    if _size(f) <= 60 and any((s - y) % n <= 15 for _, y in lox) and any((x - e) % n <= 15 for x, _ in lox):
        return False
    return bool(c.get("coding")) or not any(
        g is not f and is_piece_of_part(g, cards) and slug_of(g) != slug_of(f) and _size(g) > _size(f) and _overlap(f, g) >= 0.95 * _size(f)
        and g.location.strand == f.location.strand for g in parts)


def _nearly_whole(p: Piece) -> list[dict]:
    """Nine tenths of it or more: a gene that lost an end is worth a line, and so is an element in two pieces."""
    first, last = p.a - 1, p.bp - p.b
    head, tail = (first, last) if p.forward else (last, first)
    ring = str(p.rec.seq * 3).upper()
    if re.search("[^ACGT]", ring[p.n + p.start - 1 - head:p.n + p.start - 1] + ring[p.n + p.end:p.n + p.end + tail]):
        return []                       # bases the file leaves open (N, R, Y...): nothing shows that the end is missing
    if p.also_whole:
        return []
    if len(p.stretches) == 2 and not p.card.get("coding"):
        return _in_two_pieces(p)
    lost = [f"first {first:,}"] * (first >= 15) + [f"last {last:,}"] * (last >= 15)
    if len(p.stretches) > 1 or p.card.get("feature_type") != "CDS" or not p.card.get("coding") or not lost:
        return []
    told = p.told(f"{p.name} without its {_join(lost)} bases", f"Positions {p.a:,}\u2013{p.b:,} of the {p.bp:,} are here{_with_changes(p.f)}.", 66,
                  minor=max(first, last) < 30 or (p.a > 1 and p.b == p.bp and p.a <= 151 and _runs_in(p.f, p.rec)))
    if moved := _moved_end(p.rec, p.f, p.a, p.b, p.card, p.held):
        told |= {"minor": False, "title": f"{p.name} with {moved[0]}", "text": moved[1]}
    in_frame = first % 3 == 0
    # a start codon stands right where the match begins: complete, from a later start
    around = str(p.before(3)).upper() + str(p.f.extract(p.rec.seq)[:3]).upper()
    if first < 60 and in_frame and last < 3 and "ATG" in (around[:3], around[3:]):
        told |= {"minor": True, "title": f"{p.name} from a later start codon",
                 "text": f"Its reading frame starts with ATG at residue {first // 3 + (0 if around[:3] == 'ATG' else 1)} of the catalog's part; from there on it is the same."}
    if first >= 30 and in_frame and len(p.protein) >= 40:
        _find_lost_beginning(p, told)
    changed = p.changes()
    if changed:
        told["text"] += f" It carries {changed}."
    if p.slug.startswith("lacZalpha") and "interrupted" not in told["title"] and p.a > 1 and in_frame:
        _cloning_site_in_front(p, told, changed)
    return [told]


def _in_two_pieces(p: Piece) -> list[dict]:
    """All of an element is here, in two pieces."""
    one, two = sorted(p.stretches, key=_at)
    (a, b), (u, v), (x, y), (w, z) = _at(one), _at(two), bounds(one, p.n), bounds(two, p.n)
    gap = ((w - y) if p.forward else (x - z)) - 1
    gap %= p.n
    if v <= b or not 0 < gap <= 3000:          # the two may share a few bases where they were cut
        return []
    return [p.told(f"{p.name} is in two pieces, {gap:,} bp apart",
                   f"Positions {a:,}\u2013{b:,} of it are at {x:,}\u2013{y:,} and positions {u:,}\u2013{v:,} at {w:,}\u2013{z:,}.", 50)]


def _find_lost_beginning(p: Piece, told: dict) -> None:
    """The lost beginning may stand further up: something was put into the gene."""
    lost, far = p.a - 1, min(p.n - _size(p.f), 12000)
    up = str(p.before(far))
    at = max(_translate(p.rec, up[k:]).rfind(p.protein[:lost // 3]) * 3 + k for k in range(3))
    if at < 0:
        return
    x = ((p.start - 1 - far + at) if p.forward else (p.end + far - at - lost)) % p.n + 1
    # the beginning of another copy, or of a relative that is whole, is not the lost one
    if any(g is not p.f and slug_of(g) and bounds(g, p.n)[0] <= x + 3 and x + p.a - 5 <= bounds(g, p.n)[1] and _size(g) > 1.5 * lost for g in p.parts):
        return
    told |= {"title": f"{p.name} is interrupted", "minor": told["minor"] or p.slug.startswith("lacZalpha"),
             "text": f"Its first {lost} bases are at {x:,}\u2013{(x + p.a - 3) % p.n + 1:,} and the rest at {p.start:,}\u2013{p.end:,}, with {far - at - lost:,} bp in between."}


def _cloning_site_in_front(p: Piece, told: dict, changed: str) -> None:
    """A cloning site between the start codon and the rest of lacZ alpha: the gene is read all the same.
    Only behind a lac promoter: elsewhere it is a remnant, or an insert stands between it and its start."""
    if not any(g.location.strand == p.f.location.strand and re.match(r"lac_operator|lacO|PlacZ|Plac|lac_promoter|lacUV5", slug_of(g))
               and ((p.start - 1 - bounds(g, p.n)[1]) if p.forward else (bounds(g, p.n)[0] - 1 - p.end)) % p.n <= 400 for g in top_parts(p.rec)):
        return
    read = _translate(p.rec, str(p.before(min(600, p.n)))).rpartition("*")[2]
    if (m := read.find("M")) >= 0:
        told |= {"minor": True, "title": f"{p.name} with another beginning",
                 "text": f"Its reading frame is open from a start codon {3 * (len(read) - m):,} bases before the stretch that matches (positions {p.a:,}\u2013{p.b:,} of {p.bp:,})."
                         + (f" The rest carries {changed}." if changed else "")}


def _split_by_intron(p: Piece) -> list[dict]:
    if len(p.stretches) > 1 or p.slug.startswith("lacZalpha") or not (exon := split_gene(p.f, (p.held or ("", ""))[1], p.rec)):
        return []
    x, y = (p.end, exon[0]) if p.forward else (exon[1], p.start)
    y += p.n if y < x else 0
    # an intron holds no origin and no resistance gene
    if any(_overlap_span(g, x, y, p.n) >= 0.5 * _size(g) and (g.type == "rep_origin" or p.cards.get(slug_of(g), {}).get("marker") or "oriT" in slug_of(g)) for g in p.parts):
        return []
    return [p.told(f"{p.name} is split by an intron", f"This is its first exon. The rest of the protein is coded at {exon[0]:,}\u2013{exon[1]:,}.", 40, minor=True)]


def _one_stretch(p: Piece) -> list[dict]:
    """A single piece: how much of the part it is, what differs in it, what became of the rest."""
    f, c, size = p.f, p.card, _size(p.f)
    told = p.told(f"Matches part of {p.name}", f"These {size:,} bp match positions {p.a:,}\u2013{p.b:,} of {p.name}, {_pct(p.share)} of it.", 0)
    in_bases = told["text"]
    _count_changes(p, told)
    if f.qualifiers.get("recoded"):
        told["text"] = f"{size // 3} residues in a row are those of {p.name}: {(p.a + 2) // 3}\u2013{p.b // 3} of {len(p.protein)}."
    elif p.also_whole:
        told |= {"title": f"Another match to part of {p.name}",
                 "text": f"These {size:,} bp match positions {p.a:,}\u2013{p.b:,} of {p.name}. A complete copy is also on this plasmid."}
    else:
        more = beyond_piece(f, p.a, p.b, p.rec, p.held)
        rest = None if more else rest_nearby(f, p.a, p.b, p.rec, p.held, p.cards)
        if rest:
            if instead := _with_the_rest(p, rest, told):
                return [instead]
        elif c.get("feature_type") == "promoter" and p.b == p.bp and p.share >= 0.5:
            # a part may be the shortened form of an intron whose other half stands further up
            if "intron" not in p.slug or p.slug.startswith(("CAG", "PCAG")):
                told["title"] = f"{p.name} without its first {p.a - 1:,} bases"
        if not more and not rest and p.protein and p.a % 3 == 1 and size % 3 == 0 and str(f.extract(p.rec.seq).translate()).rstrip("*") == p.protein[p.a // 3:p.b // 3]:
            # a piece of a protein is told in its residues
            told["text"] = told["text"].replace(in_bases, f"These {size:,} bp encode residues {p.a // 3 + 1:,}\u2013{min(p.b // 3, len(p.protein)):,} of the {len(p.protein):,} of {p.name}.", 1)
        told["text"] += more
    if glows(c) and not _piece_that_glows(p, told):
        return []
    _around_it(p, told)
    _name_others(p, told)
    return [_weigh(p, told)]


def _count_changes(p: Piece, told: dict) -> None:
    """How the piece differs from the same stretch of the part: in residues, or in bases from its name."""
    if changed := p.changes():
        told["text"] += f" It is not the same all along: it carries {changed}."
        forms = p.card.get("forms") or {}
        told["text"] += "".join(f" {forms[t]['text']}" for t in re.findall(r"[A-Z]\d+[A-Z*]", changed) if t in forms)
        m = re.match(r"(\d+) ", changed)
        k = int(m[1]) if m else len(re.findall(r"\b[A-Z]\d+[A-Z*]\b", changed))
        if k >= 4 and k > 0.04 * _size(p.f) / 3:
            told["title"] += ", or of a relative"
    elif m := re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", re.sub(r"_\d+$", "", str(p.f.qualifiers["label"][0]))):
        gone = re.findall(r"Δ(\d+)(?:-(\d+))?", m[2] or "")
        k = int(m[1]) if m[1] else m[2].count(",") + 1 - len(gone)
        told["text"] += _differs_in(k) + "".join(f" Bases {x}\u2013{y} of the part are missing inside." if y else f" Base {x} of the part is missing inside." for x, y in gone[:3])


def _differs_in(k: int) -> str:
    return "" if not k else " One base differs." if k == 1 else f" It differs in {k} places."


def _with_the_rest(p: Piece, rest: tuple, told: dict) -> dict | None:
    """Another stretch of the same part stands near by. Gives the finding that replaces this one, if one does."""
    (x, y, u, v), (a, b, s, e), c = rest, (p.a, p.b, p.start, p.end), p.card
    if c.get("coding") and _one_intron(p.rec, p.f, a, b, rest):
        return finding("spliced", p.slug, min(s, u), max(e, v), f"Matches {p.name} in two stretches",
                       f"Positions {min(a, x):,}\u2013{min(b, y):,} and {max(a, x):,}\u2013{max(b, y):,} of it are here in one gene.", 50, minor=True)
    text = told["text"].replace(f", {_pct(p.share)} of it.", ".", 1)
    if p.slug.startswith("GCaMP") and a > 850 and not any(glows(p.cards.get(slug_of(g), {})) and _overlap_span(g, max(0, s - 1500), e + 1500, p.n) for g in p.parts):
        return p.told(f"The calmodulin of {p.name}", text, 40, minor=True)
    told |= {"title": f"Matches {p.name} in two stretches", "text": text + f" Positions {x:,}\u2013{y:,} of it are at {u:,}\u2013{v:,}, on the same strand."}
    if glows(c) and p.slug not in PERMUTED and _turned_round(p.rec, p.f, a, b, rest):
        (x, y), (a, b) = sorted([(a, b), (x, y)])
        told |= {"title": f"A circularly permuted relative of {p.name}",
                 "text": f"Its second part comes first: positions {a:,}\u2013{b:,} of {p.name} are read before positions {x:,}\u2013{y:,}, "
                         "in one reading frame. Many fluorescent sensors are built this way."}
    elif c.get("coding") and _open_between(p.rec, p.f, a, rest):
        told |= {"title": f"Like {p.name}, with a stretch that differs",
                 "text": f"One reading frame runs through both stretches that match {p.name}: positions {a:,}\u2013{b:,} of it are at {s:,}\u2013{e:,}, and {x:,}\u2013{y:,} at {u:,}\u2013{v:,}. "
                         "Nothing interrupts it, but what stands between them is not the same as in the catalog's part."}
        _mark_as_relative(p)
    return None


def _mark_as_relative(p: Piece) -> None:
    for g in p.stretches:
        g.qualifiers["like"] = ["yes"]


def _piece_that_glows(p: Piece, told: dict) -> bool:
    """A fluorescent protein without its chromophore, or cut in two at one of its loops, which is made so (BiFC): the halves
    end or start at residue 155 to 173, and the match may run a few residues into a linker. False when it is told with its other half."""
    a, b, first, same = p.a, p.b, p.a <= 9, f"These {_size(p.f):,} bp match positions {p.a:,}\u2013{p.b:,} of "
    if dark := _dark(p.f, a, p.held, p.rec):
        told |= {"title": f"Matches part of {p.name}, with another chromophore",
                 "text": f"{same}{p.name}. The chromophore is made of residues 65 to 67, which are {dark} here."}
        return True
    # the barrel of GFP and its like, not the infrared ones made from phytochromes
    if p.slug in PERMUTED or not 650 <= p.bp <= 760 or not (first and 450 <= b <= 525 or b >= p.bp - 12 and 460 <= a <= 525):
        return True
    mate = _other_half(p.f, first, p.parts, p.cards, p.rec)
    if not mate and _rest_beside(p.f, a, b, p.rec, p.held):
        return True
    if mate and not first:
        return False
    changed = p.changes()
    if mate:
        x, y = bounds(mate, p.n)
        told |= {"title": "A fluorescent protein with an insert" + (f": {p.name}" if slug_of(mate) == p.slug and not changed and not p.changes(mate) else ""),
                 "text": f"Its last part is at {x:,}\u2013{y:,}, in the same reading frame: one protein, with other residues put into it."}
    else:
        told |= {"title": f"The first part of {p.name}, about two thirds" if first else f"The last part of {p.name}, about one third",
                 "text": f"{same}it. Fluorescent proteins are often split near here for complementation assays (BiFC).",
                 "source": "PMID 11983170", "url": "https://pubmed.ncbi.nlm.nih.gov/11983170/"}
    if changed:
        told["text"] += f" This part carries {changed}."
    return True


def _around_it(p: Piece, told: dict) -> None:
    """What the reading frame does in front of a piece of a gene and behind it."""
    f, c, rec = p.f, p.card, p.rec
    if not c.get("coding"):
        return
    ring, s, e, n = rec.seq + rec.seq, p.start, p.end, p.n
    behind = ring[e - 6:e + 40] if p.forward else ring[(s - 41) % n:(s - 41) % n + 46].reverse_complement()
    if p.b < p.bp - 30 and re.search("GTAAGTTTAAA|GTAAGTTTGAT", str(behind)):       # the synthetic introns of worm vectors
        told |= {"title": f"An exon of {p.name}", "text": f"These {_size(f):,} bp are positions {p.a:,}\u2013{p.b:,} of {p.name}. "
                 "A synthetic intron of the kind used in worm vectors follows, so the gene goes on behind it."}
    if c.get("feature_type") == "CDS" and p.a <= 3 and p.b < p.bp - 30 and "source" not in told and _stops_after(f, rec) and not _runs_in(f, rec):
        told["text"] += " It starts at the start codon and a stop codon follows."
    if p.a > 60 and p.b >= p.bp - 3 and _stops_after(f, rec) and (ahead := _frame_before(f, rec)) >= 60:
        read = _translate(rec, str(p.before(3 * ahead))) if 3 * ahead < n else ""
        if read and len(_covered_by(read, p.protein, 6)) >= 0.7 * len(read):      # the same protein, with parts of it left out
            told["text"] += f" What is read before it, {ahead:,} residues, is {p.name} too, with stretches of the protein left out."
        else:
            told["text"] += f" It is the end of a reading frame of {ahead + _size(f) // 3:,} residues."


def _name_others(p: Piece, told: dict) -> None:
    """The other parts that have the same stretch. Of a short piece of a fluorescent protein, the colour cannot be told."""
    others = also_in(p.slug, p.a, p.b, p.cards, p.seqs)
    if 0 < len(others) <= 3:
        told["text"] += f" {_join(others)} {'has' if len(others) == 1 else 'have'} the same stretch."
    elif others and glows(p.card):
        told["text"] += f" {len(others)} other parts have the same stretch."
        if _size(p.f) < 0.5 * p.bp:
            told |= {"title": f"Matches part of {p.name} and of others", "minor": True}
            _mark_as_relative(p)


def _several_stretches(p: Piece) -> list[dict]:
    """Two or more pieces of one part."""
    k, spots = len(p.stretches), [bounds(g, p.n) for g in p.stretches]
    where = _join([f"{x:,}\u2013{y:,}" for x, y in spots[:6]] + [f"{k - 6} more places"] * (k > 6))
    twice = p.here < 0.75 * sum(map(_size, p.stretches))         # mostly the same stretch each time
    told = p.told(f"{k} stretches match {'the same part' if twice else 'parts'} of {p.name}",
                  f"They sit at {where} and " + (f"match much the same stretch of the part, {_pct(p.share)} of it." if twice else f"together make up {_pct(p.share)} of the part.")
                  + " A complete copy is also on this plasmid." * p.also_whole, 0)
    spots.sort()
    if k == 2 and not twice:
        (_, b), (u, _) = sorted(map(_at, p.stretches))
        if b and u - b > 20 and spots[1][0] - spots[0][1] <= 10:        # side by side here, apart in the part
            told["text"] += f" In the part they are apart: the {u - b - 1:,} bp between them are missing here."
    lo, hi = spots[0][0], spots[-1][1]
    if p.card.get("coding") and not twice and all(u <= v for u, v in spots) and hi - lo < 1.3 * p.bp:
        read_first = min(p.stretches, key=lambda g: bounds(g, p.n)[0] if p.forward else -bounds(g, p.n)[1])
        read = p.rec.seq[lo - 1:hi] if p.forward else p.rec.seq[lo - 1:hi].reverse_complement()
        if "*" not in _translate(p.rec, str(read)[(1 - (piece_range(str(read_first.qualifiers["label"][0])) or (1, 0))[0]) % 3:]):
            told |= {"title": f"Like {p.name}, with stretches that differ",
                     "text": f"One reading frame runs through all {k} stretches that match it, at {where}. What stands between them is not the same as in the catalog's part."}
    return [_weigh(p, told)]


def _weigh(p: Piece, told: dict) -> dict:
    """The last words on a piece, and how much it matters beside the other findings."""
    f, c, size, alone = p.f, p.card, _size(p.f), len(p.stretches) == 1
    if p.also_whole and "LTR" in p.slug and alone:
        told |= {"title": f"A shorter copy of the {p.name}", "text": f"These {size:,} bp match positions {p.a:,}\u2013{p.b:,} of it. The whole one is also on this plasmid."}
    if alone and not f.qualifiers.get("recoded") and not re.search("differ|It is not the same|carries", told["text"]) and len(p.dna) == p.bp and size == p.b - p.a + 1:
        told["text"] += _differs_in(sum(x != y for x, y in zip(str(f.extract(p.rec.seq)).upper(), p.dna[p.a - 1:p.b])))
    if not c.get("coding") and told["title"] == f"Matches part of {p.name}" and (m := re.search(r"It differs in (\d+) places", told["text"])) and int(m[1]) >= 4 and int(m[1]) > 0.03 * size:
        told["title"] += ", or of a relative"
    told["score"] = 40 + min(30, size / 20) + 12 * bool(c.get("coding")) - 15 * p.also_whole - 14 * bool(is_minor(f))
    told["minor"] = bool(
        told["minor"] or "without its first" in told["title"] or all(map(is_minor, p.stretches))
        or p.also_whole and "LTR" in p.slug                  # a second LTR cut short is how many retroviral vectors are built, no leftover
        or not c.get("coding") and size < 150
        or p.slug.startswith("lacZalpha")                    # left over beside the cloning site of many vectors
        # of a protein that does not start here, a remnant is mostly what an earlier plasmid left behind
        or any(g.qualifiers.get("recoded") for g in p.stretches) and not (p.a <= 7 and _begins(f, p.rec)))
    return told


def _moved_end(rec, f, a: int, b: int, c: dict, held) -> tuple[str, str] | None:
    """The end of a gene that a piece lacks stands right beside it, a few bases nearer or further than it should:
    the gene is all there but for the bases lost or put in where the piece begins. (what to call it, what to say)"""
    prot, n = ((held or ("", ""))[1] or "").rstrip("*"), len(rec.seq)
    if not c.get("coding") or len(prot) < 30 or f.location.strand not in (1, -1) or a == 1 and c["bp"] - b < 24:
        return None
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq + rec.seq
    g0, g1 = (n + s - 1, n + e + (n if e < s else 0))
    if f.location.strand == -1:
        ring, g0, g1 = ring.reverse_complement(), 3 * n - g1, 3 * n - g0
    for at, lo, look, off in ((a, g0 - a - 11, prot[1:(a - 1) // 3 - 1], 3), (b, g1 - 12, prot[b // 3 + 2:], 3 * (b // 3 + 2) - b)):
        if len(look) < 8 or lo < 0:
            continue
        window = ring[lo:lo + (g0 - lo if at == a else 3 * len(look) + 40)]
        for k in range(3):
            i = str(window[k:len(window) - (len(window) - k) % 3].translate()).find(look)
            if i < 0:
                continue
            start = lo + k + 3 * i
            more = (g0 - start) - (a - 1 - off) if at == a else (start - g1) - off
            if not more or abs(more) > 12:
                continue
            much = f"{abs(more)} {'base' if abs(more) == 1 else 'bases'}"
            return (f"{much} {'too many' if more > 0 else 'missing'}",
                    f"All of the gene is here, but {much} {'is' if abs(more) == 1 else 'are'} {'put in' if more > 0 else 'missing'} near position {at:,}"
                    + (", which breaks its reading frame." if more % 3 else "."))
    return None


def _rest_beside(f, a: int, b: int, rec, part) -> bool:
    """Whether residues of the missing part of a protein stand within 1.5 kb on the same strand, whatever their codons:
    then it is no half of a split protein (a sensor holds the two parts in the other order)."""
    q, n, st = ((part or ("", ""))[1] or "").rstrip("*"), len(rec.seq), f.location.strand
    gone = q[b // 3:] if a <= 9 else q[:a // 3]
    if st not in (1, -1) or len(gone) < 30:
        return False
    (s, _), size = bounds(f, n), _size(f)
    far = min(1500, (n - size) // 2)
    ring = rec.seq.upper() * 3 if rec.annotations.get("topology") == "circular" else "N" * n + rec.seq.upper() + "N" * n
    for side in (ring[n + s - 1 - far:n + s - 1], ring[n + s - 1 + size:n + s - 1 + size + far]):
        text = str(side if st == 1 else side.reverse_complement())
        if any(len(_covered_by(gone, _translate(rec, text[k:]), 6)) >= 0.4 * len(gone) for k in range(3)):
            return True
    return False


def rest_nearby(f, a: int, b: int, rec, part, cards: dict):
    """Another stretch of the same part within 4 kb on the same strand: (its positions in the part, its place here).
    A gene with something put into it, or without its middle, is no lone piece."""
    n, st, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    dna, q = (part or ("", ""))[0].partition("|")[0].upper(), ((part or ("", ""))[1] or "").rstrip("*")
    if st not in (1, -1) or s > e or n < 2 * _size(f):
        return None
    ring = rec.seq.upper() * 3 if rec.annotations.get("topology") == "circular" else None
    far = min(4000, (n - _size(f)) // 2)
    sides = [(n + s - 1 - far, n + s - 1), (n + e, n + e + far)] if ring is not None else [(max(0, s - 1 - far), s - 1), (e, min(n, e + far))]
    best, src = None, ring if ring is not None else rec.seq.upper()
    for lo, hi in sides:
        text = str(src[lo:hi] if st == 1 else src[lo:hi].reverse_complement())
        views = [(text, 1, 0)] if dna else [(_translate(rec, text[k:]), 3, k) for k in range(3)] if q else []
        want, k, unit = (dna, 25, 1) if dna else (q, 15, 3)
        first, last = (a - 1) // unit, -(-b // unit)         # what the piece holds already
        for view, step, shift in views:
            words = {want[i:i + k]: i for i in [*range(0, first - k + 1), *range(last, len(want) - k + 1)]}
            i = 0
            while i <= len(view) - k:
                j = words.get(view[i:i + k])
                if j is None:
                    i += 1
                    continue
                run = k
                while i + run < len(view) and j + run < len(want) and view[i + run] == want[j + run]:
                    run += 1
                if best is None or run * step > best[4]:
                    u, v = i * step + shift, (i + run) * step + shift
                    x, y = (lo + u, lo + v) if st == 1 else (hi - v, hi - u)
                    best = (j * step + 1, (j + run) * step, x % n + 1, (y - 1) % n + 1, run * step)
                i += run
    if not best:
        return None
    x, y = best[2], best[3]
    # not where it belongs to another part that is here whole
    if any(g is not f and not is_piece_of_part(g, cards) and _size(g) + 3 >= best[4] and _overlap_span(g, x - 1, x - 1 + best[4], n) >= best[4] - 6 for g in top_parts(rec)):
        return None
    return best[:4]


def beyond_piece(f, a: int, b: int, rec, part) -> str:
    """What the match of a piece leaves out: the same protein written with other codons, the rest of the
    protein read in the other order, or the same bases behind a small insertion."""
    n, st, size = len(rec.seq), f.location.strand, _size(f)
    dna, q = (part or ("", ""))[0].partition("|")[0].upper(), ((part or ("", ""))[1] or "").rstrip("*")
    if st not in (1, -1) or size >= n or not (dna or q):
        return ""
    s, e = bounds(f, n)
    ring = rec.seq.upper() + rec.seq.upper() + rec.seq.upper()
    far = min(2400, n - size)
    left, right = ring[n + s - 1 - far:n + s - 1], ring[n + s - 1 + size:n + s - 1 + size + far]
    if st == -1:
        left, right = right.reverse_complement(), left.reverse_complement()
    left, right = str(left), str(right)
    if len(q) >= 40:
        k = (3 - (a - 1) % 3) % 3
        here = str(f.extract(rec.seq)).upper()
        p, r = (a - 1 + k) // 3, (a - 1 + k) // 3 + (size - k) // 3       # whole residues in the piece
        up = _translate(rec, (left + here[:k])[(len(left) + k) % 3:]).rpartition("*")[2]
        cut = (size - k) % 3
        down = _translate(rec, (here[size - cut:] if cut else "") + right).partition("*")[0]
        if "*" in _translate(rec, here[k:]).rstrip("*"):
            return ""
        x = next((i for i in range(min(p, len(up))) if up[-1 - i] != q[p - 1 - i]), min(p, len(up)))
        y = next((i for i in range(min(len(q) - r, len(down))) if down[i] != q[r + i]), min(len(q) - r, len(down)))
        for rest, side, first in ((q[:p], down, True), (q[r:], up, False)):
            if len(rest) >= 25 and len(_covered_by(rest, side)) >= 0.9 * len(rest):
                return (f" The rest of the protein, residues {1 if first else r + 1:,}\u2013{p if first else len(q):,}, is read in the same frame {'behind' if first else 'before'} it: "
                        "all of the protein is here, with its two parts in the other order (circularly permuted).")
        # behind a few residues more, the rest of it in the same frame
        for i in range(1, 13):
            run = 0
            while r + run < len(q) and i + run < len(down) and q[r + run] == down[i + run]:
                run += 1
            if run >= 12:
                return f" Behind {i} residue{'s' * (i > 1)} that the part does not have, it goes on to residue {r + run:,} of {len(q):,}."
        # behind a base lost or added the gene goes on in another frame
        same = (3 - cut) % 3
        for shift in (same, (same + 1) % 3, (same + 2) % 3):
            ahead = _covered_by(q[r:], _translate(rec, right[shift:shift + 3 * (len(q) - r) + 12]), 12)
            if not ahead or min(ahead) > 6:
                continue
            last = min(ahead)
            while last + 1 in ahead:
                last += 1
            to = f"to residue {r + last + 1:,} of {len(q):,}"
            if shift != same:
                return f" Behind a few bases more or less than in the part, the gene goes on in another frame, {to}."
            if down == "":                      # read in the part's own frame, the next codon is a stop
                return f" A stop codon stands where the part has {q[r]}{r + 1}. The residues behind it are the part's again, {to}."
            return ""
        return ""
    for side, want, back in ((right, dna[b:], False), (left[::-1], dna[:a - 1][::-1], True)):
        for i, j in ((1, 0), (0, 1), (2, 0), (0, 2), (3, 0), (0, 3), (1, 1)):
            run = 0
            while i + run < len(side) and j + run < len(want) and side[i + run] == want[j + run]:
                run += 1
            if run >= 40:
                to = a - 1 - j - run + 1 if back else b + j + run
                return f" Beyond a small change the match goes on, to position {to:,}."
    # the other end of the part follows, without the stretch in between
    for side, want, back in ((right, dna[b:], False), (left[::-1], dna[:a - 1][::-1], True)):
        if len(want) >= 120 and (i := side[:1500].find(want[-60:])) >= 0:
            run = 60
            while run < len(want) and i + 59 - run >= 0 and side[i + 59 - run] == want[-run - 1]:
                run += 1
            # not where it belongs to another whole part (the beginning of CAG in a CMV promoter)
            spot = (i + 60 - run, i + 60)
            if back:
                lo, hi = (s - 1 - spot[1], s - 1 - spot[0]) if st == 1 else (e + spot[0], e + spot[1])
            else:
                lo, hi = (e + spot[0], e + spot[1]) if st == 1 else (s - 1 - spot[1], s - 1 - spot[0])
            if any(g is not f and _size(g) > run and _overlap_span(g, lo % n + 1, lo % n + run, n) >= run - 6 for g in top_parts(rec)):
                continue
            if run < len(want) - 20:
                x, y = (1, run) if back else (len(dna) - run + 1, len(dna))
                return f" The {'beginning' if back else 'end'} of the part, positions {x:,}\u2013{y:,}, is here too: a stretch between them is missing."
    return ""


def _other_half(f, first: bool, parts: list, cards: dict, rec):
    """The other end of a fluorescent protein, further on in the same open frame."""
    n, st = len(rec.seq), f.location.strand
    s, e = bounds(f, n)
    for g in parts:
        c, span = cards.get(slug_of(g), {}), piece_range(str(g.qualifiers["label"][0]))
        if g is f or not span or g.location.strand != st or not glows(c):
            continue
        if not (span[1] >= c["bp"] - 12 and span[0] >= 380 if first else span[0] <= 9 and span[1] <= 560):
            continue
        x, y = bounds(g, n)
        lo, hi = (e, x - 1) if first == (st == 1) else (y, s - 1)       # what lies between, 0-based
        gap = (hi - lo) % n
        if gap > 900:
            continue
        mid = (rec.seq + rec.seq)[lo % n:lo % n + gap]
        mid = mid if st == 1 else mid.reverse_complement()
        lead = (-(piece_range(str((f if first else g).qualifiers["label"][0]))[1])) % 3      # bases that finish the last codon
        if (gap - lead) % 3 == (1 - (span[0] if first else piece_range(str(f.qualifiers["label"][0]))[0])) % 3 \
                and "*" not in str(mid[lead:lead + (gap - lead) // 3 * 3].translate()):
            return g
    return None
