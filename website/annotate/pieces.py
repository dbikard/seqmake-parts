"""Pieces of parts: what is said where only a stretch of a known part is on the plasmid."""
from __future__ import annotations

import re
from dataclasses import dataclass

from Bio.Seq import Seq
from seqmake.annotate.label_format import change_tokens
from seqmake.annotate.qualifiers import is_minor

from exons import first_exon, split_gene
from fluorescent import PERMUTED, dark_chromophore, other_half, turned_round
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
    _run,
    _runs_in,
    _size,
    _stops_after,
    _translate,
    as_read,
    bounds,
    coverage_mask,
    finding,
    glows,
    is_piece_of_part,
    place_in_part,
    sequences_of,
    slug_of,
    top_parts,
)
from rest_of_piece import beyond_piece, moved_end, one_intron, open_between, rest_beside, rest_nearby


def also_in(slug: str, a: int, b: int, cards: dict, seqs: dict) -> list[str]:
    """Names of the other parts that hold bases a-b (from 1) of this one: compared as
    protein when the part is kept as one, else as DNA on either strand."""
    dna, prot = seqs.get(slug, ("", ""))
    key, i = (prot[(a - 1) // 3:b // 3], 1) if prot else (dna.split("|")[0][a - 1:b], 0)
    if len(key) < 15:
        return []
    return sorted({_names(cards.get(k, {}), k) for k, v in seqs.items() if k != slug and key in v[i]})


def _changes_of_piece(f, a: int, b: int, part: tuple | None, rec) -> str:
    """The residues in which a piece of a gene differs from the catalog's, when the two line up."""
    _, protein = sequences_of(part)
    if not protein or b > 3 * len(protein) + 3 or _size(f) != b - a + 1:
        return ""
    skip = -(a - 1) % 3                     # bases that finish a codon begun before the piece
    first = (a - 1 + skip) // 3
    read = _translate(rec, str(f.extract(rec.seq))[skip:])
    changed = [(first + i + 1, x, y) for i, (x, y) in enumerate(zip(protein[first:], read)) if x != y]
    # the first residue is that of the start codon; M-S-K where the part has M-V-S-K
    changed = [(at, x, y) for at, x, y in changed if at > 1 and not (at == 2 and x + y == "VM")]
    changed, other = _without_run_at_an_end(changed, first, first + len(read))
    if len(changed) > max(3, len(read) // 10):
        return ""
    told = [f"{x}{at}{y}" for at, x, y in changed] if len(changed) <= 6 else [f"{len(changed)} changed residues"]
    told += [other] * bool(other)
    return _join(told) if told else ""


def _without_run_at_an_end(changed: list[tuple], first: int, last: int) -> tuple[list[tuple], str]:
    """Changes packed at an end of a piece: the match was carried past a gap, they are no changes of these residues.
    Gives the other changes, and what to say of those at the end."""
    def packed(run: list[tuple]) -> bool:
        return run[-1][0] - run[0][0] <= 2 * len(run)
    for k in range(len(changed), 3, -1):
        if packed(changed[-k:]) and last - changed[-1][0] <= 3:
            return changed[:-k], f"other residues from {changed[-k][0]} on" if k >= 6 else ""
        if packed(changed[:k]) and changed[0][0] - first <= 3:
            return changed[k:], f"other residues up to {changed[k - 1][0]}" if k >= 6 else ""
    return changed, ""


def _begins(f, rec) -> bool:
    """A start codon stands at the first bases of the feature or just before them, in its frame."""
    n, strand, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    ring = rec.seq * 3
    text = str(as_read(ring[n + s - 31:n + s + 5] if strand != -1 else ring[n + e - 6:n + e + 30], strand)).upper()
    return any(text[i:i + 3] == "ATG" for i in range(0, 36, 3))


def _with_changes(f) -> str:
    """How the copy differs, in the words of its name: ", with 38 changes"."""
    _, dna, residues = change_tokens(_own_name(f))
    told = [x for x in [*dna, *residues] if not re.fullmatch(r"\d+-\d+", x)]
    if told and told[0].endswith("%"):
        return f", {told[0]} identical"
    return f", with {_join(told)}" if told else ""


def _own_name(f) -> str:
    """The label of a feature without the number that tells two of one name apart."""
    return re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]))


def _at(f) -> tuple[int, int]:
    """Which positions of its part a stretch is, from its name."""
    return place_in_part(f) or (0, 0)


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
        self.held = self.seqs.get(self.slug)                    # (bases, protein), as the catalog keeps them
        self.dna, self.protein = sequences_of(self.held)
        self.f, self.n = self.stretches[0], len(self.rec.seq)
        self.strand = self.f.location.strand
        self.forward = self.strand != -1
        self.a, self.b = _at(self.f)                            # of the part, from 1
        self.start, self.end = bounds(self.f, self.n)           # on the plasmid, from 1
        # two copies of the same stretch count once
        self.here = len(set().union(*(range(u, v + 1) for u, v in map(_at, self.stretches))))
        self.share = min(1.0, self.here / self.bp)
        self.also_whole = self.slug in self.whole_slugs

    def told(self, title: str, text: str, score: float, **more) -> dict:
        return finding("piece", self.slug, self.start, self.end, title, text, score, **more)

    def match(self, whose: str = "") -> str:
        """How a text on it opens: "These 412 bp match positions 1–412 of EGFP"."""
        return f"These {_size(self.f):,} bp match positions {_run(self.a, self.b)} of {whose or self.name}"

    def changes(self, f=None) -> str:
        """The residues that differ in one of its stretches, the longest unless another is given."""
        f = f or self.f
        return _changes_of_piece(f, *_at(f), self.held, self.rec)

    def before(self, far: int) -> Seq:
        """The bases in front of it on a circular plasmid, in its reading direction."""
        ring, s, e, n = self.rec.seq * 3, self.start, self.end, self.n
        return as_read(ring[n + s - 1 - far:n + s - 1] if self.forward else ring[n + e:n + e + far], self.strand)


# ---------------------------------------------------------------- which pieces are told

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
            out += _tell(Piece(rec, cards, seqs, parts, whole_slugs, slug, long))
    return out


def _tell(p: Piece) -> list[dict]:
    if p.share >= 0.9:
        return _nearly_whole(p)
    if len(p.stretches) > 1:
        return _several_stretches(p)
    return _split_by_intron(p) or _one_stretch(p)


def _first_exons(rec, cards: dict, seqs: dict, parts: list, whole_slugs: set) -> list[dict]:
    """The genes whose second exon is found from the protein. Their first exon is marked as told."""
    out = []
    for f in parts:
        slug, c = slug_of(f), cards.get(slug_of(f), {})
        if c.get("genbank_type") != "CDS" or c.get("marker") or slug in whole_slugs or slug.startswith("lacZ"):
            continue
        if f.qualifiers.get("split") or not is_piece_of_part(f, cards):
            continue
        protein = sequences_of(seqs.get(slug))[1]
        if two := first_exon(f, protein, rec):
            a, b, x, y, same = two
            size = len(protein)
            those = "all of them those of the catalog's part." if same == size else f"{same} of them the same as in the catalog's part."
            f.qualifiers["split"] = ["yes"]
            out.append(finding("piece", slug, min(a, x), max(b, y), f"{_names(c, slug)} is split by an intron",
                               f"Its first exon is at {_run(a, b)}, its second at {_run(x, y)}. "
                               f"Joined, they encode {size} residues, {those}", 40, minor=True))
    return out


def _stands_alone(f, parts: list, cards: dict, mask: bytearray, n: int) -> bool:
    """A piece to be told of: not one that a whole part, a lox switch or a larger piece explains."""
    slug, c, size = slug_of(f), cards.get(slug_of(f), {}), _size(f)
    if slug == "bom" or c.get("mcs") or f.qualifiers.get("split") or not is_piece_of_part(f, cards):
        return False
    if _covered(f, mask) > (0.3 if c.get("coding") else 0.6):
        return False
    s, e = bounds(f, n)
    # the spacer between two lox sites of a Cre switch comes from an intron
    lox = [bounds(g, n) for g in parts if re.match("(TATA)?lox", slug_of(g))]
    if size <= 60 and any((s - y) % n <= 15 for _, y in lox) and any((x - e) % n <= 15 for x, _ in lox):
        return False

    def explains(g) -> bool:
        return (g is not f and is_piece_of_part(g, cards) and slug_of(g) != slug and _size(g) > size
                and _overlap(f, g) >= 0.95 * size and g.location.strand == f.location.strand)
    return bool(c.get("coding")) or not any(map(explains, parts))


# ---------------------------------------------------------------- nearly all of a part

def _nearly_whole(p: Piece) -> list[dict]:
    """Nine tenths of it or more: a gene that lost an end is worth a line, and so is an element in two pieces."""
    first, last = p.a - 1, p.bp - p.b                   # bases of the part that are not here
    head, tail = (first, last) if p.forward else (last, first)
    ring = str(p.rec.seq * 3).upper()
    if re.search("[^ACGT]", ring[p.n + p.start - 1 - head:p.n + p.start - 1] + ring[p.n + p.end:p.n + p.end + tail]):
        return []                       # bases the file leaves open (N, R, Y...): nothing shows that the end is missing
    if p.also_whole:
        return []
    if len(p.stretches) == 2 and not p.card.get("coding"):
        return _in_two_pieces(p)
    lost = [f"first {first:,}"] * (first >= 15) + [f"last {last:,}"] * (last >= 15)
    if len(p.stretches) > 1 or p.card.get("genbank_type") != "CDS" or not p.card.get("coding") or not lost:
        return []
    fused_behind_another = 1 < p.a <= 151 and p.b == p.bp and _runs_in(p.f, p.rec)
    told = p.told(f"{p.name} without its {_join(lost)} bases",
                  f"Positions {_run(p.a, p.b)} of the {p.bp:,} are here{_with_changes(p.f)}.", 66,
                  minor=max(first, last) < 30 or fused_behind_another)
    if moved := moved_end(p.rec, p.f, p.a, p.b, p.card, p.held):
        told |= {"minor": False, "title": f"{p.name} with {moved[0]}", "text": moved[1]}
    in_frame = first % 3 == 0
    # a start codon stands right where the match begins: complete, from a later start
    around = str(p.before(3)).upper() + str(p.f.extract(p.rec.seq)[:3]).upper()
    if first < 60 and in_frame and last < 3 and "ATG" in (around[:3], around[3:]):
        residue = first // 3 + (0 if around[:3] == "ATG" else 1)
        told |= {"minor": True, "title": f"{p.name} from a later start codon",
                 "text": f"Its reading frame starts with ATG at residue {residue} of the catalog's part; from there on it is the same."}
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
    gap = (((w - y) if p.forward else (x - z)) - 1) % p.n
    if v <= b or not 0 < gap <= 3000:          # the two may share a few bases where they were cut
        return []
    return [p.told(f"{p.name} is in two pieces, {gap:,} bp apart",
                   f"Positions {_run(a, b)} of it are at {_run(x, y)} and positions {_run(u, v)} at {_run(w, z)}.", 50)]


def _find_lost_beginning(p: Piece, told: dict) -> None:
    """The lost beginning may stand further up: something was put into the gene."""
    lost, far = p.a - 1, min(p.n - _size(p.f), 12000)
    up = str(p.before(far))
    at = max(_translate(p.rec, up[k:]).rfind(p.protein[:lost // 3]) * 3 + k for k in range(3))
    if at < 0:
        return
    between = far - at - lost
    x = ((p.start - 1 - far + at) if p.forward else (p.end + between)) % p.n + 1

    def holds_it(g) -> bool:
        """It is the beginning of another copy, or of a relative that is whole."""
        s, e = bounds(g, p.n)
        return g is not p.f and s <= x + 3 and x + p.a - 5 <= e and _size(g) > 1.5 * lost
    if any(map(holds_it, p.parts)):
        return
    told |= {"title": f"{p.name} is interrupted", "minor": told["minor"] or p.slug.startswith("lacZalpha"),
             "text": f"Its first {lost} bases are at {_run(x, (x + p.a - 3) % p.n + 1)} and the rest at {_run(p.start, p.end)}, "
                     f"with {between:,} bp in between."}


def _cloning_site_in_front(p: Piece, told: dict, changed: str) -> None:
    """A cloning site between the start codon and the rest of lacZ alpha: the gene is read all the same.
    Only behind a lac promoter: elsewhere it is a remnant, or an insert stands between it and its start."""
    def reads_into_it(g) -> bool:
        s, e = bounds(g, p.n)
        between = (p.start - 1 - e) if p.forward else (s - 1 - p.end)
        return (g.location.strand == p.strand and between % p.n <= 400
                and re.match(r"lac_operator|lacO|PlacZ|Plac|lac_promoter|lacUV5", slug_of(g)) is not None)
    if not any(map(reads_into_it, p.parts)):
        return
    read = _translate(p.rec, str(p.before(min(600, p.n)))).rpartition("*")[2]
    if (m := read.find("M")) >= 0:
        told |= {"minor": True, "title": f"{p.name} with another beginning",
                 "text": f"Its reading frame is open from a start codon {3 * (len(read) - m):,} bases before the stretch that matches "
                         f"(positions {_run(p.a, p.b)} of {p.bp:,})." + (f" The rest carries {changed}." if changed else "")}


def _split_by_intron(p: Piece) -> list[dict]:
    """The first exon of a gene whose other exon follows."""
    if p.slug.startswith("lacZalpha") or not (exon := split_gene(p.f, p.protein, p.rec)):
        return []
    x, y = (p.end, exon[0]) if p.forward else (exon[1], p.start)
    y += p.n if y < x else 0

    def no_intron_holds(g) -> bool:
        return g.type == "rep_origin" or p.cards.get(slug_of(g), {}).get("marker") or "oriT" in slug_of(g)
    if any(no_intron_holds(g) and _overlap_span(g, x, y, p.n) >= 0.5 * _size(g) for g in p.parts):
        return []
    return [p.told(f"{p.name} is split by an intron",
                   f"This is its first exon. The rest of the protein is coded at {_run(*exon)}.", 40, minor=True)]


# ---------------------------------------------------------------- a single stretch of a part

def _one_stretch(p: Piece) -> list[dict]:
    """A single piece: how much of the part it is, what differs in it, what became of the rest."""
    told = p.told(f"Matches part of {p.name}", f"{p.match()}, {_pct(p.share)} of it.", 0)
    in_bases = told["text"]
    _count_changes(p, told)
    if p.f.qualifiers.get("recoded"):
        told["text"] = (f"{_size(p.f) // 3} residues in a row are those of {p.name}: "
                        f"{(p.a + 2) // 3}\u2013{p.b // 3} of {len(p.protein)}.")
    elif p.also_whole:
        told |= {"title": f"Another match to part of {p.name}", "text": f"{p.match()}. A complete copy is also on this plasmid."}
    elif more := beyond_piece(p.f, p.a, p.b, p.rec, p.held):
        _without_its_beginning(p, told)
        told["text"] += more
    elif rest := rest_nearby(p.f, p.a, p.b, p.rec, p.held, p.cards):
        if instead := _with_the_rest(p, rest, told):
            return [instead]
    else:
        _without_its_beginning(p, told)
        _in_residues(p, told, in_bases)
    if glows(p.card) and not _piece_that_glows(p, told):
        return []
    _around_it(p, told)
    _name_others(p, told)
    return [_weigh(p, told)]


def _without_its_beginning(p: Piece, told: dict) -> None:
    """A promoter that runs to its end. The part may be the shortened form of an intron whose other half stands further up."""
    shortened = "intron" in p.slug and not p.slug.startswith(("CAG", "PCAG"))
    if p.card.get("genbank_type") == "promoter" and p.b == p.bp and p.share >= 0.5 and not shortened:
        told["title"] = f"{p.name} without its first {p.a - 1:,} bases"


def _in_residues(p: Piece, told: dict, in_bases: str) -> None:
    """A piece of a protein is told in its residues, where it is made of whole codons and nothing in it differs."""
    size = _size(p.f)
    if not p.protein or p.a % 3 != 1 or size % 3:
        return
    if str(p.f.extract(p.rec.seq).translate()).rstrip("*") != p.protein[p.a // 3:p.b // 3]:
        return
    residues = _run(p.a // 3 + 1, min(p.b // 3, len(p.protein)))
    told["text"] = told["text"].replace(
        in_bases, f"These {size:,} bp encode residues {residues} of the {len(p.protein):,} of {p.name}.", 1)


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
    elif m := re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", _own_name(p.f)):
        gone = re.findall(r"Δ(\d+)(?:-(\d+))?", m[2] or "")
        told["text"] += _differs_in(int(m[1]) if m[1] else m[2].count(",") + 1 - len(gone))
        for x, y in gone[:3]:
            told["text"] += f" Bases {x}\u2013{y} of the part are missing inside." if y else f" Base {x} of the part is missing inside."


def _differs_in(k: int) -> str:
    return "" if not k else " One base differs." if k == 1 else f" It differs in {k} places."


def _with_the_rest(p: Piece, rest: tuple, told: dict) -> dict | None:
    """Another stretch of the same part stands near by. Gives the finding that replaces this one, if one does."""
    (x, y, u, v), (a, b, s, e), c = rest, (p.a, p.b, p.start, p.end), p.card
    if c.get("coding") and one_intron(p.rec, p.f, a, b, rest):
        one, two = sorted([(a, b), (x, y)])
        return finding("spliced", p.slug, min(s, u), max(e, v), f"Matches {p.name} in two stretches",
                       f"Positions {_run(*one)} and {_run(*two)} of it are here in one gene.", 50, minor=True)
    text = told["text"].replace(f", {_pct(p.share)} of it.", ".", 1)
    if p.slug.startswith("GCaMP") and a > 850 and not _glow_near(p):
        return p.told(f"The calmodulin of {p.name}", text, 40, minor=True)
    told |= {"title": f"Matches {p.name} in two stretches",
             "text": f"{text} Positions {_run(x, y)} of it are at {_run(u, v)}, on the same strand."}
    if glows(c) and p.slug not in PERMUTED and turned_round(p.rec, p.f, a, b, rest):
        one, two = sorted([(a, b), (x, y)])
        told |= {"title": f"A circularly permuted relative of {p.name}",
                 "text": f"Its second part comes first: positions {_run(*two)} of {p.name} are read before positions {_run(*one)}, "
                         "in one reading frame. Many fluorescent sensors are built this way."}
    elif c.get("coding") and open_between(p.rec, p.f, a, rest):
        told |= {"title": f"Like {p.name}, with a stretch that differs",
                 "text": f"One reading frame runs through both stretches that match {p.name}: "
                         f"positions {_run(a, b)} of it are at {_run(s, e)}, and {_run(x, y)} at {_run(u, v)}. "
                         "Nothing interrupts it, but what stands between them is not the same as in the catalog's part."}
        _mark_as_relative(p)
    return None


def _glow_near(p: Piece) -> bool:
    """A fluorescent protein stands within 1.5 kb."""
    return any(glows(p.cards.get(slug_of(g), {})) and _overlap_span(g, max(0, p.start - 1500), p.end + 1500, p.n) for g in p.parts)


def _mark_as_relative(p: Piece) -> None:
    for g in p.stretches:
        g.qualifiers["like"] = ["yes"]


def _piece_that_glows(p: Piece, told: dict) -> bool:
    """A fluorescent protein without its chromophore, or cut in two at one of its loops, which is made so (BiFC): the halves
    end or start at residue 155 to 173, and the match may run a few residues into a linker.
    False when it is told with its other half."""
    first = p.a <= 9                            # it is the beginning of the protein
    if dark := dark_chromophore(p.f, p.a, p.held, p.rec):
        told |= {"title": f"Matches part of {p.name}, with another chromophore",
                 "text": f"{p.match()}. The chromophore is made of residues 65 to 67, which are {dark} here."}
        return True
    cut_at_a_loop = first and 450 <= p.b <= 525 or p.b >= p.bp - 12 and 460 <= p.a <= 525
    # the barrel of GFP and its like, not the infrared ones made from phytochromes
    if p.slug in PERMUTED or not 650 <= p.bp <= 760 or not cut_at_a_loop:
        return True
    mate = other_half(p.f, first, p.parts, p.cards, p.rec)
    if mate and not first:
        return False
    if not mate and rest_beside(p.f, p.a, p.b, p.rec, p.held):
        return True
    changed = p.changes()
    if mate:
        unchanged = slug_of(mate) == p.slug and not changed and not p.changes(mate)
        told |= {"title": "A fluorescent protein with an insert" + (f": {p.name}" if unchanged else ""),
                 "text": f"Its last part is at {_run(*bounds(mate, p.n))}, in the same reading frame: "
                         "one protein, with other residues put into it."}
    else:
        told |= {"title": f"The first part of {p.name}, about two thirds" if first else f"The last part of {p.name}, about one third",
                 "text": f"{p.match('it')}. Fluorescent proteins are often split near here for complementation assays (BiFC).",
                 "source": "PMID 11983170", "url": "https://pubmed.ncbi.nlm.nih.gov/11983170/"}
    if changed:
        told["text"] += f" This part carries {changed}."
    return True


def _around_it(p: Piece, told: dict) -> None:
    """What the reading frame does in front of a piece of a gene and behind it."""
    f, c, rec, size = p.f, p.card, p.rec, _size(p.f)
    if not c.get("coding"):
        return
    ring, lacks_its_end = rec.seq * 2, p.b < p.bp - 30
    at = p.end - 6 if p.forward else (p.start - 41) % p.n
    around_its_end = str(as_read(ring[at:at + 46], p.strand))
    if lacks_its_end and re.search("GTAAGTTTAAA|GTAAGTTTGAT", around_its_end):       # the synthetic introns of worm vectors
        told |= {"title": f"An exon of {p.name}",
                 "text": f"These {size:,} bp are positions {_run(p.a, p.b)} of {p.name}. "
                         "A synthetic intron of the kind used in worm vectors follows, so the gene goes on behind it."}
    from_its_start = c.get("genbank_type") == "CDS" and p.a <= 3
    if from_its_start and lacks_its_end and "source" not in told and _stops_after(f, rec) and not _runs_in(f, rec):
        told["text"] += " It starts at the start codon and a stop codon follows."
    if p.a > 60 and p.b >= p.bp - 3 and _stops_after(f, rec) and (ahead := _frame_before(f, rec)) >= 60:
        read = _translate(rec, str(p.before(3 * ahead))) if 3 * ahead < p.n else ""
        if read and len(_covered_by(read, p.protein, 6)) >= 0.7 * len(read):      # the same protein, with parts of it left out
            told["text"] += (f" What is read before it, {ahead:,} residues, is {p.name} too, "
                             "with stretches of the protein left out.")
        else:
            told["text"] += f" It is the end of a reading frame of {ahead + size // 3:,} residues."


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


# ---------------------------------------------------------------- several stretches of a part

def _several_stretches(p: Piece) -> list[dict]:
    """Two or more pieces of one part."""
    k, spots = len(p.stretches), [bounds(g, p.n) for g in p.stretches]
    where = _join([_run(*spot) for spot in spots[:6]] + [f"{k - 6} more places"] * (k > 6))
    twice = p.here < 0.75 * sum(map(_size, p.stretches))         # mostly the same stretch each time
    if twice:
        told = p.told(f"{k} stretches match the same part of {p.name}",
                      f"They sit at {where} and match much the same stretch of the part, {_pct(p.share)} of it.", 0)
    else:
        told = p.told(f"{k} stretches match parts of {p.name}",
                      f"They sit at {where} and together make up {_pct(p.share)} of the part.", 0)
    if p.also_whole:
        told["text"] += " A complete copy is also on this plasmid."
    spots.sort()
    if k == 2 and not twice:
        (_, b), (u, _) = sorted(map(_at, p.stretches))
        if b and u - b > 20 and spots[1][0] - spots[0][1] <= 10:        # side by side here, apart in the part
            told["text"] += f" In the part they are apart: the {u - b - 1:,} bp between them are missing here."
    if p.card.get("coding") and not twice and _one_frame_through(p, spots):
        told |= {"title": f"Like {p.name}, with stretches that differ",
                 "text": f"One reading frame runs through all {k} stretches that match it, at {where}. "
                         "What stands between them is not the same as in the catalog's part."}
    return [_weigh(p, told)]


def _one_frame_through(p: Piece, spots: list[tuple[int, int]]) -> bool:
    """One open reading frame, about as long as the part, runs through all of its stretches. ``spots``: where they are, in order."""
    lo, hi = spots[0][0], spots[-1][1]
    if any(s > e for s, e in spots) or hi - lo >= 1.3 * p.bp:
        return False
    read_first = min(p.stretches, key=lambda g: bounds(g, p.n)[0] if p.forward else -bounds(g, p.n)[1])
    first_position = (place_in_part(read_first) or (1, 0))[0]
    return "*" not in _translate(p.rec, str(as_read(p.rec.seq[lo - 1:hi], p.strand))[(1 - first_position) % 3:])


# ---------------------------------------------------------------- how much it matters

def _weigh(p: Piece, told: dict) -> dict:
    """The last words on a piece, and how much it matters beside the other findings."""
    f, size, alone, coding = p.f, _size(p.f), len(p.stretches) == 1, bool(p.card.get("coding"))
    second_ltr = p.also_whole and "LTR" in p.slug       # cut short, it is how many retroviral vectors are built, no leftover
    recoded = any(g.qualifiers.get("recoded") for g in p.stretches)
    if second_ltr and alone:
        told |= {"title": f"A shorter copy of the {p.name}", "text": f"{p.match('it')}. The whole one is also on this plasmid."}
    if alone and not recoded and not re.search("differ|It is not the same|carries", told["text"]):
        if len(p.dna) == p.bp and size == p.b - p.a + 1:
            here = str(f.extract(p.rec.seq)).upper()
            told["text"] += _differs_in(sum(x != y for x, y in zip(here, p.dna[p.a - 1:p.b])))
    if not coding and told["title"] == f"Matches part of {p.name}" and (m := re.search(r"It differs in (\d+) places", told["text"])):
        if int(m[1]) >= 4 and int(m[1]) > 0.03 * size:
            told["title"] += ", or of a relative"
    told["score"] = 40 + min(30, size / 20) + 12 * coding - 15 * p.also_whole - 14 * bool(is_minor(f))
    told["minor"] = bool(
        told["minor"] or second_ltr or "without its first" in told["title"] or all(map(is_minor, p.stretches))
        or not coding and size < 150
        or p.slug.startswith("lacZalpha")                    # left over beside the cloning site of many vectors
        # of a protein that does not start here, a remnant is mostly what an earlier plasmid left behind
        or recoded and not (p.a <= 7 and _begins(f, p.rec)))
    return told
