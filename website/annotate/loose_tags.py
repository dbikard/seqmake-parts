"""Tags that are not in the reading frame of any protein."""
from __future__ import annotations

import re
from dataclasses import dataclass

from record import _called, _label, _names, _overlap_span, _size, bounds, finding, is_piece_of_part, slug_of, top_parts

STOPS = ("TAA", "TAG", "TGA")


def _behind_stop(x, g, text: str, n: int, st: int, circular: bool) -> bool:
    """A stop codon in the frame of gene ``g`` lies between it and the tag ``x`` behind it."""
    first = lambda f: bounds(f, n)[0] - 1 if st == 1 else n - bounds(f, n)[1]
    a, t = first(g), first(x)
    if (a - t) % n <= 150:              # in front of the gene
        return False
    t += n if t < a else 0
    ring = text + text if circular else text
    return any(ring[i:i + 3] in STOPS for i in range(a, t - 2, 3))


def _frame_in_front(text: str, at: int, parts: list, n: int) -> tuple[int, int] | None:
    """The longest reading frame of 100 residues or more, from an ATG, whose stop codon lies in the 300 bases before
    a tag at ``at``: (its stop, its start). None unless the tag's own frame is closed there as well, with
    no start codon between that stop and the tag, and nothing between that starts or ends a transcript."""
    inside = lambda i, kinds: any(c.get("feature_type") in kinds and (i % n - a) % n < size for (a, size), c in parts)
    own = next((i for i in range(at - 3, max(-1, at - 304), -3) if text[i:i + 3] in STOPS), None)
    if own is None or any(text[k:k + 3] == "ATG" for k in range(own, at, 3)):
        return None
    # GTG and TTG start a protein only behind a ribosome binding site
    if any(text[k:k + 3] in ("GTG", "TTG") and any(inside(k - d, ("RBS",)) for d in range(4, 16)) for k in range(own, at, 3)):
        return None
    best = None
    for i in range(at - 3, max(2, at - 304), -1):
        if text[i:i + 3] not in STOPS:
            continue
        k, met = i - 3, None
        while k >= max(0, i - 9000) and text[k:k + 3] not in STOPS:
            # an ATG inside a promoter is not where the protein starts
            if text[k:k + 3] == "ATG" and not inside(k, ("promoter",)):
                met = k
            k -= 3
        # in the frame of the tag 100 residues are enough, in another one a chance frame is longer
        if met is not None and (i - met) // 3 >= (100 if (at - i) % 3 == 0 else 150) and (best is None or i - met > best[0] - best[1]):
            best = i, met
    if best is None or any(inside(j, ("promoter", "terminator", "polyA_signal")) for j in range(best[0] + 3, at)):
        return None
    return best


@dataclass
class Strand:
    """One strand of the plasmid, its bases counted from 0 in reading direction, and what is read on it."""
    rec: object
    cards: dict
    way: int

    def __post_init__(self):
        text = str(self.rec.seq).upper()
        self.text = text if self.way == 1 else text[::-1].translate(str.maketrans("ACGT", "TGCA"))
        self.n, self.circular = len(text), self.rec.annotations.get("topology") == "circular"
        self.parts = [g for g in top_parts(self.rec) if g.location.strand == self.way]
        self.genes = [f for f in self.parts if self.type_of(f) == "CDS" and _size(f) >= 300
                      and not is_piece_of_part(f, self.cards) and not re.match("ccdB|sacB|lacZ|cat", slug_of(f))]     # those a cloning takes out

    def first(self, g) -> int:
        """The first base of a feature, in the reading direction of this strand."""
        s, e = bounds(g, self.n)
        return s - 1 if self.way == 1 else self.n - e

    def type_of(self, g) -> str:
        return self.cards.get(slug_of(g), {}).get("feature_type", "")

    def around(self, at: int) -> tuple[str, int]:
        """The strand written so that it can be read far to both sides of the base ``at``, and where that base is then."""
        return (self.text * 3, at + self.n) if self.circular else (self.text, at)


def unfused_tags(rec, cards: dict) -> list[dict]:
    """A short tag behind the stop codon of the gene in front of it, in no frame that starts
    in between: it is on the plasmid, but not on that protein."""
    introns = [g for g in rec.features if g.location is not None and (cards.get(slug_of(g), {}).get("feature_type") == "intron" or "intron" in _label(g))]
    strands = {way: Strand(rec, cards, way) for way in (1, -1)}
    out: list[dict] = []
    for f in top_parts(rec):
        # gp41's is a rest of HIV's env gene in lentiviral vectors, no tag; a linker or a signal serves the protein it is read with
        if cards.get(slug_of(f), {}).get("feature_type") != "protein_domain" or _size(f) > 135 or is_piece_of_part(f, cards) \
                or re.search("gp41|linker|signal", slug_of(f), re.I) or re.search("2A$|intein|NLS|NES", slug_of(f), re.I):
            continue
        strand = strands[f.location.strand]
        tag = strand.first(f)
        near = [(d, g) for g in strand.genes if 0 <= (d := (tag - strand.first(g) - _size(g)) % strand.n) <= 300
                and (strand.circular or tag >= strand.first(g) + _size(g))]
        told = _behind_a_gene(strand, f, *min(near, key=lambda x: x[0]), introns) if near else \
            (_closed_behind(strand, f) if not introns else None) or _behind_an_insert(strand, f, introns)
        if told:
            f.qualifiers["unfused"] = ["yes"]
            out.append(told)
    # copies of one tag in a row (3xFLAG) are told once
    return [x for k, x in enumerate(out) if not any(y["title"] == x["title"] and abs(y["start"] - x["start"]) < 200 for y in out[:k])]


def _tell(strand: Strand, f, title: str, text: str, score: int) -> dict:
    return finding("unfused", slug_of(f), *bounds(f, strand.n), title, text, score, minor=True)


def _what(strand: Strand, f) -> tuple[str, str]:
    name = _names(strand.cards.get(slug_of(f), {}), slug_of(f))
    return name, "site" if "site" in name else "tag"


def _copies_of(strand: Strand, f) -> list:
    """The features of this strand that are the same tag, in any length of a row of histidines."""
    return [x for x in strand.rec.features if x.location is not None and x.location.strand == strand.way
            and (slug_of(x) == slug_of(f) or slug_of(x).endswith("xHis") and slug_of(f).endswith("xHis"))]


def _closed_behind(strand: Strand, f) -> dict | None:
    """A tag in front of a place for an insert, with its own start codon and a stop codon right behind it."""
    n, cards = strand.n, strand.cards
    text, at = strand.around(strand.first(f))
    stop = next((i for i in range(at, max(-1, at - 184), -3) if text[i:i + 3] in STOPS), None)
    shut = next((k for k in range(at + _size(f), at + _size(f) + 10, 3) if text[k:k + 3] in STOPS), None)
    met = None if stop is None else next((k for k in range(stop, at + 1, 3) if text[k:k + 3] == "ATG"), None)
    if met is None or shut is None or at - met > 60:
        return None
    # inside a gene, or a long frame, of another reading: that is the gene there
    if any(g is not f and cards.get(slug_of(g), {}).get("coding") and _size(g) >= 150
           and (met % n - strand.first(g)) % n < _size(g) and (met % n - strand.first(g)) % 3 for g in strand.parts):
        return None
    if met >= 303 and any(not {text[k:k + 3] for k in range(met + d - 300, met + d, 3)} & set(STOPS) for d in (1, 2)):
        return None
    # behind a place for an insert, the stop codon is where it belongs
    if any(g is not f and _size(g) >= 90 and g.type != "misc_feature" and (strand.first(g) - shut % n) % n <= 300
           and strand.type_of(g) in ("terminator", "promoter", "rep_origin") for g in top_parts(strand.rec)):
        return None
    return _tell(strand, f, f"A stop codon stands behind the {_what(strand, f)[0]}",
                 f"The reading frame that holds it starts with an ATG and ends after {(shut - met) // 3} residues, so what follows is not fused to the tag.", 46)


def _behind_an_insert(strand: Strand, f, introns: list) -> dict | None:
    """Behind an insert no part explains: a frame of 100 residues or more ends shortly before the tag."""
    n, cards, tag = strand.n, strand.cards, strand.first(f)
    if any((tag - strand.first(x)) % n < 9000 and _size(x) < 9000 and not re.search(r"^CAG|^CBh|^chimeric|_5UTR", slug_of(x)) for x in introns):
        return None                     # a splice may skip the stop codon
    text, at = strand.around(tag)
    found = _frame_in_front(text, at, [((strand.first(x), _size(x)), cards.get(slug_of(x), {})) for x in strand.parts if x is not f], n)
    if not found:
        return None
    stop, met = found
    size = stop - met
    lo = met % n if strand.way == 1 else (-met - size) % n
    for g in top_parts(strand.rec):
        shared = _overlap_span(g, lo, lo + size, n)
        # that frame is the back of a gene, or the insert takes the place of ccdB and of its stop codon
        if g.location.strand == -strand.way and cards.get(slug_of(g), {}).get("coding") and shared >= 90 or \
                g.location.strand == strand.way and slug_of(g) == "ccdB" and shared >= 30:
            return None
    again = any(x is not f and 0 <= (strand.first(x) - met) % n < size for x in _copies_of(strand, f))      # another copy of the tag is on it
    (name, what), (s, e), away = _what(strand, f), bounds(f, n), at - stop - 3
    return _tell(strand, f, f"A stop codon lies before the {name}" + f" at {s:,}\u2013{e:,}" * again,
                 f"The open reading frame in front of it ends {_away(away)} before {'this copy of ' * again}the {what}.", 44)


def _away(bases: int) -> str:
    return f"{bases:,} base{'s' * (bases > 1)}" if bases else "right"


def _behind_a_gene(strand: Strand, f, d: int, g, introns: list) -> dict | None:
    """The gene ``g`` ends ``d`` bases before the tag, with its own stop codon."""
    n, a, size = strand.n, strand.first(g), _size(g)
    if any(0 <= (strand.first(x) - a) % n < size + d for x in introns):
        return None                     # a splice may skip the stop codon
    text = strand.text * 2 if strand.circular else strand.text
    at = a + size + d                   # the tag's first base
    end = next((i for i in range(a, at + 3, 3) if text[i:i + 3] in STOPS), None)
    if end is None or end < a + size - 6 or end + 3 > at:       # reads through to the tag, or a broken gene
        return None
    # from the tag back to the gene's stop: a start codon of its own makes it another protein's tag
    for i in range(at, end, -3):
        if text[i:i + 3] in STOPS:
            break
        if text[i:i + 3] in ("ATG", "GTG", "TTG"):
            return None
    # the protein may carry another copy of the same tag
    again = any(bounds(x, n) != bounds(f, n) and min((strand.first(x) - a) % n, (a - strand.first(x)) % n) <= size + 150
                and not _behind_stop(x, g, strand.text, n, strand.way, strand.circular) for x in _copies_of(strand, f))
    (name, what), (s, e), gene = _what(strand, f), bounds(f, n), _called(g, strand.cards)
    return _tell(strand, f, f"The {name}{f' at {s:,}\u2013{e:,}' * again} is not on {gene}",
                 f"{'The reading frame of ' * (end > a + size)}{gene} ends at its stop codon, {_away(at - end - 3)} before {'this copy of ' * again}the {what}.", 45)
