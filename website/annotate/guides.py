"""The guide RNAs of CRISPR systems, short hairpin RNAs and poly(A) tails: what stands between or behind the parts
that make such an RNA, and the sites where a guide is cloned. Features for the map, each with a note that says how it was read."""
from __future__ import annotations

import re

from Bio.SeqFeature import SeqFeature, SimpleLocation

from record import _join, _overlap, _size, bounds, is_piece_of_part, slug_of, top_parts

COMPUTED = "Read by this page from the parts on either side; not a catalog part."
# Enzymes that cut beside their site, used to clone guides without a trace.
TYPE_IIS = {"BbsI": "GAAGAC", "BsaI": "GGTCTC", "BsmBI": "CGTCTC", "SapI": "GCTCTTC", "AarI": "CACCTGC", "BfuAI": "ACCTGC"}


def reverse_complement(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTRYKMBDHV", "TGCAYRMKVHDB"))


def _has_site(s: str) -> bool:
    return any(x in s for e in TYPE_IIS.values() for x in (e, reverse_complement(e)))


_CUTS = {"BbsI": (2, 6), "BsaI": (1, 5), "BsmBI": (1, 5), "SapI": (1, 4), "AarI": (4, 8), "BfuAI": (4, 8)}


def _cut_out(s: str, enzymes: list[str]) -> tuple[int, int]:
    """The stretch of ``s`` that the insert replaces: between the sticky ends that the enzymes
    leave on the vector. Some bases of the promoter's end often stay in place."""
    edges = []
    for e in enzymes:
        near, far = _CUTS[e]
        site = TYPE_IIS[e]
        edges.append((max(-2, s.find(reverse_complement(site)) - near), min(len(s) + 2, s.rfind(site) + len(site) + near)))      # the last base of the promoter may go too
    a, b = min(x for x, _ in edges), max(y for _, y in edges)
    return (a, b) if a < b else (0, len(s))


def _cloning_cut(s: str) -> list[str]:
    """The enzymes that open a guide cloning site: their outermost sites lie at its two
    ends. Sites that a gene in between happens to hold are not one."""
    out = []
    for e in _cutters(s):
        at = [m.start() for x in (TYPE_IIS[e], reverse_complement(TYPE_IIS[e])) for m in re.finditer(x, s)]
        if min(at) <= 40 and max(at) >= len(s) - 46:
            out.append(e)
    return out


class Frame:
    """The record seen from one feature on: positions counted in its own direction."""

    def __init__(self, rec):
        self.n, self.seq = len(rec.seq), str(rec.seq).upper()
        self.circular = rec.annotations.get("topology") == "circular"

    def ends(self, f) -> tuple[int, int]:
        """0-based start and end, clockwise."""
        s, e = bounds(f, self.n)
        return s - 1, e

    def gap(self, a: int, b: int) -> int:
        """Bases from position a clockwise to b; negative on a linear record when b comes first."""
        return (b - a) % self.n if self.circular else b - a

    def between(self, a, b) -> tuple[int, int] | None:
        """The stretch from a's 3' end to b's 5' start in their direction, as a clockwise span."""
        minus = a.location.strand == -1
        lo, hi = (self.ends(b)[1], self.ends(a)[0]) if minus else (self.ends(a)[1], self.ends(b)[0])
        if hi < lo:
            if not self.circular:
                return None
            hi += self.n
        return lo, hi

    def text(self, lo: int, hi: int, strand) -> str:
        s = (self.seq + self.seq)[lo:hi]
        return reverse_complement(s) if strand == -1 else s

    def before(self, f, size: int) -> str:
        """The bases in front of a feature, in its direction."""
        s, e = self.ends(f)
        return self.text(e % self.n, e % self.n + size, -1) if f.location.strand == -1 else self.text((s - size) % self.n, (s - size) % self.n + size, 1)

    def behind(self, f, size: int) -> str:
        """The bases behind a feature, in its direction."""
        s, e = self.ends(f)
        return self.text((s - size) % self.n, (s - size) % self.n + size, -1) if f.location.strand == -1 else self.text(e, e + size, 1)

    def follows(self, f, a: int, b: int, kind: str, label: str, note: str) -> SeqFeature:
        """A feature on bases a to b (from 0) behind another one."""
        s, e = self.ends(f)
        return self.feature(*((s - b, s - a) if f.location.strand == -1 else (e + a, e + b)), f.location.strand, kind, label, note)

    def feature(self, lo: int, hi: int, strand, kind: str, label: str, note: str) -> SeqFeature:
        lo, hi = lo % self.n, (hi - 1) % self.n + 1
        loc = SimpleLocation(lo, hi, strand) if lo < hi else \
            SimpleLocation(lo, self.n, strand) + SimpleLocation(0, hi, strand)
        return SeqFeature(loc, type=kind, qualifiers={"label": [label], "note": [note, COMPUTED]})


def _bseri_door(s: str) -> tuple[int, int] | None:
    """What two BseRI sites that point outwards cut out in front of a scaffold (GAGGAG, 10 and 8 bases on)."""
    p, q = s.find("CTCCTC"), s.rfind("GAGGAG")
    return (max(0, p - 8), min(len(s), q + 14)) if 0 <= p < q and p <= 12 and len(s) - q - 6 <= 12 else None


def _cutters(s: str) -> list[str]:
    """Enzymes of TYPE_IIS with a site in each direction, so that both ends are cut."""
    return [e for e, site in TYPE_IIS.items() if site in s and reverse_complement(site) in s
            and not (e == "BfuAI" and TYPE_IIS["AarI"] in s)]


def _guide_door(fr, lo: int, hi: int, strand, cut: list):
    """The empty site between lo and hi, in front of a scaffold: what the enzymes take out."""
    s = fr.text(lo, hi, strand)
    x, y = _cut_out(s, cut[:2])
    near, far = _CUTS[cut[0]]
    p, q = s.find(reverse_complement(TYPE_IIS[cut[0]])), s.rfind(TYPE_IIS[cut[0]]) + len(TYPE_IIS[cut[0]])
    wide = fr.text(lo - 12, hi + 12, strand) if lo >= 12 and hi + 12 <= fr.n else ""
    sticky = (wide[12 + p - far:12 + p - near], wide[12 + q + near:12 + q + far]) if wide else ()
    lo, hi = (lo + x, lo + y) if strand != -1 else (hi - y, hi - x)
    lo, hi = max(0, lo), min(fr.n, hi) if hi - fr.n in (1, 2) else hi
    return fr.feature(lo, hi, strand, "misc_feature", f"guide cloning site ({_join(cut[:2])})",
                      f"{' or '.join(cut[:2])} cuts out these {hi - lo} bp; the guide goes in their place."
                      + (f" {cut[0]} leaves the sticky ends {sticky[0]} in front of the guide and {sticky[1]} behind it." if sticky else ""))


def _door_behind(fr, g):
    """A type IIS site that cuts right at the start of the scaffold, and its mirror image further up: the
    guide goes between them, whether or not the catalog knows the promoter."""
    minus = g.location.strand == -1
    edge = fr.ends(g)[1] if minus else fr.ends(g)[0]
    far = min(3000, fr.n - _size(g), fr.n - edge if minus else edge)
    s = fr.text(edge, edge + far, -1) if minus else fr.text(edge - far, edge, 1)
    for e, site in TYPE_IIS.items():
        k = s.rfind(site)
        if k < 0 or len(s) - k - len(site) > _CUTS[e][0] + 1 or (p := s.rfind(reverse_complement(site), 0, k)) < 12:
            continue
        lo, hi = (edge, edge + len(s) - p) if minus else (edge - len(s) + p, edge)
        return _guide_door(fr, lo, hi, g.location.strand, [e])
    return None


def guides(rec, cards: dict) -> list[SeqFeature]:
    """Guides and cloning sites for guides, hairpins and tails, in this order."""
    fr = Frame(rec)
    whole = [f for f in top_parts(rec) if not is_piece_of_part(f, cards)]
    promoters = [f for f in top_parts(rec) if f.type == "promoter" or cards.get(slug_of(f), {}).get("feature_type") == "promoter"]
    scaffolds = [f for f in whole if "scaffold" in slug_of(f) and "RNA" in slug_of(f)]
    out = [x for g in scaffolds if (x := _before_scaffold(rec, fr, cards, whole, promoters, g))]
    for g in scaffolds:
        if (door := _door_behind(fr, g)) and not any(
                _overlap(door, x) or fr.gap(*((fr.ends(x)[1], fr.ends(g)[0]) if g.location.strand != -1 else (fr.ends(g)[1], fr.ends(x)[0]))) in range(0, 5) for x in out):
            out.append(door)
    out += _tails(rec, fr)
    for p in promoters:
        if (guide := _before_unknown_scaffold(fr, p)) and not any(_overlap(x, guide) for x in out):
            out.append(guide)
    out += [x for p in promoters if (x := _hairpin(fr, p))]
    return out + _behind_cas12a_repeats(fr, whole) + _spacers(fr, whole, cards)


def _before_scaffold(rec, fr: Frame, cards: dict, whole: list, promoters: list, g) -> SeqFeature | None:
    """What lies between the scaffold of a guide RNA and the promoter in front of it: the guide, or the site where it is cloned."""
    if own := _processed_guide(fr, g):       # before any promoter: the tRNA right in front says more
        return own
    strand, minus = g.location.strand, g.location.strand == -1
    near = [(sp[1] - sp[0], sp) for p in promoters if p.location.strand == strand and (sp := fr.between(p, g)) and 17 <= sp[1] - sp[0] <= 3000]
    if not near:
        return None
    size, (lo, hi) = min(near)
    s = fr.text(lo, hi, strand)
    if (door := _bseri_door(s)) and not _has_site(s):
        a, b = (hi - door[1], hi - door[0]) if minus else (lo + door[0], lo + door[1])
        return fr.feature(a, b, strand, "misc_feature", "guide cloning site (BseRI)", f"BseRI cuts out these {b - a} bp; the guide goes in their place.")
    if cut := _cloning_cut(s):
        return _guide_door(fr, lo, hi, strand, cut)
    if size > 300 and any(cards.get(slug_of(h), {}).get("coding") and _size(h) >= 200 and lo <= bounds(h, fr.n)[0] - 1 and bounds(h, fr.n)[1] <= hi for h in top_parts(rec)):
        return None                     # a cassette (ccdB, a marker) stands where the guide will go
    if size <= 24:
        return _guide_behind_promoter(fr, promoters, g, lo, hi)
    if _has_site(s[-60:]) and not _one_of_a_row(fr, whole, g, s) or "GCGGCCGC" in s[-30:]:
        return None
    for h in whole:                     # another part stands right in front of the scaffold
        a, b = (lo, fr.ends(h)[0]) if minus else (fr.ends(h)[1], hi)
        if h is not g and b >= a and fr.gap(a, b) <= 20:
            return None
    if size <= 45:                      # a base or more on either side: which twenty is the guide is not for us to say
        return fr.feature(lo, hi, strand, "misc_RNA", f"guide within: {s}", f"The {size} bases between the promoter and the scaffold; the guide is among them.")
    return fr.feature(*((lo, lo + 20) if minus else (hi - 20, hi)), strand, "misc_RNA", f"guide: {s[-20:]}", "The 20 bases in front of the scaffold, where the guide sits.")


def _one_of_a_row(fr: Frame, whole: list, g, s: str) -> bool:
    """The one enzyme site lies in the guide itself, and another scaffold here has the same bases in front of its guide:
    a row of guides, not a cloning site."""
    if _has_site(s[-60:-20]) or len([1 for site in TYPE_IIS.values() for x in (site, reverse_complement(site)) if x in s[-20:]]) != 1:
        return False
    front = s[-50:-20]
    return any(front[i:i + 14] in fr.before(h, 50)[:30] for h in whole if h is not g and slug_of(h) == slug_of(g) for i in range(len(front) - 13))


def _matches(size: int) -> str:
    return f"The {size} bases between the promoter and the scaffold: what the guide RNA matches."


def _guide_behind_promoter(fr: Frame, promoters: list, g, lo: int, hi: int) -> SeqFeature | None:
    """The bases between promoter and scaffold are about as many as a guide has."""
    strand, minus, size, s = g.location.strand, g.location.strand == -1, hi - lo, fr.text(lo, hi, g.location.strand)
    if "GCGGCCGC" in s:                 # a cloning site stands where the guide goes
        return None
    # U6 and T7 start on a G that often is added in front of a 20-base guide
    add = 1 if size == 21 and s[0] == "G" else 0
    # nineteen behind a promoter that ends on the G where the transcript starts: that G is the first of twenty
    if size == 19 and not minus and lo > 0 and fr.text(lo - 1, lo, 1) == "G":
        lo, s = lo - 1, "G" + s
    elif size == 19 and minus and hi < fr.n and fr.text(hi, hi + 1, -1) == "G":
        hi, s = hi + 1, "G" + s
    elif size == 22 and s[:2] in ("TG", "TT") and any(slug_of(p) == "mU6" and fr.between(p, g) == (lo, hi) for p in promoters):
        add = 2                         # the last bases of the promoter, which the catalog part leaves out
    return fr.feature(*((lo, hi - add) if minus else (lo + add, hi)), strand, "misc_RNA", f"guide: {s[add:]}", _matches(len(s) - add))


def _before_unknown_scaffold(fr: Frame, p) -> SeqFeature | None:
    """A scaffold with other loops (MS2 stem loops) still starts as every SpCas9 scaffold does."""
    m = re.match(r"([ACGT]{19,22}?)GTTT[ACGT]{1,2}GAGCTA", fr.behind(p, 40))
    if not m or not re.match(r"[hm]U6|7SK|H1_|U6|AtU6|dU6|zebrafish_U6|T7|PT7|J23119", slug_of(p)) or _has_site(m[1]):
        return None
    add = 1 if len(m[1]) == 21 and m[1][0] == "G" else 0
    return fr.follows(p, add, len(m[1]), "misc_RNA", f"guide: {m[1][add:]}", _matches(len(m[1]) - add))


def _tails(rec, fr: Frame) -> list[SeqFeature]:
    """The tail of an mRNA template. Read from a T7, SP6 or T3 promoter on the other strand only, it is a run of U
    (the end of hepatitis C virus)."""
    out, phage = [], {p.location.strand for p in top_parts(rec) if re.match(r"PT7|T7lac|SP6|T3_pro|PT3", slug_of(p))}
    for strand, base in ((1, "A"), (-1, "T")):
        for m in re.finditer(base + "{30,}", fr.seq):
            k = len(m[0])
            out.append(fr.feature(m.start(), m.end(), -strand, "misc_feature", f"poly(U) stretch ({k} T)",
                                  f"{k} T in a row, which the RNA read from the promoter on this strand has as U.") if phage == {-strand} else
                       fr.feature(m.start(), m.end(), strand, "misc_feature", f"poly(A) stretch ({k} A)",
                                  f"{k} A in a row. In a template for RNA made in the tube, such a stretch gives the transcript its poly(A) tail."))
    return out


def _hairpin(fr: Frame, p) -> SeqFeature | None:
    """A short hairpin RNA: stem, loop and stem again right behind the promoter, then the T run that ends it."""
    if not re.match(r"[hm]?U6|7SK|H1_", slug_of(p)):
        return None
    s = fr.behind(p, 100)
    for i in range(0, 14):
        for size in range(29, 17, -1):
            stem = s[i:i + size]
            j = s.find(reverse_complement(stem), i + size + 5, i + 2 * size + 24) if len(stem) == size else -1
            if j > 0 and re.search("T{4,}", s[j + size:j + size + 12]):
                return fr.follows(p, i, j + size, "misc_RNA", f"shRNA: {stem}",
                                  f"A hairpin behind the promoter: a stem of {size} bases and its loop, as in a short hairpin RNA.")
    return None


def _behind_cas12a_repeats(fr: Frame, whole: list) -> list[SeqFeature]:
    """Cas12a: the repeat comes first, and the guide runs from it to the next repeat, the
    terminator or the run of T that ends a polymerase III transcript."""
    out, repeats = [], [f for f in whole if slug_of(f).endswith("Cas12a_direct_repeat")]
    starts = [fr.ends(h) for h in whole if h.location.strand is not None]
    for g in repeats:
        minus = g.location.strand == -1
        edge = fr.ends(g)[0] if minus else fr.ends(g)[1]
        near = [d for a, b in starts if 16 <= (d := ((edge - b) if minus else (a - edge)) % fr.n) <= 60]
        s, size = fr.behind(g, 60), min(near, default=60)
        if cut := _cloning_cut(s[:size]):
            out.append(fr.follows(g, 0, size, "misc_feature", f"guide cloning site ({_join(cut[:2])})",
                                  f"{' or '.join(cut[:2])} cuts out these {size} bp; the guide goes in their place."))
            continue
        ends = [m.start() for m in re.finditer("T{5,}", s) if 18 <= m.start() <= 28] + [d for d in near if d <= 30]
        if not ends:                    # the last guide of an array, as long as the one before it, with a tRNA behind
            text = fr.behind(g, 160)
            before = {d - _size(g) for a, b in map(fr.ends, repeats) if 34 <= (d := ((a - fr.ends(g)[0]) if minus else (edge - b)) % fr.n) <= 60}
            ends = [k for k in before if 18 <= k <= 28 and any(_trna_starts(text[k + more:]) for more in range(11))]
        # a run of T inside it would end the transcript: what stands behind the last repeat of an array is no guide
        if ends and not _has_site(guide := s[:min(ends)]) and not re.search("T{5}", guide):
            out.append(fr.follows(g, 0, len(guide), "misc_RNA", f"guide: {guide}", f"The {len(guide)} bases behind the Cas12a repeat, where the guide sits."))
    return out


def _spacers(fr: Frame, whole: list, cards: dict) -> list[SeqFeature]:
    """What lies between two CRISPR repeats. The repeat of Cas13 stands in front of its guide: the last one runs to the T run that ends the RNA."""
    out = []
    repeats = [f for f in whole if re.search(r"_repeat|direct_repeat", slug_of(f)) and "Cas12a" not in slug_of(f) and "inverted" not in slug_of(f)
               and cards.get(slug_of(f), {}).get("bp", 99) <= 50]
    for a in repeats:
        near = [(sp[1] - sp[0], sp) for b in repeats if b is not a and slug_of(a) == slug_of(b)
                and b.location.strand == a.location.strand and (sp := fr.between(a, b)) and 18 <= sp[1] - sp[0] <= 60]
        if near:
            size, (lo, hi) = min(near)
            s = fr.text(lo, hi, a.location.strand)
            cut = _cloning_cut(s)
            out.append(fr.feature(lo, hi, a.location.strand, "misc_feature",
                                  f"spacer cloning site ({_join(cut[:2])})" if cut else f"spacer: {s}",
                                  f"{' or '.join(cut[:2])} cuts out these {size} bp; the spacer goes in their place." if cut
                                  else f"The {size} bases between two repeats."))
        elif "Cas13" in slug_of(a):
            s = fr.behind(a, 45)
            if (m := re.search("T{5,}", s)) and 20 <= (size := m.start()) <= 32 and not _has_site(s[:size]):
                out.append(fr.follows(a, 0, size, "misc_RNA", f"spacer: {s[:size]}", f"The {size} bases behind the last repeat, up to the T run where the RNA ends."))
    return out


def _trna_starts(s: str) -> bool:
    """A tRNA begins with the first base: its first seven bases pair with the seven behind its T loop."""
    return any(sum(x != y for x, y in zip(reverse_complement(s[m.start() + 12:m.start() + 19]), s[:7])) <= 1 for m in re.finditer(r"(?=TTC[AG]A[ACGT]{2}C)", s[:95])
               if 50 <= m.start() <= 78 and len(s) >= m.start() + 19)


def _processed_guide(fr, g):
    """The guide in front of a scaffold where the RNA is cut free by a tRNA or a hammerhead ribozyme."""
    minus = g.location.strand == -1
    s0, e0 = fr.ends(g)
    if not fr.circular and (s0 < 140 or e0 + 140 > fr.n):
        return None
    ahead = fr.before(g, 140)
    size = 0
    if m := re.search(r"CTGA[TG]GAG[ACGT]{4,16}GAAAC[ACGT]{3,14}GTC([ACGT]{19,21})$", ahead):
        size = len(m[1])
    # any tRNA: its T loop, the stem behind it, and seven bases that pair with its first seven
    for m in re.finditer(r"(?=TTC[AG]A[ACGT]{2}C)", ahead):
        k = m.start() + 12
        stem = reverse_complement(ahead[k:k + 7])
        if len(stem) == 7 and any(sum(x != y for x, y in zip(stem, ahead[i:i + 7])) <= 1 for i in range(max(0, k - 75), max(0, k - 56))) and 19 <= len(ahead) - k - 8 <= 45:
            size = len(ahead) - k - 8
    if not size or _has_site(ahead[-size:]):
        return None
    a, b = (e0, e0 + size) if minus else (s0 - size, s0)
    if size > 24:
        return fr.feature(a, b, g.location.strand, "misc_RNA", f"guide within: {ahead[-size:]}",
                          f"The {size} bases between the tRNA and the scaffold; the guide is among them.")
    return fr.feature(a, b, g.location.strand, "misc_RNA", f"guide: {ahead[-size:]}",
                      f"The {size} bases between the RNA that is cut off in front and the scaffold: what the guide RNA matches.")
