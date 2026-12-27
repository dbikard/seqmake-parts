"""Features that follow from where the parts lie: the guide between a promoter and a guide
scaffold, the site where a guide is cloned, a row of Tet operators, two ITRs of unequal length,
an att site made of two halves. Pure functions over an annotated record, like the modules
insights.py calls.

They name and measure what is there. What a plasmid does, or needs, is not said here.
"""
from __future__ import annotations

import re

from Bio.SeqFeature import SeqFeature, SimpleLocation

from record import _join, _overlap, _size, bounds, is_piece_of_part, slug_of, top_parts

COMPUTED = "Read by this page from the parts on either side; not a catalog part."
# Enzymes that cut beside their site, used to clone guides without a trace.
_TYPE_IIS = {"BbsI": "GAAGAC", "BsaI": "GGTCTC", "BsmBI": "CGTCTC", "SapI": "GCTCTTC", "AarI": "CACCTGC", "BfuAI": "ACCTGC"}
_ITR = re.compile(r"^AAV2_(vector_)?ITR")


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTRYKMBDHV", "TGCAYRMKVHDB"))


def _has_site(s: str) -> bool:
    return any(x in s for e in _TYPE_IIS.values() for x in (e, _rc(e)))


_CUTS = {"BbsI": (2, 6), "BsaI": (1, 5), "BsmBI": (1, 5), "SapI": (1, 4), "AarI": (4, 8), "BfuAI": (4, 8)}


def _cut_out(s: str, enzymes: list[str]) -> tuple[int, int]:
    """The stretch of ``s`` that the insert replaces: between the sticky ends that the enzymes
    leave on the vector. Some bases of the promoter's end often stay in place."""
    edges = []
    for e in enzymes:
        near, far = _CUTS[e]
        site = _TYPE_IIS[e]
        edges.append((max(-2, s.find(_rc(site)) - near), min(len(s) + 2, s.rfind(site) + len(site) + near)))      # the last base of the promoter may go too
    a, b = min(x for x, _ in edges), max(y for _, y in edges)
    return (a, b) if a < b else (0, len(s))


def _cloning_cut(s: str) -> list[str]:
    """The enzymes that open a guide cloning site: their outermost sites lie at its two
    ends. Sites that a gene in between happens to hold are not one."""
    out = []
    for e in _cutters(s):
        at = [m.start() for x in (_TYPE_IIS[e], _rc(_TYPE_IIS[e])) for m in re.finditer(x, s)]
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
        return _rc(s) if strand == -1 else s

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
    """Enzymes of _TYPE_IIS with a site in each direction, so that both ends are cut."""
    return [e for e, site in _TYPE_IIS.items() if site in s and _rc(site) in s
            and not (e == "BfuAI" and _TYPE_IIS["AarI"] in s)]


def _guide_door(fr, lo: int, hi: int, strand, cut: list):
    """The empty site between lo and hi, in front of a scaffold: what the enzymes take out."""
    s = fr.text(lo, hi, strand)
    x, y = _cut_out(s, cut[:2])
    near, far = _CUTS[cut[0]]
    p, q = s.find(_rc(_TYPE_IIS[cut[0]])), s.rfind(_TYPE_IIS[cut[0]]) + len(_TYPE_IIS[cut[0]])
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
    for e, site in _TYPE_IIS.items():
        k = s.rfind(site)
        if k < 0 or len(s) - k - len(site) > _CUTS[e][0] + 1 or (p := s.rfind(_rc(site), 0, k)) < 12:
            continue
        lo, hi = (edge, edge + len(s) - p) if minus else (edge - len(s) + p, edge)
        return _guide_door(fr, lo, hi, g.location.strand, [e])
    return None


def guides(rec, cards: dict) -> list[SeqFeature]:
    """What lies between a promoter and the guide scaffold it drives, and between two CRISPR repeats."""
    fr = Frame(rec)
    whole = [f for f in top_parts(rec) if not is_piece_of_part(f, cards)]
    promoters = [f for f in top_parts(rec) if f.type == "promoter" or cards.get(slug_of(f), {}).get("feature_type") == "promoter"]
    out = []

    def same_front(g, s: str) -> bool:
        """The one enzyme site lies in the guide itself, and another scaffold here has the same bases in front of its guide:
        a row of guides, not a cloning site."""
        if _has_site(s[-60:-20]) or len([1 for site in _TYPE_IIS.values() for x in (site, _rc(site)) if x in s[-20:]]) != 1:
            return False
        front = s[-50:-20]
        for h in whole:
            if h is not g and slug_of(h) == slug_of(g):
                a, b = fr.ends(h)
                other = fr.text(b + 20, b + 50, -1) if h.location.strand == -1 else fr.text((a - 50) % fr.n, (a - 50) % fr.n + 30, 1)
                if any(front[i:i + 14] in other for i in range(len(front) - 13)):
                    return True
        return False

    for g in whole:
        slug = slug_of(g)
        if "scaffold" in slug and "RNA" in slug:
            near = [(sp[1] - sp[0], sp) for p in promoters if p.location.strand == g.location.strand
                    and (sp := fr.between(p, g)) and 17 <= sp[1] - sp[0] <= 3000]
            size, (lo, hi) = min(near, default=(0, (0, 0)))
            if own := _processed_guide(fr, g, whole):       # before any promoter: the tRNA right in front says more
                out.append(own)
                continue
            if not near:
                continue
            s = fr.text(lo, hi, g.location.strand)
            if (door := _bseri_door(s)) and not _has_site(s):
                a, b = (lo + door[0], lo + door[1]) if g.location.strand != -1 else (hi - door[1], hi - door[0])
                out.append(fr.feature(a, b, g.location.strand, "misc_feature", "guide cloning site (BseRI)",
                                      f"BseRI cuts out these {b - a} bp; the guide goes in their place."))
            elif cut := _cloning_cut(s):
                out.append(_guide_door(fr, lo, hi, g.location.strand, cut))
            elif size > 300 and any(cards.get(slug_of(h), {}).get("coding") and _size(h) >= 200 and lo <= x[0] - 1 and x[1] <= hi for h in top_parts(rec)
                                    for x in [bounds(h, fr.n)]):
                continue                # a cassette (ccdB, a marker) stands where the guide will go
            elif 24 < size and (not _has_site(s[-60:]) or same_front(g, s)) and not any(
                    fr.gap(*(x if g.location.strand != -1 else x[::-1])) <= 20 for h in whole if h is not g
                    for x in [(fr.ends(h)[1], hi) if g.location.strand != -1 else (fr.ends(h)[0], lo)]
                    if (x[1] - x[0] if g.location.strand != -1 else x[0] - x[1]) >= 0):
                if "GCGGCCGC" in s[-30:]:
                    continue
                if size <= 45:          # a base or more on either side: which twenty is the guide is not for us to say
                    out.append(fr.feature(lo, hi, g.location.strand, "misc_RNA", f"guide within: {s}",
                                          f"The {size} bases between the promoter and the scaffold; the guide is among them."))
                    continue
                a, b = (hi - 20, hi) if g.location.strand != -1 else (lo, lo + 20)
                out.append(fr.feature(a, b, g.location.strand, "misc_RNA", f"guide: {s[-20:]}",
                                      "The 20 bases in front of the scaffold, where the guide sits."))
            elif size <= 24:
                # U6 and T7 start on a G that often is added in front of a 20-base guide
                add = 1 if size == 21 and s[0] == "G" else 0
                # nineteen behind a promoter that ends on the G where the transcript starts: that G is the first of twenty
                if size == 19 and fr.text(lo - 1, hi, 1)[:1] == "G" and g.location.strand != -1 and lo > 0:
                    lo, size, s = lo - 1, 20, "G" + s
                elif size == 19 and g.location.strand == -1 and hi < fr.n and fr.text(lo, hi + 1, -1)[:1] == "G":
                    hi, size, s = hi + 1, 20, "G" + s
                if size == 22 and s[:2] in ("TG", "TT") and any(slug_of(p) == "mU6" and fr.between(p, g) == (lo, hi) for p in promoters):
                    add = 2             # the last bases of the promoter, which the catalog part leaves out
                if "GCGGCCGC" in s:     # a cloning site stands where the guide goes
                    continue
                a, b = (lo + add, hi) if g.location.strand != -1 else (lo, hi - add)
                out.append(fr.feature(a, b, g.location.strand, "misc_RNA", f"guide: {s[add:]}",
                                      f"The {size - add} bases between the promoter and the scaffold: what the guide RNA matches."))
    for g in whole:
        if "scaffold" in slug_of(g) and "RNA" in slug_of(g) and (door := _door_behind(fr, g)) and not any(
                _overlap(door, x) or fr.gap(*((fr.ends(x)[1], fr.ends(g)[0]) if g.location.strand != -1 else (fr.ends(g)[1], fr.ends(x)[0]))) in range(0, 5) for x in out):
            out.append(door)
    # the tail of an mRNA template
    for strand, base in ((1, "A"), (-1, "T")):
        for m in re.finditer(base + "{30,}", fr.seq):
            k = m.end() - m.start()
            # read from a T7, SP6 or T3 promoter on the other strand only, it is a run of U (the end of hepatitis C virus)
            phage = {p.location.strand for p in top_parts(rec) if re.match(r"PT7|T7lac|SP6|T3_pro|PT3", slug_of(p))}
            if phage == {-strand}:
                out.append(fr.feature(m.start(), m.end(), -strand, "misc_feature", f"poly(U) stretch ({k} T)",
                                      f"{k} T in a row, which the RNA read from the promoter on this strand has as U."))
                continue
            out.append(fr.feature(m.start(), m.end(), strand, "misc_feature", f"poly(A) stretch ({k} A)",
                                  f"{k} A in a row. In a template for RNA made in the tube, such a stretch gives the transcript its poly(A) tail."))
    # a scaffold with other loops (MS2 stem loops) still starts as every SpCas9 scaffold does
    for p in promoters:
        minus = p.location.strand == -1
        lo, hi = fr.ends(p)
        ahead = fr.text((lo - 40) % fr.n, (lo - 40) % fr.n + 40, -1) if minus else fr.text(hi, hi + 40, 1)
        m = re.match(r"([ACGT]{19,22}?)GTTT[ACGT]{1,2}GAGCTA", ahead)
        if m and re.match(r"[hm]U6|7SK|H1_|U6|AtU6|dU6|zebrafish_U6|T7|PT7|J23119", slug_of(p)) and not _has_site(m[1]):
            size = len(m[1])
            a, b = (lo - size, lo) if minus else (hi, hi + size)
            add = 1 if size == 21 and m[1][0] == "G" else 0
            a, b = (a, b - add) if minus else (a + add, b)
            if not any(_overlap(x, y) for y in [fr.feature(a, b, p.location.strand, "misc_RNA", "", "")] for x in out):
                out.append(fr.feature(a, b, p.location.strand, "misc_RNA", f"guide: {m[1][add:]}",
                                      f"The {size - add} bases between the promoter and the scaffold: what the guide RNA matches."))
    # a short hairpin RNA: stem, loop and stem again right behind the promoter, then the T run that ends it
    for p in promoters:
        if not re.match(r"[hm]?U6|7SK|H1_", slug_of(p)):
            continue
        minus = p.location.strand == -1
        edge = fr.ends(p)[0] if minus else fr.ends(p)[1]
        s = fr.text((edge - 100) % fr.n, (edge - 100) % fr.n + 100, -1) if minus else fr.text(edge, edge + 100, 1)
        hit = None
        for i in range(0, 14):
            for size in range(29, 17, -1):
                stem = s[i:i + size]
                j = s.find(_rc(stem), i + size + 5, i + 2 * size + 24) if len(stem) == size else -1
                if j > 0 and re.search("T{4,}", s[j + size:j + size + 12]):
                    hit = (i, j + size, stem)
                    break
            if hit:
                break
        if hit:
            i, j, stem = hit
            a, b = (edge - j, edge - i) if minus else (edge + i, edge + j)
            out.append(fr.feature(a, b, p.location.strand, "misc_RNA", f"shRNA: {stem}",
                                  f"A hairpin behind the promoter: a stem of {len(stem)} bases and its loop, as in a short hairpin RNA."))
    # Cas12a: the repeat comes first, and the guide runs from it to the next repeat, the
    # terminator or the run of T that ends a polymerase III transcript
    twelve = [f for f in whole if slug_of(f).endswith("Cas12a_direct_repeat")]
    starts = [fr.ends(h) for h in whole if h.location.strand is not None]
    for g in twelve:
        minus = g.location.strand == -1
        edge = fr.ends(g)[0] if minus else fr.ends(g)[1]
        near = [d for a, b in starts if 16 <= (d := ((edge - b) if minus else (a - edge)) % fr.n) <= 60]
        s = fr.text((edge - 60) % fr.n, (edge - 60) % fr.n + 60, -1) if minus else fr.text(edge, edge + 60, 1)
        if cut := _cloning_cut(s[:min(near, default=60)]):
            size = min(near, default=60)
            a, b = (edge - size, edge) if minus else (edge, edge + size)
            out.append(fr.feature(a, b, g.location.strand, "misc_feature", f"guide cloning site ({_join(cut[:2])})",
                                  f"{' or '.join(cut[:2])} cuts out these {size} bp; the guide goes in their place."))
            continue
        ends = [m.start() for m in re.finditer("T{5,}", s) if 18 <= m.start() <= 28] + [d for d in near if d <= 30]
        if not ends:                    # the last guide of an array, as long as the one before it, with a tRNA behind
            text = fr.text((edge - 160) % fr.n, (edge - 160) % fr.n + 160, -1) if minus else fr.text(edge, edge + 160, 1)
            before = {d - _size(g) for a, b in map(fr.ends, twelve) if 34 <= (d := ((a - fr.ends(g)[0]) if minus else (edge - b)) % fr.n) <= 60}
            ends = [k for k in before if 18 <= k <= 28 and any(_trna_starts(text[k + more:]) for more in range(11))]
        # a run of T inside it would end the transcript: what stands behind the last repeat of an array is no guide
        if ends and not _has_site(s[:min(ends)]) and not re.search("T{5}", s[:min(ends)]):
            size = min(ends)
            a, b = (edge - size, edge) if minus else (edge, edge + size)
            out.append(fr.feature(a, b, g.location.strand, "misc_RNA", f"guide: {s[:size]}",
                                  f"The {size} bases behind the Cas12a repeat, where the guide sits."))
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
        elif "Cas13" in slug_of(a):     # the repeat of Cas13 stands in front of its guide: the last one runs to the T run that ends the RNA
            minus = a.location.strand == -1
            edge = fr.ends(a)[0] if minus else fr.ends(a)[1]
            s = fr.text((edge - 45) % fr.n, (edge - 45) % fr.n + 45, -1) if minus else fr.text(edge, edge + 45, 1)
            if (m := re.search("T{5,}", s)) and 20 <= m.start() <= 32 and not _has_site(s[:m.start()]):
                size = m.start()
                out.append(fr.feature(*((edge - size, edge) if minus else (edge, edge + size)), a.location.strand, "misc_RNA", f"spacer: {s[:size]}",
                                      f"The {size} bases behind the last repeat, up to the T run where the RNA ends."))
    return out


def _trna_starts(s: str) -> bool:
    """A tRNA begins with the first base: its first seven bases pair with the seven behind its T loop."""
    return any(sum(x != y for x, y in zip(_rc(s[m.start() + 12:m.start() + 19]), s[:7])) <= 1 for m in re.finditer(r"(?=TTC[AG]A[ACGT]{2}C)", s[:95])
               if 50 <= m.start() <= 78 and len(s) >= m.start() + 19)


def _processed_guide(fr, g, whole: list):
    """The guide in front of a scaffold where the RNA is cut free by a tRNA or a hammerhead ribozyme."""
    minus = g.location.strand == -1
    s0, e0 = fr.ends(g)
    if not fr.circular and (s0 < 140 or e0 + 140 > fr.n):
        return None
    ahead = fr.text(e0 % fr.n, e0 % fr.n + 140, -1) if minus else fr.text((s0 - 140) % fr.n, (s0 - 140) % fr.n + 140, 1)
    size = 0
    if m := re.search(r"CTGA[TG]GAG[ACGT]{4,16}GAAAC[ACGT]{3,14}GTC([ACGT]{19,21})$", ahead):
        size = len(m[1])
    # any tRNA: its T loop, the stem behind it, and seven bases that pair with its first seven
    for m in re.finditer(r"(?=TTC[AG]A[ACGT]{2}C)", ahead):
        k = m.start() + 12
        stem = _rc(ahead[k:k + 7])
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


def unequal_itrs(rec, cards: dict) -> list[dict]:
    itr = [f for f in top_parts(rec) if _ITR.match(slug_of(f)) and not is_piece_of_part(f, cards)]
    short = [f for f in itr if slug_of(f) == "AAV2_vector_ITR_119bp"]
    if len(itr) != 2 or len(short) != 1 or {slug_of(f): _size(f) for f in itr} != {"AAV2_vector_ITR_119bp": 119, "AAV2_vector_ITR": 130}:
        return []
    s, e = bounds(short[0], len(rec.seq))
    return [{"kind": "design", "tone": "found", "minor": True, "slug": slug_of(short[0]), "score": 50, "start": s, "end": e,
             "title": "One ITR is 11 bp shorter than the other",
             "text": "It lacks 11 bases of the inner hairpin, a form that many AAV vectors carry."}]


def joined_att(rec, cards: dict) -> list[dict]:
    """A piece of attP that goes on as a piece of the attB of the same phage, or the reverse: what recombination
    between the two leaves."""
    fr, out = Frame(rec), []
    half = [(m[1], m[2], f) for f in top_parts(rec) if is_piece_of_part(f, cards) and (m := re.match(r"(?!Gateway)(.+)_att([PB])", slug_of(f)))]
    for phage, kind, f in half:
        for other, kind2, g in half:
            if phage != other or kind == kind2 or f.location.strand != g.location.strand:
                continue
            (a, b), (c, d) = fr.ends(f), fr.ends(g)
            if (c - a) % fr.n < (a - c) % fr.n and (c - a) % fr.n <= _size(f) + 2 and (d - b) % fr.n < fr.n // 2 and d != b:
                out.append({"kind": "design", "tone": "found", "minor": False, "slug": slug_of(f), "score": 72, "start": a + 1, "end": (d - 1) % fr.n + 1,
                            "title": f"A {phage.replace('_', ' ')} attL or attR site",
                            "text": "Half of it is attP and half is attB, as in the sites an integrase leaves behind."})
    return out


def tet_operators(rec, cards: dict) -> list[dict]:
    """Four Tet operators or more in a row, counted."""
    fr = Frame(rec)
    ops = sorted({fr.ends(f)[0]: f for f in rec.features if f.location is not None
                  and re.match(r"tetO[12]?(_\d+)?( |$)", str(f.qualifiers.get("label", [""])[0]))}.items())
    rows, row = [], []
    for at, f in ops:
        if row and at - row[-1][0] > 100:
            rows.append(row)
            row = []
        row.append((at, f))
    rows = [x for x in rows + [row] if len(x) >= 4]
    if not rows:
        return []
    s, e = rows[0][0][0] + 1, fr.ends(rows[0][-1][1])[1]
    if len(ops) > 28:                   # an array to mark a place on a chromosome: no promoter
        return []
    return [{"kind": "design", "tone": "found", "minor": False, "slug": "tetO2" if "tetO2" in cards else "", "score": 58, "start": s, "end": e,
             "title": f"A row of {len(rows[0])} Tet operators",
             "text": "The Tet operator is the binding site of TetR."}]


def _is_read(f, rec) -> bool:
    """The gene starts with ATG, or a frame that does runs into it without a stop codon: a
    ccdB behind an insert that broke its frame harms nobody."""
    n = len(rec.seq)
    minus = f.location.strand == -1
    s, e = bounds(f, n)
    ring = str(rec.seq + rec.seq).upper()
    first = ring[s - 1:s + 2] if not minus else _rc(ring[e - 3:e])
    if first in ("ATG", "GTG", "TTG"):
        return True
    before = ring[(s - 1) % n + n - 900:(s - 1) % n + n] if not minus else _rc(ring[e % n:e % n + 900])
    for i in range(len(before) - 3, -1, -3):
        if before[i:i + 3] in ("TAA", "TAG", "TGA"):
            return False
        if before[i:i + 3] == "ATG":
            return True
    return False


