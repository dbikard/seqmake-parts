"""What a plasmid was built to do, read from how its parts lie to each other: the
guide between a promoter and a guide scaffold, the site where a guide is cloned,
a cassette that Cre turns round, the piece an AAV or a lentivirus packages. Pure
functions over an annotated record, like the modules insights.py calls.

Every statement follows from the order and direction of parts that are whole on
the plasmid. Nothing here says that a design works.
"""
from __future__ import annotations

import re

from Bio.SeqFeature import SeqFeature, SimpleLocation

from seqmake.annotate.label_format import change_tokens

from record import _called, _cells, _join, _label, _names, _overlap, _size, bounds, is_piece_of_part, slug_of, top_parts
from facts import replicates

COMPUTED = "Read by this page from the parts on either side; not a catalog part."
# Enzymes that cut beside their site, used to clone guides without a trace.
_TYPE_IIS = {"BbsI": "GAAGAC", "BsaI": "GGTCTC", "BsmBI": "CGTCTC", "SapI": "GCTCTTC", "AarI": "CACCTGC", "BfuAI": "ACCTGC"}
_ITR = re.compile(r"^AAV2_(vector_)?ITR")
_LOX = re.compile(r"^((?:TATA)?lox|FRT)")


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
            if not near or not _has_site(fr.text(lo, hi, 1)):
                if own := _processed_guide(fr, g, whole):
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


def empty_sites(rec, found: list) -> list[dict]:
    """No guide or spacer is cloned yet: the cloning site is still there."""
    out = []
    seq = str(rec.seq).upper() + (str(rec.seq[:12]).upper() if rec.annotations.get("topology") == "circular" else "")
    # a scaffold of Cas9 beside another nuclease only: the guide that nuclease needs is another one
    if any(re.search(r"Cas1[23][a-z]*$", slug_of(g)) for g in top_parts(rec)) and not any(re.search(r"cas9", slug_of(g), re.I) for g in top_parts(rec)):
        found = [f for f in found if not str(f.qualifiers["label"][0]).startswith("guide cloning")]
    for f in found:
        m = re.match(r"(guide|spacer) cloning site \((.+)\)", f.qualifiers["label"][0])
        if m:
            s, e = bounds(f, len(rec.seq))
            # a site elsewhere cuts the vector as well
            more = []
            for enzyme in m[2].split(" and "):
                site = _TYPE_IIS.get(enzyme, "-")
                away = [k.start() + 1 for x in (site, _rc(site)) if site != "-" for k in re.finditer(f"(?={x})", seq) if not any(
                    bounds(g, len(rec.seq))[0] - 20 <= k.start() + 1 <= bounds(g, len(rec.seq))[1] + 20 for g in found if "cloning site" in str(g.qualifiers["label"][0]))]
                if away:
                    more.append(f" {enzyme} also cuts elsewhere on this plasmid (its site is at {_join([f'{x:,}' for x in sorted(away)[:4]])}{' and other places' if len(away) > 4 else ''}).")
            twins = [bounds(g, len(rec.seq))[0] for g in found if g is not f and str(g.qualifiers["label"][0]) == str(f.qualifiers["label"][0])]
            if twins:
                more.append(f" {m[2].replace(' and ', ' or ')} also opens the empty site at {_join([f'{x:,}' for x in sorted(twins)])}, so what lies between them comes out too.")
            out.append({"kind": "design", "tone": "found", "minor": False, "slug": "", "score": 80, "start": s, "end": e,
                        "title": f"No {m[1]} is cloned here yet",
                        "text": f"Cut with {m[2].replace(' and ', ' or ')} to take out these {_size(f):,} bp and put your {m[1]} in their place."
                                + (" " + x[1] if (x := re.search(r"(\w+ leaves the sticky ends .*)", str(f.qualifiers.get("note", [""])[0]))) else "") + "".join(more)})
    return out


def _coding_names(feats, fr, lo, hi, cards) -> list:
    """The coding parts of 90 bp or more that lie from lo to hi (clockwise, hi may pass n)."""
    out = []
    for f in feats:
        a, b = fr.ends(f)
        b += fr.n if b <= a else 0
        if any(lo <= a + d and b + d <= hi for d in (0, fr.n)) and _size(f) >= 90 \
                and (f.type == "CDS" or cards.get(slug_of(f), {}).get("coding")):
            out.append(f)
    return out


def switches(rec, cards: dict) -> list[dict]:
    """Two pairs of unlike lox sites, each pair head to head, around a coding sequence: Cre turns it round."""
    fr = Frame(rec)
    sites: dict[str, list] = {}
    parts = [f for f in rec.features if f.location is not None]
    for f in top_parts(rec):
        if _LOX.match(slug_of(f)) and not is_piece_of_part(f, cards):
            sites.setdefault(slug_of(f), []).append(f)
    pairs = [v for v in sites.values() if len(v) == 2 and v[0].location.strand != v[1].location.strand]
    out = []
    for i, v in enumerate(pairs):
        for w in pairs[i + 1:]:
            if slug_of(v[0])[:3] != slug_of(w[0])[:3]:
                continue
            # counted from the first site after the longest stretch without one, so the
            # answer does not depend on where the file starts
            four = sorted((*v, *w), key=lambda x: fr.ends(x)[0])
            if fr.circular:
                gap = [(fr.ends(four[k])[0] - fr.ends(four[k - 1])[1]) % fr.n for k in range(4)]
                k = gap.index(max(gap))
                four = four[k:] + four[:k]
            zero = fr.ends(four[0])[0]
            ends = [((s - zero) % fr.n + zero, (e - zero - 1) % fr.n + 1 + zero) for s, e in map(fr.ends, four)]
            # the sites alternate: A B ... A B, or the inner pair would only turn itself
            order = [slug_of(x) for x in four]
            if order[0] == order[1] or order[0] == order[3]:
                continue
            lo, hi = ends[1][1], ends[2][0]
            inside = [f for f in _coding_names(parts, fr, lo, hi, cards) if slug_of(f) or f.qualifiers.get("source") == ["fusion"]]
            if not inside:
                continue
            big = max(inside, key=_size)
            name = _names(cards.get(slug_of(big), {}), slug_of(big)) if slug_of(big) else _label(big)
            if slug_of(big) and _changed_much(big):
                name = f"a relative of {name}"
            # the other genes turned with it
            more = []
            for g in inside:
                nm = _called(g, cards) if slug_of(g) else _label(g)
                if g is not big and _size(g) >= 300 and g.location.strand == big.location.strand and _overlap(g, big) < 0.5 * min(_size(g), _size(big)) and nm not in (name, *more):
                    more.append(nm)
            # which way does the promoter in front of the switch point?
            before = [f for f in parts if f.type == "promoter" and slug_of(f) and _size(f) > 60
                      and 0 <= fr.gap(fr.ends(f)[1], ends[0][0]) <= 1500 and f.location.strand != -1]
            after = [f for f in parts if f.type == "promoter" and slug_of(f) and _size(f) > 60
                     and 0 <= fr.gap(ends[3][1], fr.ends(f)[0]) <= 1500 and f.location.strand == -1]
            drive = 1 if before and not after else -1 if after and not before else 0
            enzyme = "Cre" if "lox" in order[0] else "Flp"
            if not drive or not big.location.strand:
                continue
            off = big.location.strand != drive
            out.append({"kind": "design", "tone": "found", "minor": False, "slug": slug_of(big), "score": 90,
                        "start": ends[0][0] + 1, "end": (ends[3][1] - 1) % fr.n + 1,
                        "title": f"{enzyme} switches {name} {'on' if off else 'off'}",
                        "text": f"{name[0].upper() + name[1:] if name.startswith('a relative') else name} lies {'against' if off else 'along'} the direction of its promoter, between two unlike pairs of "
                                f"{'lox' if enzyme == 'Cre' else 'FRT'} sites that face each other. {enzyme} turns it round and locks it there "
                                f"(a {'DIO, or FLEX, ' if enzyme == 'Cre' else ''}switch)."
                                + (f" {_join(more[:3])} {'turns' if len(more) == 1 else 'turn'} with it." if more else "")})
    if len({slug_of(f)[:3] for v in pairs for f in v}) > 1:
        if not out:
            return []
        return [{**out[0], "title": "A switch for Cre and Flp", "text": "Sites for both recombinases stand here head to head: what is made depends on "
                 "which of these enzymes the cell has: one, the other or both."}]
    # a stop cassette of the other enzyme between the promoter and the switch: the gene needs both
    for v in sites.values() if out else ():
        other = {"lox": "Cre", "FRT": "Flp"}.get(slug_of(v[0]).removeprefix("TATA")[:3])
        mine = "Cre" if out[0]["title"].startswith("Cre") else "Flp"
        if len(v) != 2 or v[0].location.strand != v[1].location.strand or other in (None, mine):
            continue
        a, b = sorted((fr.ends(x) for x in v), key=lambda x: (x[0] - fr.ends(v[0])[0]) % fr.n)
        if (b[0] - a[1]) % fr.n > (a[0] - b[1]) % fr.n:
            a, b = b, a
        front, back = out[0]["start"] - 1, out[0]["end"]
        way = 1 if 0 <= (front - b[1]) % fr.n <= 1500 else -1 if 0 <= (a[0] - back) % fr.n <= 1500 else 0
        stops = [f for f in parts if way and f.location.strand == way and re.search(r"polyA|^SV40_PA", slug_of(f))
                 and (fr.ends(f)[0] - a[1]) % fr.n + _size(f) <= (b[0] - a[1]) % fr.n]
        if stops and " on" in out[0]["title"][-3:]:
            gene = out[0]["title"].removeprefix(f"{mine} switches ").removesuffix(" on")
            out[0] |= {"title": f"{gene[0].upper() + gene[1:] if gene.startswith('a relative') else gene} needs both Cre and Flp",
                       "text": out[0]["text"] + f" In front of it, two {slug_of(v[0])} sites in the same direction flank a stop made of poly(A) signals: {other} has to cut that out as well."}
    return out[:1]


def floxed(rec, cards: dict) -> list[dict]:
    """Two like lox or FRT sites in the same direction: the recombinase cuts out what lies between.
    With poly(A) signals there and a protein behind, that is a stop cassette."""
    fr = Frame(rec)
    whole = [f for f in top_parts(rec) if not is_piece_of_part(f, cards)]
    drawn = [f for f in rec.features if f.location is not None and f.location.strand is not None]
    sites: dict[str, list] = {}
    for f in top_parts(rec):
        if _LOX.match(slug_of(f)):
            sites.setdefault(slug_of(f), []).append(f)
    out = []
    for slug, pair in sites.items():
        if len(pair) != 2 or pair[0].location.strand != pair[1].location.strand or any(is_piece_of_part(f, cards) for f in pair):
            continue
        (a, b), (c, d) = sorted(map(fr.ends, pair))
        arcs = [(b, c, a, d)] + ([(d, a + fr.n, c, b)] if fr.circular else [])
        # the plasmid needs its origin: what is cut out is the side without it
        oris = [fr.ends(f)[0] for f in whole if f.type == "rep_origin" and re.match(r"pUC|ColE1|p15A|pBR322|pMB1|pSC101|R6K|CloDF13|RSF1030", slug_of(f))]
        free = [x for x in arcs if oris and not any((o - x[0]) % fr.n < x[1] - x[0] for o in oris)]
        if len(free) != 1:
            continue
        lo, hi, start, end = free[0]
        within = lambda f: any(lo <= fr.ends(f)[0] + k and fr.ends(f)[0] + k + _size(f) <= hi for k in (0, fr.n))
        name = str(cards.get(slug, {}).get("name") or slug)
        enzyme = "Cre" if "lox" in slug else "Flp"
        size = hi - lo
        inside = []
        for f in sorted(_coding_names(whole, fr, lo, hi, cards), key=lambda f: (fr.ends(f)[0] - lo) % fr.n):
            nm = _called(f, cards)
            if _size(f) >= 300 and nm not in inside:
                inside.append(nm)
        # a guide RNA goes too; a second copy of a gene, outside the sites, stays
        if any(within(f) and "scaffold" in slug_of(f) for f in whole) and len(inside) <= 2:
            inside.append("a guide RNA")
        stay = [x for x in inside if any(x == _called(f, cards) and not within(f) for f in whole)]
        told = None
        for way in (1, -1):
            stops = [f for f in whole if f.location.strand == way and re.search(r"polyA|^SV40_PA", slug_of(f)) and within(f)]
            if not stops or any(f.type == "promoter" and f.location.strand == way and within(f) for f in drawn):
                continue
            ahead = lambda f: fr.gap(end, fr.ends(f)[0]) if way == 1 else fr.gap(fr.ends(f)[1], start)
            behind = [(ahead(f), -_size(f), f) for f in drawn if f.location.strand == way and _size(f) >= 90 and 0 <= ahead(f) <= 400
                      and (f.type == "CDS" or cards.get(slug_of(f), {}).get("coding"))]
            before = lambda f: fr.gap(fr.ends(f)[1], start) if way == 1 else fr.gap(end, fr.ends(f)[0])
            driven = any(f.type == "promoter" and f.location.strand == way and _size(f) > 60 and 0 <= before(f) <= 1500 for f in drawn)
            if behind:
                g = min(behind, key=lambda x: x[:2])[2]
                gene = _called(g, cards) if slug_of(g) else _label(g)
                n = len(stops)
                told = (f"{enzyme} switches {gene} on" if driven else f"A stop cassette in front of {gene}", slug_of(g),
                        f"{'A poly(A) signal stands' if n == 1 else f'{n} poly(A) signals stand'} between two {name} sites, in front of {gene}. "
                        f"{enzyme} cuts out these {size:,} bp{f', with {_join(inside)}' if 0 < len(inside) <= 3 else ''}{f', and the promoter in front of them then reads on into {gene}' if driven else ''}.")
        if not told:
            what = _join(inside[:3]) if 0 < len(inside) <= 3 else f"{size:,} bp"
            told = (f"{enzyme} removes {what}" if 0 < len(inside) <= 3 else f"{enzyme} removes the {size:,} bp between two {name} sites", "", f"Two {name} sites in the same direction stand on either side of {what if inside and len(inside) <= 3 else 'this stretch'}. "
                    f"{enzyme} cuts out the {size:,} bp between them, and one {name} stays."
                    + (f" Another copy of {_join(stay)} lies outside the sites and stays too." if stay else ""))
        out.append({"kind": "design", "tone": "found", "minor": False, "slug": told[1], "score": 85, "start": start + 1, "end": (end - 1) % fr.n + 1,
                    "title": told[0], "text": told[2], "arc": (lo, hi)})
    # a site of one pair inside the other pair: one recombination excludes the other
    crossed = len(out) == 2 and any((out[1]["start"] - 1 + k > out[0]["arc"][0] and out[1]["start"] - 1 + k < out[0]["arc"][1])
                                    != (out[1]["end"] + k > out[0]["arc"][0] and out[1]["end"] + k < out[0]["arc"][1]) for k in (0, fr.n))
    for x in out:
        x.pop("arc")
        if crossed:
            x["text"] += " The two pairs of sites overlap, so recombination at one pair removes a site of the other."
    return out


def kind(rec, cards: dict, found=()) -> list[str]:
    """What sort of vector it is, in short sentences."""
    fr = Frame(rec)
    whole = [f for f in top_parts(rec) if not is_piece_of_part(f, cards)]
    by = lambda rx: [f for f in whole if re.search(rx, slug_of(f))]
    out = []
    itr = by(_ITR.pattern)
    if len(itr) == 2:
        # the packaged side is the one without the bacterial origin
        (a, b), (c, d) = (fr.ends(f) for f in itr)
        ori = [fr.ends(f)[0] for f in whole if f.type == "rep_origin" and re.match(r"pUC|ColE1|p15A", slug_of(f))]
        arcs = [(s, (e - s) % fr.n) for s, e in ((a, d), (c, b)) if fr.circular or e > s]
        clear = [size for s, size in arcs if ori and not any((o - s) % fr.n < size for o in ori)]
        out.append(f"An AAV vector: {clear[0]:,} bp from ITR to ITR." if len(clear) == 1 else "An AAV vector.")
    else:                               # one of them cut, or without an arm as in self-complementary vectors
        spots = []
        for f in top_parts(rec):
            if _ITR.match(slug_of(f)) and _size(f) >= 90 and not any(_overlap(f, g) > 0 for g in spots):
                spots.append(f)
        if len(spots) == 2 and not by(r"^AAV\d*_(Rep78|cap)$"):
            out.append("An AAV vector.")
    ltr, psi = by(r"^HIV-1_.*(LTR|R-U5)"), by(r"^HIV-1_psi")
    if len(ltr) >= 2 and psi and by(r"^HIV-1_gag$") and by(r"^HIV-1_pol$"):
        out.append("An HIV-1 provirus: both LTRs, the packaging signal, gag and pol are all here.")
    elif len(ltr) >= 2 and psi and not any(re.match(r"HIV-1_(pol|gag)$", slug_of(f)) and _size(f) >= 900 for f in top_parts(rec)):
        sin = any("SIN" in slug_of(f) for f in ltr)
        out.append(f"A lentiviral transfer vector{', self-inactivating (SIN)' if sin else ''}.")
    elif psi and by(r"^HIV-1_RRE") and by(r"^HIV-1_cPPT") and any(re.match(r"HIV-1_.*LTR", slug_of(f)) for f in top_parts(rec)) \
            and not any(re.match(r"HIV-1_(pol|gag)$", slug_of(f)) and _size(f) >= 900 for f in top_parts(rec)):
        out.append("A lentiviral transfer vector.")
    # the first LTR of many retroviral vectors is cut short or a hybrid
    elif len(ends := {fr.ends(f): _size(f) for f in top_parts(rec) if re.search(r"^(MSCV|MoMLV|MoMuLV).*LTR", slug_of(f)) and _size(f) >= 150}) >= 2 and max(ends.values()) >= 250 \
            and by(r"^(MESV|MoMLV|MoMuSV)_psi"):
        out.append("A retroviral transfer vector.")
    if by(r"^HIV-1_gag$") and by(r"^HIV-1_pol$") and not (len(ltr) >= 2 and psi):
        out.append("A lentiviral packaging plasmid: it makes HIV-1 Gag and Pol.")
    if by(r"^MoMLV_gag$") and by(r"^MoMLV_pol$"):
        out.append("A retroviral packaging plasmid: it makes MoMLV Gag and Pol.")
    if by(r"^AAV\d*_Rep78$") and by(r"^AAV\d+_cap$") and not itr:
        out.append("An AAV packaging plasmid: it carries rep and cap.")
    if len(by(r"^Ad5_ITR")) == 2 and by(r"^Ad5_psi"):
        out.append("An adenoviral vector: it carries both ITRs and the packaging signal of adenovirus 5.")
    if by(r"^T-DNA_left") and by(r"^T-DNA_right"):
        out.append("A binary vector for Agrobacterium: it carries both T-DNA borders.")
    # between the sites of a destination vector stands what kills or marks a cell that took no insert
    r1, r2 = by(r"^Gateway_attR1"), by(r"^Gateway_attR2")
    if r1 and r2 and any(fr.gap(fr.ends(a)[1], fr.ends(x)[0]) + _size(x) <= fr.gap(fr.ends(a)[1], fr.ends(b)[0])
                         for a, b in ((r1[0], r2[0]), (r2[0], r1[0])) for x in by(r"^(ccdB|cat|CmR|catA1)") if fr.gap(fr.ends(a)[1], fr.ends(b)[0]) < 5000):
        out.append("A Gateway destination vector.")
    # the sites of the MultiSite systems, with the cassette that cells without an insert die of
    elif len(set(map(slug_of, by(r"^Gateway_attR[1-5]")))) == 2 and by(r"^ccdB") and not (r1 and r2):
        out.append("A Gateway destination vector.")
    elif not (by(r"^T-DNA_left") and by(r"^T-DNA_right")) and not any("viral" in x for x in out) and (len(by(r"^Gateway_attL[1-5]")) == 2 or any(by(a) and by(b) for a, b in (
            (r"^Gateway_attL4", r"^Gateway_attR1"), (r"^Gateway_attR2", r"^Gateway_attL3")))):
        out.append("A Gateway entry plasmid: what lies between its att sites moves into a destination vector.")
    if by(r"^polyhedrin_promoter"):
        if by(r"^Tn7L") and by(r"^Tn7R"):
            out.append("A baculovirus donor plasmid: its insert moves into a bacmid between the Tn7 ends.")
        elif any(re.search(r"^baculovirus_lef2", slug_of(f)) for f in whole):
            out.append("A baculovirus transfer vector.")
    # two T7 promoters that face each other, with nothing but an insert or other phage promoters between them
    facing = ""
    for p in by(r"^(T7lac|PT7(_AGG)?)$"):
        for q in by(r"^(T7lac|PT7(_AGG)?)$"):
            if p.location.strand == 1 and q.location.strand == -1 and 100 <= (gap := fr.gap(fr.ends(p)[1], fr.ends(q)[0])) <= 4000 and not any(
                    g is not p and g is not q and _size(g) >= 30 and fr.gap(fr.ends(p)[1], fr.ends(g)[0]) < gap for g in whole):
                facing = f"Two T7 promoters face each other, {gap:,} bp apart: T7 RNA polymerase reads what lies between them on both strands, and the two RNAs can pair, as for RNA interference."
    if facing:
        out.append(facing)
    elif not by(r"^(Ptac|Ptrc|ParaBAD|PrhaBAD|PLtet|PR$|PL$|[hm]?U6|H1_)") and by(r"^T7_terminator") and by(r"^(T7lac|PT7)$") and by(r"^(T7lac|T7_g10_leader.*)$") and not t7_blocked(rec, cards):
        out.append("A T7 expression vector.")
    else:                               # a T7 promoter that reads to a T7 terminator, over something and past no other promoter
        for p in by(r"^(T7lac|PT7)$"):
            for t in by(r"^T7_terminator"):
                gap = fr.gap(fr.ends(p)[1], fr.ends(t)[0]) if p.location.strand == 1 else fr.gap(fr.ends(t)[1], fr.ends(p)[0])
                if p.location.strand == t.location.strand and 150 <= gap <= 9000 and not any(
                        cards.get(slug_of(g), {}).get("feature_type") in ("promoter", "rep_origin", "terminator") and g is not p and g is not t and _size(g) >= 19 and g.location.strand == p.location.strand
                        and (fr.gap(fr.ends(p)[1], fr.ends(g)[0]) if p.location.strand == 1 else fr.gap(fr.ends(g)[1], fr.ends(p)[0])) < gap for g in whole):
                    cassettes_t7 = "It has a T7 cassette: T7 RNA polymerase reads what lies between its promoter and the T7 terminator."
                    if cassettes_t7 not in out:
                        out.append(cassettes_t7)
    for left, right, name in ((r"^piggyBac_left", r"^piggyBac_right", "piggyBac"), (r"^Tol2_left", r"^Tol2_right", "Tol2"), (r"^Tol1_left", r"^Tol1_right", "Tol1"),
                              (r"^SB_left_ITR", r"^SB_right_ITR", "Sleeping Beauty")):
        if by(left) and by(right):
            out.append(f"A {name} transposon vector: it carries both transposon ends.")
    ends5, tnp = by(r"^Tn5_(mosaic|inside|outside)_end"), by(r"^Tn5_transposase")
    if len(ends5) == 2 and tnp and ends5[0].location.strand != ends5[1].location.strand and by(r"^R6K"):
        out.append("A mini-Tn5 delivery plasmid: the transposase moves what lies between the two transposon ends into the genome.")
    arms = {slug_of(f) for f in top_parts(rec) if slug_of(f).startswith("baculovirus_") and _size(f) >= 400}     # one arm is often shorter
    if len(arms) >= 2 and by(r"_ori|ColE1|p15A"):
        out.append("It carries both arms of a baculovirus transfer vector: in insect cells, what lies between them can go into the viral genome.")
    if by(r"^AAVS1_left") and by(r"^AAVS1_right"):
        out.append("A donor for the human AAVS1 site: it carries both homology arms.")
    if by(r"^amyE_front") and by(r"^amyE_back"):
        out.append("It carries both homology arms of amyE: in Bacillus subtilis, what lies between them can go into the chromosome at that gene.")
    if {"L5_attP", "L5_integrase"} <= {slug_of(f) for f in whole}:
        out.append("An integrating vector for mycobacteria: it carries the attachment site and the integrase of phage L5.")
    if editor := _editor(rec, whole):
        out.append(editor)
    if told := _crispr(whole, found, bool(editor)):
        out.append(told)
    if not out and (told := _golden_gate_part(fr, whole)):
        out.append(told)
    # What a cassette is made for can be read; what the whole plasmid is for cannot: every cassette is named
    if not any(x.startswith(("A ", "An ")) and not re.search("CRISPR|editor", x) for x in out):
        cassettes = []
        if name := _expresses(rec, whole, cards):
            tet = name == "CMV promoter" and any(re.match(r"CMV", slug_of(f)) and not re.match(r"CMV_enh", slug_of(f)) and any(
                (g := fr.between(f, o)) and g[1] - g[0] <= 60 for o in whole if slug_of(o) in ("tetO2", "tetO")) for f in whole)
            cassettes.append(f"mammalian cells ({name}{' with Tet operators behind it' if tet else ''})")
        if any(re.match("CEN|2micron|2u|two_micron", slug_of(f)) for f in whole) \
                and (name := _expresses(rec, whole, cards, "yeast", r"^(CYC1|ADH\d|TDH\d|PGK1|ENO\d|TPI1|TEF1|HXT7|ACT1|SUP4)\w*terminator")):
            cassettes.append(f"yeast ({name})")
        if name := _expresses(rec, whole, cards, "plants", r"^(NOS|OCS|MAS|HSP18_2|rbcS-\w+|gene_7)_terminator|^CaMV_(poly|PA|35S_(term|poly))"):
            cassettes.append(f"plants ({name})")
        if name := _expresses(rec, whole, cards, "insect"):
            cassettes.append(f"insect cells ({name})")
        if name := _expresses_in_coli(rec, whole, cards):
            # an origin of other bacteria says that E. coli may be only the workshop
            wide = any(cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" and "bacteria" in cards[slug_of(f)].get("hosts", []) for f in whole)
            cassettes.append(f"{'bacteria' if wide else 'E. coli'} ({name})")
        if cassettes:
            out.append(f"It has an expression cassette for {_join(cassettes)}.")
    # with a baculovirus promoter the Tn7 ends serve the bacmid
    if by(r"^Tn7L$") and not by(r"^(polyhedrin|p10)_promoter") and any(re.match(r"Tn7R", slug_of(f)) and _size(f) >= 80 for f in top_parts(rec)):
        out.append("It carries both ends of transposon Tn7, which move what lies between them into an attTn7 site.")
    if by(r"^SacB$") and any(cards.get(slug_of(f), {}).get("marker") and "bacteria" in _cells(cards[slug_of(f)]) for f in whole):
        out.append("It carries SacB beside a resistance gene: on sucrose, the bacteria that lost it survive.")
    glows = {"FLuc": "firefly luciferase", "luc_plus": "firefly luciferase", "Rluc": "Renilla luciferase", "hRluc": "Renilla luciferase", "Nluc": "NanoLuc", "GUS": "GUS", "GUSPlus": "GUS", "SEAP": "SEAP"}
    if not out and (seen := list(dict.fromkeys(glows[slug_of(f)] for f in whole if slug_of(f) in glows))):
        out.append(f"It carries {'a reporter gene' if len(seen) == 1 else 'reporter genes'}: {_join(seen)}.")
    return out


# the overhangs of the MoClo, GreenGate and yeast toolkit standards; the two ends of a part follow one of them
_OVERHANGS = ({"GGAG", "TGAC", "TCCC", "TACT", "CCAT", "AATG", "AGCC", "TTCG", "GCTT", "GGTA", "CGCT"},
              {"ACCT", "AACA", "GGCT", "TCAG", "CTGC", "ACTA", "GTAT"},
              {"CCCT", "AACG", "TATG", "ATCC", "GCTG", "TACA", "GAGT", "CCGA"})


def _golden_gate_part(fr, whole: list) -> str:
    """Two sites of one enzyme in the whole plasmid that face each other, cut out a stretch
    without the origin and leave two different overhangs of a cloning standard."""
    if not fr.circular:
        return ""
    ring = fr.seq + fr.seq[:40]
    ori = [fr.ends(f)[0] for f in whole if f.type == "rep_origin"]
    held = [bounds(f, fr.n)[0] - 1 for f in whole if re.match("ccdB|lacZ|sacB|cat|CmR", slug_of(f))]
    # the enzyme that opens an empty vector: its sites lie inside what it cuts out, and leave with it
    for name, site, skip, over in (("BsaI", "GGTCTC", 1, 4), ("BsmBI", "CGTCTC", 1, 4), ("BbsI", "GAAGAC", 2, 4), ("SapI", "GCTCTTC", 1, 3)):
        fwd = [m.start() for m in re.finditer(site, ring) if m.start() < fr.n]
        rev = [m.start() for m in re.finditer(_rc(site), ring) if m.start() < fr.n]
        if len(fwd) != 1 or len(rev) != 1:
            continue
        a, b = (rev[0] - skip - over) % fr.n, (fwd[0] + len(site) + skip) % fr.n        # first bases of the left and the right overhang
        size = (b - a) % fr.n
        left, right = fr.text(a, a + over, 1), fr.text(b, b + over, 1)
        if 40 <= size <= 6000 and left != right and ori and not any((o - a) % fr.n < size for o in ori) and any((h - a) % fr.n < size for h in held):
            known = {left, right} == {"ATG", "GGT"} if over == 3 else any({left, right} <= w for w in _OVERHANGS)
            return f"An empty {'Golden Gate' if known else 'cloning'} vector: {name} cuts out {size + over:,} bp, its own sites with them, and leaves the overhangs {left} and {right}."
    for name, site, skip in (("BsaI", "GGTCTC", 1), ("BsmBI", "CGTCTC", 1), ("BbsI", "GAAGAC", 2)):
        fwd = [m.start() for m in re.finditer(site, ring) if m.start() < fr.n]
        rev = [m.start() for m in re.finditer(_rc(site), ring) if m.start() < fr.n]
        if len(fwd) != 1 or len(rev) != 1:
            continue
        a = fwd[0] + 6 + skip               # the first base of the left overhang
        b = rev[0] - skip - 4               # the first base of the right one
        size = (b - a) % fr.n
        left, right = fr.text(a, a + 4, 1), fr.text(b, b + 4, 1)
        if 10 <= size <= 6000 and left != right and any({left, right} <= x for x in _OVERHANGS) and ori and not any((o - a) % fr.n < size for o in ori):
            if any((h - a) % fr.n < size for h in held):       # it releases what is cloned here later: which enzyme opens the vector is not known
                continue
            return f"A Golden Gate part: {name} cuts out {size + 4:,} bp with the overhangs {left} and {right}."
    return ""


_NUCLEASE = re.compile(r"^(d|n)?(Sp|Sa|St1|St3|Nme|As|Fn|Lb|En|Lwa?|Rfx|Psp)?(Cas9|cas9|Cas12a|Cas13[a-z]*|CasRx|Cpf1)(?!_direct)")


def _changed_much(f) -> bool:
    """Three changes or more in the label: it may be a relative of the part it is named after."""
    lab = str(f.qualifiers["label"][0])
    m = re.search(r"\[(\d+) (?:changes|mutations)\]", lab)
    return (int(m[1]) if m else sum(map(len, change_tokens(re.sub(r"_\d+$", "", lab))[1:]))) >= 3


_EDITORS = (("adenine base editor", r"TadA"), ("cytosine base editor", r"rAPOBEC1$|AID$|pmCDA1$"), ("prime editor", r"M-MLV_RT"),
            ("CRISPR silencing plasmid", r"KRAB"), ("CRISPR activation plasmid", r"VP64|Rta_AD"))


def _editor(rec, whole: list) -> str:
    """What a Cas protein is fused to, read in one frame, says what the plasmid is for."""
    n = len(rec.seq)
    name = lambda f: re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]).split(" [")[0]).replace("cas9", "SpCas9")
    for cas in whole:
        if not re.match(r"n?cas9$|nCas9|dCas9|cas9|[dn]?SaCas9|St[13]Cas9|.*Cas12a$", slug_of(cas)) or _size(cas) < 2500:
            continue
        st = cas.location.strand
        text = str(rec.seq if st == 1 else rec.seq.reverse_complement()).upper() * 2
        first = lambda f: (bounds(f, n)[0] - 1) if st == 1 else n - bounds(f, n)[1]

        def one_frame(f):
            """Read in one frame with the Cas protein, no stop codon on the way."""
            for a, b in ((f, cas), (cas, f)):
                way = (first(b) - first(a)) % n
                if way < 9000 and way % 3 == 0 and not {text[k:k + 3] for k in range(first(a), first(a) + way, 3)} & {"TAA", "TAG", "TGA"}:
                    return True
            return False
        mates = [f for f in whole if f is not cas and f.location.strand == st and one_frame(f)]
        cut = name(cas)
        # behind a 2A peptide or a stop codon it is another protein
        apart = [bounds(f, n)[0] for f in whole if re.match(r"[PTEF]2A", slug_of(f)) and f.location.strand == cas.location.strand]
        c0 = bounds(cas, n)[0]
        joined = lambda f: not any(min(bounds(f, n)[0], c0) < x < max(bounds(f, n)[0], c0) for x in apart)
        for what, slugs in _EDITORS:
            fused = [f for f in mates if re.match(slugs, slug_of(f)) and joined(f)]
            dead = "dCas9" in slug_of(cas) or "dCas9" in cut or "dSaCas9" in slug_of(cas) or "H840A" in cut and "D10A" in cut
            if fused and (dead or "CRISPR" not in what):
                # TadA variants that edit cytosine: a changed TadA, or one that comes with an inhibitor of uracil repair
                if what.startswith("adenine") and (any("[" in str(f.qualifiers["label"][0]) for f in fused) or any(slug_of(f) == "UGI" for f in whole)):
                    what = "base editor"
                kin = lambda f: "a relative of " if re.search(r"\[(another form|a relative)\]", str(f.qualifiers["label"][0])) or f.qualifiers.get("like") else "a changed " if _changed_much(f) else ""
                names = list(dict.fromkeys(kin(f) + name(f) for f in fused))
                cut = ("a changed " if _changed_much(cas) else "") + cut
                return f"{'An' if what[0] in 'aeiou' else 'A'} {what}: {' and '.join(names)} fused to {cut}."
    return ""


def _count(k: int, one: str, more: str) -> str:
    return one if k == 1 else f"{ {2: 'two', 3: 'three', 4: 'four'}.get(k, k)} {more}"


def t7_blocked(rec, cards: dict) -> bool:
    """Another promoter of 150 bases or more, on the same strand, stands between each T7 promoter and its terminator, or
    only genes read the other way do: the T7 promoter is a leftover."""
    fr = Frame(rec)
    whole = [f for f in top_parts(rec) if not is_piece_of_part(f, cards)]
    t7 = [f for f in whole if re.match(r"(T7lac|PT7(_AGG)?)$", slug_of(f))]
    ends = [f for f in whole if slug_of(f).startswith("T7_terminator")]
    pairs = [(p, t) for p in t7 for t in ends if p.location.strand == t.location.strand and (sp := fr.between(p, t)) and sp[1] - sp[0] < 0.9 * fr.n]
    others = [g for g in whole if cards.get(slug_of(g), {}).get("feature_type") == "promoter" and _size(g) >= 150]
    genes = [g for g in whole if cards.get(slug_of(g), {}).get("coding") and _size(g) >= 300]
    # all the genes up to the terminator are read the other way
    away = lambda p, t: (side := {g.location.strand for g in genes if (a := fr.between(p, g)) and a[1] - a[0] < fr.between(p, t)[1] - fr.between(p, t)[0]}) and p.location.strand not in side
    return bool(pairs) and all(away(p, t) or any(g.location.strand == p.location.strand and (a := fr.between(p, g)) and (b := fr.between(p, t)) and a[1] - a[0] < b[1] - b[0]
                                   for g in others) for p, t in pairs)


def _crispr(whole: list, found, also: bool = False) -> str:
    """The nuclease and the guide that are here, or the empty place for one."""
    names = list(dict.fromkeys(re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]).split(" [")[0]) for f in whole
                               if _NUCLEASE.match(slug_of(f)) and not re.search("scaffold|repeat", slug_of(f))))
    names = ["SpCas9" if x == "cas9" else x for x in names]
    labels = [str(f.qualifiers["label"][0]) for f in found]
    n = sum(x.startswith(("guide: ", "guide within")) for x in labels)
    # a scaffold more, with neither a guide nor an empty place read in front of it: the number is a minimum
    more = n and n + sum(x.startswith("guide cloning") for x in labels) < sum(bool(re.search("sgRNA_scaffold", slug_of(f))) for f in whole)
    count = ("at least " if more else "") + {1: "a guide RNA", 2: "two guide RNAs", 3: "three guide RNAs", 4: "four guide RNAs"}.get(n, f"{n} guide RNAs")
    spacers, places, slots = (sum(x.startswith(k) and not (k == "spacer: " and re.search("GGTCTC|GAGACC|GAAGAC|GTCTTC", x)) for x in labels) for k in ("spacer: ", "guide cloning", "spacer cloning"))
    here = [w for w, is_it in ((count, n),
                               ("a guide RNA" if spacers == 1 and sum("Cas13" in slug_of(f) and "repeat" in slug_of(f) for f in whole) == 1 else
                                _count(spacers, "a spacer in a CRISPR array", "spacers in a CRISPR array"), spacers),
                               (_count(places, "an empty cloning site for a guide RNA", "empty cloning sites for guide RNAs"), places),
                               (_count(slots, "an empty cloning site for a spacer", "empty cloning sites for spacers"), slots)) if is_it]
    if not here and names and any(re.search("sgRNA_scaffold", slug_of(f)) for f in whole):
        # the scaffold of SpCas9 does not serve SaCas9
        lone = all("SaCas9" in x for x in names) and all(slug_of(f).startswith("sgRNA_scaffold") for f in whole if re.search("sgRNA_scaffold", slug_of(f)))
        here = ["the guide RNA scaffold of SpCas9, which SaCas9 does not use" if lone else "a guide RNA scaffold"]
    if not here:
        return ""
    if also:                            # what the nuclease is fused to is told already
        return f"It also carries {_join(here)}." if here != ["a guide RNA scaffold"] else ""
    return f"A CRISPR plasmid: it carries {', '.join(names + here[:-1]) + ' and ' + here[-1] if names or here[:-1] else here[-1]}."


_COLI = {"Ptac": "lacI", "Ptrc": "lacI", "PT5_lacO": "lacI", "ParaBAD": "araC", "PrhaBAD": "rhaS", "PprpB": "prpR"}


def _expresses_in_coli(rec, whole: list, cards: dict) -> str:
    """A strong regulated promoter with its regulator on the plasmid, reading into a protein."""
    n, here = len(rec.seq), {slug_of(f) for f in whole}
    for p in whole:
        # E. coli brings its own AraC and RhaS; the lac repressor of the cell does not suffice for the strong promoters
        if _COLI.get(slug_of(p), "?") not in here and slug_of(p) not in ("ParaBAD", "PrhaBAD"):
            continue
        minus, (s, e) = p.location.strand == -1, bounds(p, n)
        common = {"ParaBAD": "araBAD", "PrhaBAD": "rhaBAD", "PT5_lacO": "T5/lacO"}.get(slug_of(p), str(cards[slug_of(p)].get("name")).lstrip("P"))
        # an insert no part explains fills the place behind the promoter
        if min(((s - bounds(f, n)[1] if minus else bounds(f, n)[0] - e) - 1) % n for f in whole if f is not p) >= 300:
            return f"{common} promoter"
        for f in whole:
            a, b = bounds(f, n)
            if cards.get(slug_of(f), {}).get("mcs") and ((s - b if minus else a - e) - 1) % n <= 120:
                return f"{common} promoter"             # an empty vector
            if f.location.strand == p.location.strand and cards.get(slug_of(f), {}).get("coding") and not cards.get(slug_of(f), {}).get("marker") \
                    and ((s - b if minus else a - e) - 1) % n <= 280 and slug_of(f) not in ("lacI", "araC", "rhaS", "rhaR", "prpR"):
                return f"{common} promoter"
    return ""


_POL3 = re.compile(r"^[A-Za-z]{0,2}U6|zebrafish_U6|7SK|^H1_|^minP|^mCMV|minimal")


def _expresses(rec, whole: list, cards: dict, host: str = "mammalian", end: str = r"polyA|^SV40_PA") -> str:
    """The promoter of that host that reads through something other than a marker to a polyA
    signal (yeast: a terminator), with no other promoter in between. Its name, or nothing."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    # most of a terminator is enough to say where the transcript ends
    whole = whole + [f for f in top_parts(rec) if f not in whole and re.search(end, slug_of(f)) and _size(f) >= 150]
    kind_of = lambda f: cards.get(slug_of(f), {}).get("feature_type")
    names, seen, empty = [], [], False
    bacterial = lambda f: kind_of(f) == "rep_origin" and re.match("pUC|ColE1|p15A|pSC101", slug_of(f))
    for p in whole:
        c = cards.get(slug_of(p), {})
        if slug_of(p).startswith("3xP3"):     # it lights up the eyes of transgenic insects: a marker, whatever is behind it
            continue
        if kind_of(p) != "promoter" or not {host, "s_cerevisiae" if host == "yeast" else host} & set(c.get("hosts", [])) or _POL3.search(slug_of(p)):
            continue
        strand, (s, e) = p.location.strand, bounds(p, n)

        def ahead(f):
            a, b = bounds(f, n)
            d = a - 1 - e if strand == 1 else s - 1 - b
            return d % n if circular else d
        # the SV40 signal ends transcripts from either side
        way = sorted((d, i) for i, f in enumerate(whole) if f is not p and (f.location.strand == strand or re.match("SV40_(poly|PA)", slug_of(f)) or bacterial(f)) and 0 <= (d := ahead(f)) <= 9000)
        between = []
        for d, i in way:
            f = whole[i]
            if bacterial(f):            # past the origin of the backbone it is another cassette
                break
            if re.search(end, slug_of(f)):
                if d > 150 and not any(cards.get(slug_of(g), {}).get("marker") or cards.get(slug_of(g), {}).get("lacks")
                                       or slug_of(g) == "DTA" for g in between):
                    if any(_overlap(p, g) > 0.5 * min(_size(p), _size(g)) for g in seen):
                        break           # the same promoter under two names
                    seen.append(p)
                    name = re.sub(r"^P(?=SV40)", "", re.sub(r" \([^()]*\)$", "", str(c.get("name"))))
                    names.append(name if "promoter" in name.lower() else f"{name} promoter")
                elif d <= 150 and host == "yeast":
                    empty = True        # a cassette still waiting for its gene: which promoter matters is not ours to say
                break
            if kind_of(f) == "promoter" and not re.match(r"T7|PT7|SP6|PT3", slug_of(f)) and not _bacterial(cards.get(slug_of(f), {})):
                break
            between.append(f)
    names = sorted(dict.fromkeys(names))
    return "" if not names or empty else names[0] if len(names) == 1 else _join([re.sub(" promoter$", "", x) for x in names]) + " promoters"


def _bacterial(card: dict) -> bool:
    """A part that works in bacteria only, so not a promoter of a yeast or animal cassette."""
    return bool(card.get("hosts")) and set(card["hosts"]) <= {"e_coli", "bacteria"}


def unequal_itrs(rec, cards: dict) -> list[dict]:
    itr = [f for f in top_parts(rec) if _ITR.match(slug_of(f)) and not is_piece_of_part(f, cards)]
    short = [f for f in itr if slug_of(f) == "AAV2_vector_ITR_119bp"]
    if len(itr) != 2 or len(short) != 1 or {slug_of(f): _size(f) for f in itr} != {"AAV2_vector_ITR_119bp": 119, "AAV2_vector_ITR": 130}:
        return []
    s, e = bounds(short[0], len(rec.seq))
    return [{"kind": "design", "tone": "found", "minor": True, "slug": slug_of(short[0]), "score": 50, "start": s, "end": e,
             "title": "One ITR is 11 bp shorter than the other",
             "text": "It lacks 11 bases of the inner hairpin, a form that many AAV vectors carry."}]


def tet_promoters(rec, cards: dict) -> list[dict]:
    """A promoter behind six or more Tet operators does nothing without the activator: say so,
    and whether the activator is on the plasmid."""
    fr = Frame(rec)
    ops = sorted({fr.ends(f)[0]: f for f in rec.features if f.location is not None
                  and re.match(r"tetO[12]?(_\d+)?( |$)", str(f.qualifiers.get("label", [""])[0]))}.items())
    rows, row = [], []
    for at, f in ops:
        if row and at - row[-1][0] > 60:
            rows.append(row)
            row = []
        row.append((at, f))
    rows = [x for x in rows + [row] if len(x) >= 4]
    if not rows:
        return []
    makers = [c.get("name", s) for s, c in cards.items() if s in {slug_of(f) for f in top_parts(rec) if not is_piece_of_part(f, cards) or _size(f) >= 0.85 * (cards.get(slug_of(f), {}).get("bp") or 1)}
              and re.match(r"(tTA|rtTA|TetOn)", s)]
    s, e = rows[0][0][0] + 1, fr.ends(rows[0][-1][1])[1]
    if len(rows[0]) > 14:               # an array to mark a place on a chromosome: no promoter
        return []
    return [{"kind": "design", "tone": "found", "minor": False, "slug": "tetO2" if "tetO2" in cards else "", "score": 58, "start": s, "end": e,
             "title": "A Tet promoter: " + (f"{makers[0]}, the activator it needs, is here too" if makers else "it needs an activator that is not on this plasmid"),
             "text": f"{len(rows[0])} Tet operators stand in a row here. A gene read from them is made where the activator tTA or rtTA is present: tTA works without "
                     "tetracycline or doxycycline, rtTA with it.",
             "source": "PMID 1319065, PMID 7792603", "url": "https://pubmed.ncbi.nlm.nih.gov/7792603/"}]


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


def _cut_from_lacz(f, rec) -> bool:
    """A ccdB without a start codon of its own is read from lacZ alpha: with nothing of lac close in front, an insert has parted them."""
    n, minus = len(rec.seq), f.location.strand == -1
    if str(f.extract(rec.seq)[:3]).upper() == "ATG":
        return False
    s, e = bounds(f, n)
    return not any(re.match("Plac|lacZ|lacO|Ptac|Ptrc|PT7|PT5|lac_", slug_of(p)) and p.location.strand in (None, 0, f.location.strand)
                   and ((bounds(p, n)[0] - e if minus else s - bounds(p, n)[1]) - 1) % n <= 600 for p in rec.features if p.location is not None and not p.qualifiers.get("recoded"))


def needs(rec, cards: dict) -> list[dict]:
    """What a replicon asks of the strain or the incubator, from the parts' sourced notes."""
    out, n = [], len(rec.seq)
    # an origin that keeps the plasmid in any E. coli strain
    plain = any(re.match(r"pUC_ori|ColE1|p15A|pSC101|CloDF13|RSF_ori", slug_of(f)) for f in top_parts(rec)
                if not is_piece_of_part(f, cards)) \
        or any(need <= {slug_of(f) for f in top_parts(rec) if not is_piece_of_part(f, cards)}
               for need in ({"pBBR1_oriV", "pBBR1_Rep"}, {"ori2", "repE"}, {"RK2_oriV", "trfA"})) \
        or {"RSF1010_oriV", "RSF1010_RepA", "RSF1010_RepB", "RepC_RSF1010"} <= {slug_of(f) for f in top_parts(rec) if not is_piece_of_part(f, cards)}
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if not replicates(f, cards):
            continue
        for need in c.get("needs", []):
            label = str(f.qualifiers["label"][0])
            if any(slug_of(g) in need.get("unless", ()) and not is_piece_of_part(g, cards) for g in top_parts(rec)):
                continue
            if slug_of(f) == "ccdB" and (not _is_read(f, rec) or _cut_from_lacz(f, rec) or any(
                    re.match("ParaBAD|PrhaBAD|PtetA?$|Ptet", slug_of(p)) and p.location.strand == f.location.strand
                    and ((bounds(f, n)[0] - bounds(p, n)[1] if f.location.strand == 1 else bounds(p, n)[0] - bounds(f, n)[1]) - 1) % n <= 200
                    for p in top_parts(rec))):
                continue                # silent until induced: a counterselection marker
            if need.get("sole_origin") and plain or slug_of(f) == "T7_terminator" and t7_blocked(rec, cards):
                continue
            if need.get("with") and not any(slug_of(g) in need["with"] and not is_piece_of_part(g, cards) for g in top_parts(rec)):
                continue
            if need.get("and") and not any(slug_of(g) in need["and"] for g in top_parts(rec)):
                continue
            if need.get("with_change") and need["with_change"] not in label:
                continue
            s, e = bounds(f, n)
            out.append({"kind": "need", "tone": "found" if need.get("minor") or need.get("told") else "check", "minor": bool(need.get("minor")), "slug": slug_of(f), "score": 45 if need.get("minor") else 80 if need.get("told") else 97, "start": s, "end": e,
                        "title": need["title"], "text": need["text"], "source": need["source"], "url": need["url"]})
    # one message per need, though an origin and its protein may both carry it
    out = list({x["title"]: x for x in out}.values())
    # it points at the promoter rather than at the terminator
    for x in out:
        if x["slug"] == "T7_terminator":
            p = next((f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") == "promoter"
                      and re.match(r"T7(lac|_|$)|PT7|T7lac", slug_of(f)) and not is_piece_of_part(f, cards)), None)
            if p is not None:
                x |= {"slug": slug_of(p), "start": bounds(p, n)[0], "end": bounds(p, n)[1]}
    return out
