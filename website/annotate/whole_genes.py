"""Genes the engine drew as a piece although all of them is here: another form of the protein, with more in it, or with a broken frame."""
from __future__ import annotations

import os
import re
from dataclasses import dataclass

from seqmake.annotate.label_format import piece_range

from guides import TYPE_IIS, reverse_complement
from record import (
    PHAGE_GENE,
    _cells,
    _covered_by,
    _is_whole,
    _names,
    _overlap_span,
    _pct,
    _set_span,
    _size,
    _stops_after,
    _translate,
    bounds,
    finding,
    glows,
    is_piece_of_part,
    open_intron,
    same_share,
    set_label,
    slug_of,
    top_parts,
)


@dataclass
class Gene:
    """A gene of which the engine found a piece, and the stretch of the plasmid that would hold all of it."""
    rec: object
    cards: dict
    seqs: dict
    f: object               # its feature, stretched to the whole gene by ``whole_genes``
    slug: str
    window: object          # the bases, in the gene's reading direction
    reads: list             # for each of the three frames: which residues of the protein are read, and where
    frame: int = 0          # the one that holds most of them
    alone: bool = False     # that frame is open and holds the gene
    related: bool = False   # only as a relative that differs all along
    first: int = 0          # where the gene begins and ends in the window
    last: int = 0
    start: int = 0          # and where on the plasmid, from 0
    end: int = 0

    @property
    def card(self) -> dict:
        return self.cards.get(self.slug, {})

    @property
    def protein(self) -> str:
        return self.seqs[self.slug][1]

    @property
    def name(self) -> str:
        return _names(self.card, self.slug)

    @property
    def here(self) -> set:
        """The residues that are read in any frame."""
        return set().union(*self.reads)

    def text(self, frame: int) -> str:
        return _translate(self.rec, str(self.window[frame:]))

    def label(self, form: str) -> str:
        """Its name on the map: ``form`` in square brackets, unless it brings its own."""
        return f"{self.card.get('name', self.slug)} {form if form.startswith('(') else f'[{form}]'}"

    def told(self, kind: str, title: str, text: str, score: float, **more) -> dict:
        return finding(kind, self.slug, self.start + 1, self.end, title, text, score, **more)

    def become(self, slug: str) -> None:
        """Another part fits it better."""
        self.f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + slug if str(x).endswith("/" + self.slug) else x for x in self.f.qualifiers.get("db_xref", [])]
        self.slug = slug

    def fit(self, slug: str) -> list[dict]:
        """Which residues of another protein the three frames hold."""
        return [_covered_by(self.seqs[slug][1], self.text(i)) for i in range(3)]


def whole_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """The feature of each such gene is stretched to the whole of it, and a finding says what it is."""
    n, out, done = len(rec.seq), [], []
    for f in top_parts(rec):
        g = _gene_around(rec, cards, seqs, f)
        if g is None:
            continue
        if any(g.slug == slug and abs(g.start - at) < 30 for slug, at in done):      # its other piece, already joined
            f.qualifiers["tier"] = ["minor"]
            continue
        if _without_start(g):
            continue
        if _is_small(f, g.protein) and any(
                h is not f and cards.get(slug_of(h), {}).get("coding") and _overlap_span(h, g.start, g.end + (n if g.end <= g.start else 0), n) >= 30 for h in top_parts(rec)):
            continue                    # pieces of several relatives: which one it is, ``nearest_part`` tells
        done.append((g.slug, g.start))
        _set_span(f, g.start, g.end, n)
        _is_whole(f)
        if g.alone:
            label, told = _in_one_frame(g)
        elif g.last - g.first >= 3 * len(g.protein) + 40:
            label, told = _with_more_bases(g)
        elif _has_stop_codon(g):
            label, told = _with_stop_codon(g)
        else:
            if better := _closest_of_the_family(g):
                old = str(f.qualifiers["label"][0])
                g.become(better)
                if (better, g.start) in done:        # its other piece, already joined
                    rec.features = [h for h in rec.features if h is not f and old not in map(str, h.qualifiers.get("parent", []))]
                    continue
                done.append((better, g.start))
                g.reads = g.fit(better)
            label, told = _in_several_frames(g)
        set_label(rec, f, label)
        out += told
    return out


def _is_small(f, protein: str) -> bool:
    """Of a small piece, only an open frame makes a gene."""
    return _size(f) < 0.15 * 3 * len(protein)


def _gene_around(rec, cards: dict, seqs: dict, f) -> Gene | None:
    """The gene, if nearly all of its protein is read around the piece, in one frame or over several."""
    n, slug, size = len(rec.seq), slug_of(f), _size(f)
    protein = seqs.get(slug, ("", ""))[1]
    length = len(protein)
    if length < 60 or not is_piece_of_part(f, cards) or size < 60:
        return None
    a, b = piece_range(str(f.qualifiers["label"][0]))
    lo, hi = bounds(f, n)
    lo, hi = lo - 1, hi + (n if hi < lo else 0)
    slack = min(300, max(90, (n - 3 * length) // 2 - 1))
    before, after = a - 1 + slack, max(0, 3 * length - b) + slack
    minus = f.location.strand == -1
    lo, hi = (lo - after, hi + before) if minus else (lo - before, hi + after)
    if rec.annotations.get("topology") != "circular":
        lo, hi = max(0, lo), min(n, hi)
    if hi - lo > n:
        return None
    window = (rec.seq * 3)[n + lo:n + hi]
    g = Gene(rec, cards, seqs, f, slug, window.reverse_complement() if minus else window, [])
    g.reads = g.fit(slug)
    g.frame = max(range(3), key=lambda i: len(g.reads[i]))
    g.related = _differs_all_along(g)
    most = g.reads[g.frame]
    spots, read = sorted(most.values()), g.text(g.frame)
    is_open = bool(spots) and "*" not in read[spots[0]:spots[-1]]
    nearly, spread = len(most) >= 0.85 * length, len(g.here) >= 0.9 * length
    if nearly and not is_open and not spread:
        return None                     # introns or a broken gene: not one reading frame
    g.alone = nearly and is_open or g.related
    if not g.alone and (not spread or _is_small(f, protein)):
        return None
    # a base lost near the start leaves the first residues in another frame: a piece, not one frame
    if g.alone and "*" in read[max(0, spots[0] - min(most)):spots[0]]:
        return None
    # a gene that lost its start or its end is a piece, however little is gone
    if min(g.here) > 12 or max(g.here) < length - 13:
        return None
    # where the first and the last recognised residue lie, stretched to the protein's ends
    at = sorted((r, 3 * j + i) for i, m in enumerate(g.reads) if not g.alone or i == g.frame for r, j in m.items())
    g.first = max(0, at[0][1] - 3 * at[0][0])
    g.last = min(len(window), at[-1][1] + 3 * (length - at[-1][0]))
    if g.alone and (stop := read.find("*", spots[-1])) >= 0:
        g.last = min(g.last, 3 * stop + g.frame)
    if g.last - g.first < 0.85 * 3 * length:
        return None                     # the end comes before the start: circularly permuted, as in GCaMP
    if g.alone and g.last - g.first > 3 * length + max(60, 0.15 * 3 * length):
        return None                     # another protein is inserted in it: ``trim_pieces`` tells
    s, e = (hi - g.last, hi - g.first) if minus else (lo + g.first, lo + g.last)
    g.start, g.end = s % n, (e - 1) % n + 1
    return g


def _differs_all_along(g: Gene) -> bool:
    """A relative that differs all along (AAV6 Rep read as AAV2's) has shorter runs in common, in one open frame.
    Not when the protein itself is here, spread over the frames."""
    length, read = len(g.protein), g.text(g.frame)
    if not 0.3 * length <= len(g.reads[g.frame]) < 0.85 * length or len(g.here) >= 0.9 * length:
        return False
    loose = _covered_by(g.protein, read, 4)
    at = sorted(loose.values())
    lo, hi = (at[len(at) // 50], at[-1 - len(at) // 50]) if at else (0, 0)
    if len(loose) < 0.7 * length or hi - lo < 0.85 * length or "*" in read[lo:hi]:
        return False
    g.reads[g.frame] = loose
    return True


def _without_start(g: Gene) -> bool:
    """A gene without a start codon, in no larger reading frame, is the rest of one."""
    codon = str(g.window[g.first:g.first + 3]).upper()
    return min(g.here) > 3 and codon not in ("ATG", "GTG", "TTG") \
        or min(g.here) > 1 and codon not in ("GTG", "TTG") and "M" not in _translate(g.rec, str(g.window)[g.first % 3:g.first + 45]).rpartition("*")[2]


def _in_one_frame(g: Gene) -> tuple[str, list[dict]]:
    """Read whole, it may be the catalog's own protein (one that starts without Met), or a form of it."""
    got, protein = str(g.f.extract(g.rec.seq).translate()).rstrip("*"), g.protein
    if len(got) == len(protein):
        got = "".join(p if q == "X" else q for p, q in zip(protein, got))        # residues the file leaves open are no differences
        changed = [f"{p}{i}{q}" for i, (p, q) in enumerate(zip(protein, got), 1) if p != q and i > 1]
        if len(changed) <= 5:         # ``differences`` tells of its changes
            return g.label(", ".join(changed)) if changed else g.card.get("name", g.slug), []
    most = g.reads[g.frame]
    near_all = lambda size: len(most) >= 0.97 * size
    if g.slug == "cas9":                # which of its two active sites a modified Cas9 has kept
        dead = tuple(t for t, rx in (("D10A", "YSIGLAIG"), ("H840A", "DV?[VI]?DAIVPQ")) if re.search(rx, got))
        if (form := {("D10A",): "nCas9_D10A", ("H840A",): "nCas9_H840A", ("D10A", "H840A"): "dCas9"}.get(dead)) in g.cards:
            g.become(form)
    here = sorted(most)
    steps = list(zip(here, here[1:]))
    gone, u, v = max(((q - p - 1 - (most[q] - most[p] - 1), p + 2, q) for p, q in steps if q - p > 8), default=(0, 0, 0))
    if gone >= 8 and re.match("lacZ_?alpha", g.slug) and v < 50:        # it differs from one vector to the next: nothing is missing
        return g.label("another cloning site"), []
    if gone >= 8 and not g.related and near_all(len(protein) - (v - u + 1)):
        put = v - u + 1 - gone
        return g.label(f"without {u}-{v}"), [g.told(
            "broken", f"{g.name} without residues {u}\u2013{v}",
            f"The reading frame is open, but residues {u}\u2013{v} of the catalog's part are not here"
            + (f"; {put} other{' stands' if put == 1 else 's stand'} in their place" if put > 0 else "") + ". The rest is the same or nearly so.", 88, tone="check")]
    put, behind = max(((most[q] - most[p] - 1 - (q - p - 1), p + 1) for p, q in steps if q - p <= 4), default=(0, 0))
    if put >= 10 and abs(len(got) - put - len(protein)) <= 5 and near_all(len(protein)) and not open_intron(str(g.f.extract(g.rec.seq)).upper(), protein):
        return g.label(f"{put} residues put in"), [g.told(
            "difference", f"{g.name} with {put} other residues put in",
            f"They stand behind residue {behind} of the catalog's part, in the same reading frame. The rest is the same or nearly so.", 60)]
    return _another_form(g, got)


def _another_form(g: Gene, got: str) -> tuple[str, list[dict]]:
    """Read in one frame, with more than a few differences: a form of the protein, or another gene of its family."""
    f, share, same_end = g.f, same_share(g.protein, got), len(os.path.commonprefix([g.protein[::-1], got[::-1]]))
    if same_end >= 0.8 * len(g.protein) and len(got) > same_end:
        return g.label("another form"), [_behind_another_start(g, got, same_end)]
    goes_on = "*" not in str(f.extract(g.rec.seq).translate()) and not _stops_after(f, g.rec)
    if share < 0.9:                     # the part it is closest to gives the name, not the one a piece of it matched
        words = {got[i:i + 4] for i in range(len(got) - 3)}
        near = sorted(((len(words & {q[i:i + 4] for i in range(len(q) - 3)}), o) for o, (_, q) in g.seqs.items()
                       if q and o != g.slug and 0.9 * len(got) <= len(q) <= 1.1 * len(got)), reverse=True)[:6]
        best, closest = max(((same_share(g.seqs[o][1], got), o) for k, o in near if k), default=(0, ""))
        if best > share + 0.02:
            g.become(closest)
            share = best
    if share < 0.9:                     # another gene of the family (IgG3 beside IgG1): not that part
        f.qualifiers["like"] = ["yes"]
    protein, dna = g.protein, str(f.extract(g.rec.seq)).upper()
    if f.location.strand in (1, -1) and (cut := open_intron(dna, protein)):
        u, v = (g.start + cut[0] + 1, g.start + cut[1]) if f.location.strand == 1 else (g.end - cut[1] + 1, g.end - cut[0])
        return g.label("another form"), [g.told("difference", f"{g.name} with an intron",
                                                f"Bases {u:,}\u2013{v:,} begin with GT and end with AG, as introns do. Without them the gene codes for exactly the catalog's protein.", 40, minor=True)]
    return g.label("another form"), [g.told(
        "difference", f"{'A relative' if share < 0.9 else 'Another form'} of {g.name}",
        ("It is read in one frame, which goes on behind it. " if goes_on else
         "It is read in one frame, about as long as the catalog's. " if abs(len(got) - len(protein)) <= 0.03 * len(protein) else
         f"It is read in one frame, {len(got):,} residues against {len(protein):,} in the catalog's part. ")
        + ("All but a few of its residues are those of the catalog's." if share > 0.985 else f"About {_pct(share)} of the protein is the same as the catalog's."), 40, minor=True)]


def _behind_another_start(g: Gene, got: str, same: int) -> dict:
    """Its last ``same`` residues are the protein's own. The first ones may stand further up: then something was put in between."""
    n, (s, e), head, ring = len(g.rec.seq), bounds(g.f, len(g.rec.seq)), g.protein[:-same], g.rec.seq * 3
    far, inner = 3 * (len(head) + 150), 3 * (len(got) - same)       # ``inner``: what the feature holds in front of them
    front = str((ring[n + s - 1 - far:n + s - 1 + inner] if g.f.location.strand == 1 else ring[n + e - inner:n + e + far].reverse_complement()).translate())
    at = front.rfind(head) if len(head) >= 8 else -1
    if at >= 0 and "*" not in front[at:]:
        return g.told("difference", f"{g.name} with an insert",
                      f"All of its {len(g.protein)} residues are here, with {len(front) - at - len(head)} others between residues {len(head)} and {len(head) + 1}.", 40, minor=True)
    return g.told("difference", f"{g.name} with another beginning",
                  f"The last {same} of its {len(g.protein)} residues are here, all the same. Other residues stand in front of them.", 40, minor=True)


def _with_more_bases(g: Gene) -> tuple[str, list[dict]]:
    """All of it, in order, over a longer stretch than the protein needs: introns, or something put into the gene."""
    if glows(g.card) and len(g.here) < len(g.protein):     # another relative may fit better, whole (mNeptune2.5 beside mCardinal)
        near = [o for o, (_, q) in g.seqs.items() if q and glows(g.cards.get(o, {})) and abs(len(q) - len(g.protein)) <= 6]
        better = max(near, key=lambda o: (len(set().union(*g.fit(o))), o == g.slug), default=g.slug)
        if better != g.slug and len(set().union(*g.fit(better))) > len(g.here):
            g.become(better)
            g.reads = g.fit(better)
    c, here, hosts = g.card, g.here, _cells(g.card)
    broken = bool(c.get("marker")) and "bacteria" in hosts and not any(g.cards.get(slug_of(h), {}).get("genbank_type") == "intron" for h in top_parts(g.rec))
    if broken:
        g.f.qualifiers["unread"] = ["yes"]
    # a protein of a phage or a bacterium has no introns: something was put into its gene
    unspliced = hosts and set(hosts) <= {"bacteria", "E. coli"} or re.match(PHAGE_GENE, g.slug)
    differs = max(here) + 1 - len(here) >= 3        # a tail that is not here is told as such
    if differs:
        g.f.qualifiers["like"] = ["yes"]
    gone = len(g.protein) - 1 - max(here)
    text = (f"The parts that encode the protein are here, in order, but for its last {gone} residues, with extra bases between them." if gone >= 8 else
            f"The parts that encode the protein are {'' if differs else 'all '}here, in order, with extra bases between them.") \
        + " At least three of its residues are not those of the catalog's." * differs
    return g.label("interrupted" if broken or unspliced else "(with introns)"), [
        g.told("broken", f"{g.name}, interrupted", text, 92, tone="check") if broken else g.told("spliced", f"{g.name}, interrupted", text, 50, minor=True)]


def _has_stop_codon(g: Gene) -> bool:
    """The other frames add next to nothing to the one that is read: it has a stop codon."""
    return len(set().union(*(m for i, m in enumerate(g.reads) if i != g.frame)) - set(g.reads[g.frame])) < 10


def _with_stop_codon(g: Gene) -> tuple[str, list[dict]]:
    read, length, marker = g.text(g.frame), len(g.protein), bool(g.card.get("marker"))
    stop = next((read.find("*", max(0, j - r)) - (j - r) for r, j in sorted(g.reads[g.frame].items()) if "*" in read[max(0, j - r):j]), 0)
    title, text = f"The reading frame of {g.name} is interrupted", "A stop codon stands inside it."
    if stop:
        text = f"A stop codon inside it ends the protein near residue {stop} of the catalog's {length}."
    if stop >= 0.88 * length and not marker:       # often made so: LacI without its tetramer end
        title, text = f"{g.name} ends early", f"A stop codon ends the protein near residue {stop} of the catalog's {length}."
    return g.label("stop codon"), [g.told("broken", title, text, 96 if marker else 45, minor=not marker, tone="check" if marker else "found")]


def _closest_of_the_family(g: Gene) -> str:
    """The relative that all frames together fit best, if one fits better than the part (superfolder or its monomeric form)."""
    kin = {o: len(set().union(*g.fit(o))) for o, (_, q) in g.seqs.items()
           if o != g.slug and len(q) == len(g.protein) and sum(x != y for x, y in zip(q, g.protein)) <= 12}
    best = max(kin, key=kin.get, default="")
    return best if best and kin[best] > len(g.here) else ""


def _in_several_frames(g: Gene) -> tuple[str, list[dict]]:
    """Bases added or lost inside the gene. A stretch of residues that no frame has is gone, not shifted."""
    here = sorted(g.here)
    gone, u, v = max(((q - p - 1, p + 1, q - 1) for p, q in zip(here, here[1:])), default=(0, 0, 0))
    if gone >= 6:
        left = max(3 * m[u - 1] + i for i, m in enumerate(g.reads) if u - 1 in m) + 3
        right = min(3 * m[v + 1] + i for i, m in enumerate(g.reads) if v + 1 in m)
        between = str(g.window[left - 6:right + 6]).upper()
        opens = [enzyme for enzyme, site in TYPE_IIS.items() if site in between and reverse_complement(site) in between]
        return g.label(f"without {u + 1}-{v + 1}"), [g.told(
            "broken", f"{g.name} without residues {u + 1}\u2013{v + 1}",
            f"The gene stands here in two parts, with {right - left} other bases in the place of residues {u + 1}\u2013{v + 1}. "
            + (f"These hold {opens[0]} sites in both directions: a cloning site inside the gene." if opens else "Read as it is, the frame does not go on behind them."),
            90, tone="found" if opens else "check")]
    title, text = f"The reading frame of {g.name} is interrupted", "Bases added or lost inside the gene split it over more than one reading frame."
    if known := (g.card.get("forms") or {}).get("frame"):
        return g.label("frame broken"), [g.told("broken", title, f"{text} {known['text']}", 96, minor=True, source=known["source"], url=known["url"])]
    return g.label("frame broken"), [g.told("broken", title, text, 96, tone="check")]
