"""The visitor's own annotation beside the catalog's."""
from __future__ import annotations

import re

from seqmake.annotate.qualifiers import is_minor

from record import bounds, coverage_mask, _covered, _key, _label, _overlap, own_label, _size, slug_of, top_parts


SKIPPED = {"source", "primer_bind", "primer", "gene", "misc_difference", "variation", "conflict",
             "old_sequence", "exon"}


_PLAIN_WORDS = set("gene cds orf protein coding sequence resistance resistant marker cassette promoter terminator polya signal site tag origin ori replication "
                   "of the and from region element fragment domain partial full length complete bacterial mammalian yeast strong weak enhancer for in with n c terminal "
                   "constitutive inducible codon optimized optimised humanized epitope peptide repressor regulator selection selectable cloning reporter fluorescent "
                   "e coli e.coli s cerevisiae human mouse hs mm sv40 cmv".split())


def _words(text: str) -> list[str]:
    return [w for w in re.split(r"[^a-z0-9']+", text.lower().replace("α", "alpha").replace("γ", "gamma").replace("β", "beta")) if w]


_DRUGS = {"ampicillin": "ampr", "carbenicillin": "ampr", "lactamase": "ampr", "kanamycin": "kanr", "neomycin": "neor", "chloramphenicol": "cmr", "hygromycin": "hygr",
          "puromycin": "puror", "blasticidin": "blastr", "tetracycline": "tcr", "spectinomycin": "specr", "gentamicin": "gmr", "zeocin": "zeor", "bleomycin": "zeor"}


def same_name(yours: str, names, coding: bool = False) -> bool:
    """The file and the catalog name the same thing: word by word, so that cI857 is not cI,
    and a fusion named after its parts is not one of them."""
    mine = _words(yours)
    keys = {_key(x) for x in names if x} - {""}
    if _key(yours) in keys or _key(yours).removeprefix("p") in keys:
        return True
    pool = {w for x in names if x for w in _words(x)} | keys
    if any(_DRUGS.get(w) in pool for w in mine) or "operator" in mine and any(w + "o" in keys for w in mine):
        return True
    runs = {"".join(mine[i:j]): (i, j) for i in range(len(mine)) for j in range(i + 1, len(mine) + 1)}
    for r, (i, j) in runs.items():
        if r in keys or r.removeprefix("p") in keys:
            rest = [w for w in mine[:i] + mine[j:] if w not in pool and w not in _PLAIN_WORDS]
            if not (coding and re.search(r"[-:+]", yours) and rest):
                return True
    # their name is a shorter way to say ours
    return any("".join(w[i:j]) == _key(yours) for w in (_words(x) for x in names if x) for i in range(len(w)) for j in range(i + 1, len(w) + 1))


def _kind_of(f, kind: str = "") -> str:
    """promoter, end, origin, protein, site or nothing: what sort of element a feature is."""
    t, words = kind or f.type, own_label(f).lower() + " " + str(f.qualifiers.get("regulatory_class", ""))
    if t in ("CDS", "protein_domain", "gene", "mat_peptide", "sig_peptide"):
        return "protein"
    for what, types, rx in (("origin", ("rep_origin",), r"\bori\b|origin|replic"), ("end", ("terminator", "polyA_signal"), r"terminat|poly.?a|\bpa|3'.?utr"),
                            ("promoter", ("promoter",), r"promoter|^p[a-z0-9]+$"), ("start", ("RBS",), r"\brbs\b|ribosome"), ("site", ("oriT", "misc_recomb", "protein_bind"), r"\bsite|operator|orit")):
        if t in types or not kind and re.search(rx, words):
            return what
    return ""


def map_check(rec, own: list, cards: dict) -> tuple[dict | None, list]:
    """The file's own features against ours: the ones we also place (with our name
    when it differs), and the ones we do not. None when the file had none. Second,
    the file's features to keep on the map: everything of theirs we do not place."""
    n = len(rec.seq)
    # a gene the file writes as "gene" and as CDS is one thing, told by its CDS; one written only as "gene" is compared like a CDS
    coded = [f for f in own if f.type == "CDS" and f.location is not None and own_label(f) != f.type]
    everything = [f for f in own if f.type != "gene" or f.location is None or not any(
        f.location.strand == g.location.strand and _overlap(f, g) >= 0.75 * _size(f) for g in coded)]
    own = [f for f in everything if f.type not in SKIPPED - {"gene"} and f.location is not None and 10 <= _size(f) < 0.95 * n]
    if not own:
        return None, everything
    keep = [f for f in everything if not any(f is g for g in own)]
    ours = [f for f in rec.features if f.location is not None and f.type != "source" and _size(f) >= 10]
    matched, only_yours, found = [], [], set()
    for f in own:
        s, e = bounds(f, n)
        row = {"yours": own_label(f), "type": f.type, "start": s, "end": e}
        best = _best_overlap(f, ours, cards)
        if best is not None and not _another_thing(f, best, rec, own, cards):
            same = _same_name(f, best, cards)
        else:
            inside = next((g for g in ours if _overlap(f, g) >= 0.8 * _size(f)), None)
            best = _exon_of(f, ours, cards, n) or (inside if inside is not None and _drawn_shorter(f, inside, cards) else None)
            if best is None:
                row["inside"] = _label(inside) if inside is not None else ""
                if not any(all(r[k] == row[k] for k in ("yours", "start", "end")) for r in only_yours):      # a gene written as gene and as CDS
                    only_yours.append(row)
                keep.append(f)
                continue
            same = True
        found.add(id(best))
        matched.append({**row, "ours": _label(best), "slug": slug_of(best), "same_name": same})
    mask, new = coverage_mask(own, n), []
    for g in top_parts(rec):
        if id(g) not in found and not is_minor(g) and _covered(g, mask) <= 0.5 and not _has_it(everything, g, cards):
            s, e = bounds(g, n)
            new.append({"label": _label(g), "slug": slug_of(g), "start": s, "end": e})
    return {"n_own": len(own), "matched": matched, "only_yours": only_yours, "new": new}, keep


def _card(g, cards: dict) -> dict:
    return cards.get(slug_of(g), {})


def _names_of(g, cards: dict) -> list[str]:
    """What a drawn part is called: on the map, and in the catalog."""
    return [_label(g), *_card(g, cards).get("all_names", [])]


def _best_overlap(f, ours: list, cards: dict):
    """Our feature that lies on the same bases as one of the file: each covers half of the other, or ours is longer and
    holds the core of an element under its own name (CEN4)."""
    best, score = None, 0.0
    for g in ours:
        c, shared = _card(g, cards), _overlap(f, g)
        if f.type in ("CDS", "gene") and f.location.strand != g.location.strand and (g.type in ("CDS", "gene", "protein_domain") or c.get("coding")):
            continue                    # a gene read on the other strand is another gene
        name = str(c.get("name", "")).lower()
        core = shared == _size(f) >= 0.25 * _size(g) and re.search(r"[a-z]\d", name) and not c.get("coding") and name in _words(own_label(f))
        if core or shared >= 0.5 * _size(f) and shared >= 0.5 * _size(g):
            s = 2 if core else shared / max(_size(f), _size(g)) + (0.2 if slug_of(g) else 0)
            if s > score:
                best, score = g, s
    return best


def _another_thing(f, g, rec, own: list, cards: dict) -> bool:
    """The file's feature ``f`` is not our ``g``, though they lie on the same bases."""
    c, slug, label, shared = _card(g, cards), slug_of(g), own_label(f), _overlap(f, g)
    coding, gene = bool(c.get("coding")), f.type in ("CDS", "gene")
    same = lambda as_protein: same_name(label, _names_of(g, cards), as_protein)
    if coding:
        # a promoter of the file is not our gene, whatever it was drawn over
        if f.type in ("promoter", "terminator", "polyA_signal", "enhancer") or not gene and re.search(r"promoter|terminator", label, re.I):
            return True
        # the file has a gene for it, and this feature is another thing drawn over it
        if f.type not in ("CDS", "gene", "sig_peptide", "mat_peptide", "transit_peptide") and any(
                h is not f and h.type == "CDS" and _overlap(h, g) >= 0.75 * max(_size(h), _size(g)) for h in own) and not same(True):
            return True
        # the file's gene is a third longer than ours: a fusion, which the page does not know better
        if shared < 0.75 * _size(f) and (f.type == "CDS" or _size(f) > _size(g) + 200):
            return True
    elif slug and _more_than_ours(f, g, rec, cards):
        return True
    # an intron of ours may hold a whole gene of the file (env inside the intron of Tat)
    if re.search(r"with introns|split by an intron", _label(g)) and gene and len(f.location.parts) == 1 and not same(True):
        return True
    # two things of different kinds whose names share nothing are not one, unless the two stretches are nearly the same
    if not slug or c.get("mcs") or label == f.type or shared >= (0.9 if _kind_of(f) else 0.6) * max(_size(f), _size(g)) or _kind_of(f) == _kind_of(g, c.get("feature_type", "")):
        return False
    return not same(coding) and not {w for w in _words(label) if len(w) > 2} & {w for x in _names_of(g, cards) for w in _words(x)} - _PLAIN_WORDS


def _more_than_ours(f, g, rec, cards: dict) -> bool:
    """The GAL3 promoter of a file holds ARS1, its hsp70 promoter the minimal one, its guide RNA a promoter: they are more than that."""
    if _overlap(f, g) < 0.6 * _size(f) and _size(f) > _size(g) + 100 and g.type != "rep_origin":     # origins are often drawn wide
        return True
    ours = [y for y in _words(" ".join(_names_of(g, cards))) if len(y) > 2 and y not in _PLAIN_WORDS]
    if any(x[:3] == y[:3] for x in _words(own_label(f)) if x not in _PLAIN_WORDS for y in ours):
        return False
    return _overlap(f, g) < 0.75 * _size(f) and _size(f) > _size(g) + 300 or any(
        h is not g and _size(h) >= 40 and _overlap(f, h) >= 0.95 * _size(h) and _overlap(g, h) < 0.5 * _size(h) for h in top_parts(rec))


def _same_name(f, g, cards: dict) -> bool:
    """Whether the file calls it what we call it."""
    c, label, yours = _card(g, cards), _label(g), own_label(f)
    # their "Cas9" is a nickase or a dead one here: that is worth a line
    if re.match("[dn]Cas9", slug_of(g)) and not re.search("dead|nick|[dn]-?(Sp)?Cas|D10|H840", yours, re.I):
        return False
    known = [c.get("name", ""), c.get("common", ""), c.get("marker", ""), *_names_of(g, cards)]
    if slug_of(g) == "6xHis" and (tag := re.fullmatch(r"(\d+xHis)(_\d+)?", label)) and tag[1] != "6xHis":
        known = [tag[1]]                # named by its length on this plasmid
    return same_name(yours, known, bool(c.get("coding")))


def _exon_of(f, ours: list, cards: dict, n: int):
    """One exon of a gene that the file writes in several, drawn here under the same name."""
    s, e = bounds(f, n)
    if f.type != "CDS" or len(f.location.parts) < 2 or s > e:
        return None
    return next((g for g in ours if "split" in g.qualifiers and g.location.strand == f.location.strand and _overlap(f, g) >= 0.9 * _size(g)
                 and same_name(own_label(f), [*_names_of(g, cards), _card(g, cards).get("name", "")], True)), None)


def _drawn_shorter(f, g, cards: dict) -> bool:
    """The same element, drawn shorter in the file ("CMV promoter" without its enhancer)."""
    c = _card(g, cards)
    names = {_key(x) for x in [_label(g), c.get("name", ""), c.get("common", ""), *c.get("all_names", [])] if x}
    return bool(c) and _key(own_label(f)) in names | {k + _key(f.type) for k in names}


def _has_it(everything: list, g, cards: dict) -> bool:
    """The file has our feature as a gene or an exon, or under the same name on fewer bases: a ribosome binding site of nine,
    or the hairpin of a terminator, which a shorter part of ours fits as well."""
    c = _card(g, cards)
    kind, names = _kind_of(g, c.get("feature_type", "")), [*_names_of(g, cards), c.get("name", ""), c.get("common", "")]
    return any(f.location is not None and (
        f.type in ("gene", "exon") and _overlap(f, g) > 0.5 * max(_size(f), _size(g))
        or f.type not in SKIPPED and f.location.strand == g.location.strand and _size(f) and _overlap(f, g) >= 0.8 * _size(f)
        and _kind_of(f) == kind and same_name(own_label(f), names, bool(c.get("coding")))) for f in everything)
