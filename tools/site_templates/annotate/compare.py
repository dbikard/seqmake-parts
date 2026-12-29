"""The visitor's own annotation beside the catalog's."""
from __future__ import annotations

import re

from seqmake.annotate.qualifiers import is_minor

from record import (
    _called, _covered, _key, _label, _names, _overlap, _size, bounds, coverage_mask, own_label, slug_of, top_parts)


_SKIP_OWN = {"source", "primer_bind", "primer", "gene", "misc_difference", "variation", "conflict",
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
    own = [f for f in own if f.type != "gene" or f.location is None or not any(
        f.location.strand == g.location.strand and _overlap(f, g) >= 0.75 * _size(f) for g in coded)]
    everything = own
    own = [f for f in own if f.type not in _SKIP_OWN - {"gene"} and f.location is not None
           and _size(f) >= 10 and _size(f) < 0.95 * n]
    if not own:
        return None, everything
    keep = [f for f in everything if not any(f is g for g in own)]
    ours = [f for f in rec.features if f.location is not None and f.type != "source" and _size(f) >= 10]
    matched, only_yours, ours_hit = [], [], set()
    for f in own:
        best, score = None, 0.0
        for g in ours:
            ov = _overlap(f, g)
            if f.type in ("CDS", "gene") and f.location.strand != g.location.strand and (
                    g.type in ("CDS", "gene", "protein_domain") or cards.get(slug_of(g), {}).get("coding")):
                continue                # a gene read on the other strand is another gene
            # the core of an element under its own name (CEN4, of which our part is longer)
            mine = str(cards.get(slug_of(g), {}).get("name", "")).lower()
            core = ov == _size(f) >= 0.25 * _size(g) and re.search(r"[a-z]\d", mine) and not cards.get(slug_of(g), {}).get("coding") and mine in _words(own_label(f))
            if ov >= 0.5 * _size(f) and ov >= 0.5 * _size(g) or core:
                s = 2 if core else ov / max(_size(f), _size(g)) + (0.2 if slug_of(g) else 0)
                if s > score:
                    best, score = g, s
        # a promoter of the file is not our gene, whatever it was drawn over
        if best is not None and cards.get(slug_of(best), {}).get("coding") and (
                f.type in ("promoter", "terminator", "polyA_signal", "enhancer") or re.search(r"promoter|terminator", own_label(f), re.I) and f.type not in ("CDS", "gene")):
            best = None
        # the file has a gene for it, and this feature is another thing drawn over it
        if best is not None and cards.get(slug_of(best), {}).get("coding") and f.type not in ("CDS", "gene", "sig_peptide", "mat_peptide", "transit_peptide") and any(
                g is not f and g.type == "CDS" and _overlap(g, best) >= 0.75 * max(_size(g), _size(best)) for g in own) \
                and not same_name(own_label(f), [_label(best), *cards.get(slug_of(best), {}).get("all_names", [])], True):
            best = None
        # the file's gene is a third longer than ours: a fusion, which the page does not know better
        if best is not None and not cards.get(slug_of(best), {}).get("coding") and slug_of(best):
            alike = any(x[:3] == y[:3] for x in _words(own_label(f)) if x not in _PLAIN_WORDS for y in _words(
                " ".join([_label(best), *cards.get(slug_of(best), {}).get("all_names", [])])) if len(y) > 2 and y not in _PLAIN_WORDS)
            held = [g for g in top_parts(rec) if g is not best and _size(g) >= 40 and _overlap(f, g) >= 0.95 * _size(g) and _overlap(best, g) < 0.5 * _size(g)]
            # the GAL3 promoter of the file holds ARS1, its hsp70 promoter the minimal one, its guide RNA a promoter: they are more than that
            if not alike and (held or _overlap(f, best) < 0.75 * _size(f) and _size(f) > _size(best) + 300) \
                    or _overlap(f, best) < 0.6 * _size(f) and _size(f) > _size(best) + 100 and best.type != "rep_origin":     # origins are often drawn wide
                best = None
        if best is not None and cards.get(slug_of(best), {}).get("coding") and _overlap(f, best) < 0.75 * _size(f) and (f.type == "CDS" or _size(f) > _size(best) + 200):
            best = None
        # an intron of ours may hold a whole gene of the file (env inside the intron of Tat)
        if best is not None and re.search(r"with introns|split by an intron", _label(best)) and f.type in ("CDS", "gene") and len(f.location.parts) == 1 \
                and not same_name(own_label(f), [_label(best), *cards.get(slug_of(best), {}).get("all_names", [])], True):
            best = None
        # two things of different kinds whose names share nothing are not one, unless the two stretches are nearly the same
        if best is not None and slug_of(best) and not cards.get(slug_of(best), {}).get("mcs") and own_label(f) != f.type and _overlap(f, best) < (0.6 if not _kind_of(f) else 0.9) * max(_size(f), _size(best)) \
                and _kind_of(f) != _kind_of(best, cards.get(slug_of(best), {}).get("feature_type", "")) \
                and not same_name(own_label(f), [_label(best), *cards.get(slug_of(best), {}).get("all_names", [])], bool(cards.get(slug_of(best), {}).get("coding"))) \
                and not {w for w in _words(own_label(f)) if len(w) > 2} & {w for x in [_label(best), *cards.get(slug_of(best), {}).get("all_names", [])] for w in _words(x)} - _PLAIN_WORDS:
            best = None
        s, e = bounds(f, n)
        row = {"yours": own_label(f), "type": f.type, "start": s, "end": e}
        # a gene the file writes in exons, of which one is drawn here under the same name
        exon = next((g for g in ours if best is None and f.type == "CDS" and len(f.location.parts) > 1 and s <= e and "split" in g.qualifiers and g.location.strand == f.location.strand
                     and _overlap(f, g) >= 0.9 * _size(g) and same_name(own_label(f), [_label(g), *cards.get(slug_of(g), {}).get("all_names", []), cards.get(slug_of(g), {}).get("name", "")], True)), None)
        if exon is not None:
            ours_hit.add(id(exon))
            matched.append({**row, "ours": _label(exon), "common": _names(cards.get(slug_of(exon), {}), "") or _label(exon), "slug": slug_of(exon), "same_name": True})
            continue
        if best is None:
            inside = next((g for g in ours if _overlap(f, g) >= 0.8 * _size(f)), None)
            c = cards.get(slug_of(inside), {}) if inside is not None else {}
            names = {_key(x) for x in [_label(inside), c.get("name", ""), c.get("common", ""),
                                       *c.get("all_names", [])] if x} if inside is not None else set()
            mine = _key(row["yours"])
            if c and mine in names | {k + _key(f.type) for k in names}:
                # The same element, drawn shorter in the file ("CMV promoter" without its enhancer).
                ours_hit.add(id(inside))
                matched.append({**row, "ours": _label(inside), "common": _names(c, "") or _label(inside),
                                "slug": slug_of(inside), "same_name": True})
                continue
            row["inside"] = _label(inside) if inside is not None else ""
            if not any(all(r[k] == row[k] for k in ("yours", "start", "end")) for r in only_yours):      # a gene written as gene and as CDS
                only_yours.append(row)
            keep.append(f)
            continue
        ours_hit.add(id(best))
        c = cards.get(slug_of(best), {})
        known = [_label(best), c.get("name", ""), c.get("common", ""), c.get("marker", ""), *c.get("all_names", [])]
        theirs = _names(c, "") or _label(best)
        if re.fullmatch(r"\d+xHis(_\d+)?", _label(best)) and slug_of(best) == "6xHis":
            theirs = re.sub(r"_\d+$", "", _label(best))        # named by its length on this plasmid
            known = [theirs, *(known if theirs == "6xHis" else [])]
        same = same_name(row["yours"], known, bool(c.get("coding")))
        # their "Cas9" is a nickase or a dead one here: that is worth a line
        if re.match("[dn]Cas9", slug_of(best)) and not re.search("dead|nick|[dn]-?(Sp)?Cas|D10|H840", row["yours"], re.I):
            same = False
        matched.append({**row, "ours": _label(best), "common": theirs, "slug": slug_of(best), "same_name": same})
    own_mask = coverage_mask(own, n)

    def drawn_shorter(g) -> bool:
        """The file has it under the same name, on fewer bases: a ribosome binding site of nine,
        or the hairpin of a terminator, which a shorter part of ours fits as well."""
        c = cards.get(slug_of(g), {})
        kind = _kind_of(g, c.get("feature_type", ""))
        return any(f.type not in _SKIP_OWN and f.location is not None and f.location.strand == g.location.strand and _size(f) and _overlap(f, g) >= 0.8 * _size(f)
                   and _kind_of(f) == kind and same_name(own_label(f), [_label(g), c.get("name", ""), c.get("common", ""), *c.get("all_names", [])], bool(c.get("coding")))
                   for f in everything)
    new = []
    for g in top_parts(rec):
        if id(g) in ours_hit or is_minor(g) or drawn_shorter(g) or _covered(g, own_mask) > 0.5 or any(
                f.type in ("gene", "exon") and f.location is not None and _overlap(f, g) > 0.5 * max(_size(f), _size(g)) for f in everything):
            continue
        s, e = bounds(g, n)
        new.append({"label": _label(g), "slug": slug_of(g), "start": s, "end": e,
                    "common": _called(g, cards)})
    return {"n_own": len(own), "matched": matched, "only_yours": only_yours, "new": new}, keep
