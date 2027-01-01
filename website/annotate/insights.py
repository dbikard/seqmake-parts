"""What the annotation page tells a visitor about their plasmid beyond the map:
pieces of known parts, differences from the catalog's sequence, which DNA is
still unexplained, and how the file's own annotation
compares. Pure functions over an annotated SeqRecord: no network, no catalog
access beyond the ``cards`` passed in (slug -> the facts of annotate.part_card, in plasmidpedia/website).

Every statement here is computed from the sequence and the annotation. What a
part *is* or who made it comes from the sourced stories, never from this module.
A finding is a dict: kind, tone ("found" | "check"), title, text, start, end
(1-based inclusive; start > end wraps the origin), slug, score.
"""
from __future__ import annotations

import re

import check
from compare import map_check
from design import joined_att, tet_operators, unequal_itrs
from differences import differences
from exons import exon_chains, same_colour_in_exons, spliced_genes
from facts import profile, stories_for
from guides import guides
from loose_tags import unfused_tags
from markers import another_code, broken_markers, broken_promises, unread_markers
from naming import (
    changes_in_fusions, counted_changes, full_names, link_to_named_part, lox_inside, name_by_what_fills_it, name_stretches, plain_children,
    published_names, reverse_tet, short_fusion_names, without_its_change)
from pieces import _changes_of_piece, pieces, turned_glows
from record import _join, _label, _names, _overlap, _size, bounds, finding, own_label, piece_range, rename, set_label, slug_of, top_parts
from repeats import hairpin, repeats
from stretches import coat_hairpins, rows_of_sites, short_gaps, silencing_hairpin, unexplained
from tidying import eight_histidines, marks_that_hold, other_origins, starts_a_protein, tidy, waiting_tags
from whole_genes import whole_genes

MAX_FINDINGS = 5


def kozak_starts(rec, cards: dict) -> list[dict]:
    """A protein drawn from its own start codon, behind an ATG of the same frame in a full Kozak sequence, GCCACC:
    six bases somebody put there. A signal peptide, a tag or a whole protein in front would go untold."""
    out, n = [], len(rec.seq)
    if rec.annotations.get("topology") != "circular":
        rings = {1: "N" * n + str(rec.seq).upper(), -1: "N" * n + str(rec.seq.reverse_complement()).upper()}
    else:
        rings = {1: str(rec.seq).upper() * 2, -1: str(rec.seq.reverse_complement()).upper() * 2}
    for f in rec.features:
        if f.type != "CDS" or f.location.strand not in rings or f.qualifiers.get("parent") \
                or not (slug_of(f) and cards.get(slug_of(f), {}).get("coding") or "fusion" in f.qualifiers.get("source", [])):
            continue
        s, e = bounds(f, n)
        ring, own = rings[f.location.strand], n + (s - 1 if f.location.strand == 1 else n - e)
        if ring[own:own + 3] != "ATG":
            continue
        first = 0
        for at in range(own - 3, max(own - n, 5), -3):
            if ring[at:at + 3] in ("TAA", "TAG", "TGA") or "N" in ring[at:at + 3]:
                break
            if ring[at - 6:at + 3] == "GCCACCATG":
                first = at
        more = (own - first) // 3 if first else 0
        if more < 8:                    # a few residues of a cloning site
            continue
        lo, hi = (s - 3 * more, s - 1) if f.location.strand == 1 else (e + 1, e + 3 * more)
        if (slug_of(f) or "").startswith("ccdB") or any("attR" in _label(g) and bounds(g, n)[0] <= hi and bounds(g, n)[1] >= lo for g in rec.features):
            continue                    # a cloning vector: what is in front waits for the gene that replaces this one
        name, opens = re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])), first % n
        opens = opens + 1 if f.location.strand == 1 else n - opens
        begin = str((rec.seq[:0] + ring[first:own]).translate())
        out.append({"kind": "kozak_start", "tone": "check", "minor": False, "slug": slug_of(f) or "", "score": 58,
                    "start": opens if f.location.strand == 1 else e + 1, "end": s - 1 if f.location.strand == 1 else opens,
                    "title": f"{more:,} more residues in front of {name}",
                    "text": f"{name} has its own start codon, but an earlier one, at {opens:,}, opens the same reading frame, right behind a full Kozak sequence (GCCACC). "
                            f"Read from there, the protein begins with {begin[:24]}{'\u2026' if len(begin) > 24 else ''}."})
    return out


def insights(rec, own: list, cards: dict, stories: dict, seqs: dict | None = None) -> dict:
    """All the page says about an annotated record; ``own`` are the features of the visitor's file. The order matters:
    the map is corrected first, what differs is measured on the corrected map, and the names are settled last."""
    seqs = seqs or {}
    link_to_named_part(rec, cards, seqs)
    starts_a_protein(rec, own, cards)
    split = check.before_naming(rec, own, cards, seqs)
    waiting_tags(rec, cards, seqs)
    same_colour_in_exons(rec, cards, seqs)
    split += exon_chains(rec, cards, seqs)
    whole = whole_genes(rec, cards, seqs)
    split += spliced_genes(rec, cards, seqs)
    drawn = {slug_of(f) for f in top_parts(rec)}
    whole = [x for x in whole if x["slug"] in drawn]
    named = published_names(rec, cards, seqs) + without_its_change(rec, cards)
    check.after_naming(rec, own, cards, seqs)
    whole = [x for x in whole if not x["title"].startswith(("Another form of", "A relative of")) or any(slug_of(f) == x["slug"] and "[another form]" in _label(f) for f in top_parts(rec))]
    full_names(rec, cards)
    plain_children(rec, cards, seqs)
    eight_histidines(rec)
    short_fusion_names(rec)
    marks_that_hold(rec)
    guide_sites = guides(rec, cards)
    for x in whole:
        if x["kind"] == "split":
            _say_where_the_halves_are(rec, x, seqs)
    other_origins(rec, cards)
    _forget_later_starts(rec, own)
    left = unexplained(rec, own, cards, guide_sites)

    broken = broken_markers(rec, cards, own, seqs)
    broken += [x for x in unread_markers(rec, cards) if x["slug"] not in {b["slug"] for b in broken}]
    told = {x["slug"] for x in broken}
    finds = unfused_tags(rec, cards) + split + broken + whole + named + unequal_itrs(rec, cards) + tet_operators(rec, cards) + joined_att(rec, cards) \
        + silencing_hairpin(rec) + (hairpin(rec, cards) or repeats(rec, cards)) + differences(rec, cards, seqs) + [x for x in pieces(rec, cards, seqs) if x["slug"] not in told]
    reverse_tet(rec, cards, finds)
    turned_glows(rec, cards, finds)
    lox_inside(rec, cards, finds)
    finds += coat_hairpins(rec)
    finds += [x for x in rows_of_sites(rec, left, seqs) if not any(y["kind"] == "repeat" and y["start"] <= x["end"] and x["start"] <= y["end"] for y in finds)]
    finds += broken_promises(rec, own, cards, seqs)
    finds = _in_another_code(rec, own, cards, finds)
    _weigh(rec, cards, finds)

    tidy(rec, cards)
    _mark_relatives(rec)
    name_by_what_fills_it(rec, cards)
    name_stretches(rec, own, cards)
    counted_changes(rec, seqs)
    changes_in_fusions(rec)
    compared, unmatched = map_check(rec, own, cards)
    ahead = kozak_starts(rec, cards)
    finds += ahead + _open_before(rec, cards, left, finds, ahead) + _no_origin(rec, own, cards)
    return {"findings": _most_important_first(finds), "unexplained": left[:6],
            "short_gaps": [g for g in short_gaps(rec, guide_sites) if g["start"] not in {x["start"] for x in left[:6]}],
            "profile": _facts(rec, cards, finds), "guides": guide_sites, "map_check": compared, "unmatched": unmatched,
            "stories": stories_for(rec, stories, cards)}


def _say_where_the_halves_are(rec, x: dict, seqs: dict) -> None:
    """A gene in two parts: where they are, as far as they reach now, and what differs in them (D10A in the first part of a Cas9)."""
    n = len(rec.seq)
    halves = sorted(((piece_range(_label(f)), bounds(f, n), f) for f in top_parts(rec) if slug_of(f) == x["slug"] and piece_range(_label(f))), key=lambda h: h[:2])
    if len(halves) != 2 or any((r[0] - 1) % 3 for r, _, _ in halves):
        return
    (r1, (a1, b1), _), (r2, (a2, b2), _) = halves
    x["text"] = re.sub(r"^Its residues .*? are at [\d,\u2013]+, its residues .*? at [\d,\u2013]*\d", f"Its residues {r1[0] // 3 + 1}\u2013{r1[1] // 3} are at {a1:,}\u2013{b1:,}, "
                       f"its residues {r2[0] // 3 + 1}\u2013{r2[1] // 3} at {a2:,}\u2013{b2:,}", x["text"])
    changed = sorted({t for r, _, f in halves for t in re.findall(r"\b[A-Z]\d+[A-Z]\b", _changes_of_piece(f, *r, seqs.get(x["slug"]), rec))}, key=lambda t: int(t[1:-1]))
    if 0 < len(changed) <= 5 and "carries" not in x["text"]:
        x["text"] += f" It carries {_join(changed)}."
    gap = min((a2 - b1 - 1) % n, (a1 - b2 - 1) % n)
    x["title"] = re.sub(r", [\d,]+ bp apart$", f", {gap:,} bp apart", x["title"])


def _forget_later_starts(rec, own: list) -> None:
    """Where the file's gene starts further up, in the same frame, ours is not its beginning."""
    n, starts = len(rec.seq), rec.annotations.get("starts", {})
    for f in top_parts(rec):
        s, e = bounds(f, n)
        plus = f.location.strand == 1
        key = (slug_of(f), e if plus else s)
        if key in starts and any(
                g.type == "CDS" and g.location is not None and g.location.strand == f.location.strand and _size(g) > _size(f) + 30 and _overlap(f, g) >= 0.95 * _size(f)
                and ((s - bounds(g, n)[0]) if plus else (bounds(g, n)[1] - e)) % 3 == 0 for g in own):
            del starts[key]


def _in_another_code(rec, own: list, cards: dict, finds: list[dict]) -> list[dict]:
    """Genes written in another code (TGA is a residue in Mycoplasma): what is read here in the usual one is no gene cut short."""
    mollicute = any(slug_of(f).startswith("oriC_M_mycoides") for f in top_parts(rec))
    for f in top_parts(rec) if mollicute else ():
        if re.search(r" \[(stop codon|frame broken)\]", old := str(f.qualifiers["label"][0])) and f.location.strand in (1, -1):
            dna = str(f.extract(rec.seq)).upper()
            if not {"TAA", "TAG"} & {dna[i:i + 3] for i in range(0, _size(f) - 5, 3)}:
                rename(rec, f, re.sub(r" \[(stop codon|frame broken)\]", "", old))
    if not mollicute and not any(another_code(rec, f) for f in own):
        return finds
    return [x for x in finds if x["kind"] not in ("unfused", "broken", "open_before", "spliced", "split")
            and not (x["kind"] == "piece" and cards.get(x["slug"], {}).get("coding"))]


def _weigh(rec, cards: dict, finds: list[dict]) -> None:
    """What matters less, or more, than its kind says."""
    ring = str(rec.seq).upper() * 2
    for x in finds:
        if x["kind"] == "broken":
            # genes of conjugation, left over in many vectors that never use them: no alarm
            if x["tone"] == "check" and re.match(r"tra[A-Z]|.*[Mm]ob", x["slug"]):
                x |= {"tone": "found", "minor": True, "score": 30}
            # a stop codon beside unread letters may be a fault of the sequence, not of the gene
            if letters := len(re.findall("[^ACGT]", ring[x["start"] - 1:x["end"] + (len(rec.seq) if x["end"] < x["start"] else 0)])):
                x |= {"minor": False, "text": x["text"] + f" The sequence has {letters} unclear {'letter' if letters == 1 else 'letters'} (not A, C, G or T) in this gene, so the fault may be in the sequence and not in the plasmid."}
        # what a base change does to an origin is told only with a source
        elif x["kind"] == "difference" and cards.get(x["slug"], {}).get("feature_type") == "rep_origin" and not x.get("source") and x["tone"] != "check":
            x |= {"minor": True, "score": min(x["score"], 30)}


def _mark_relatives(rec) -> None:
    """The features that turned out to be relatives of their part say so, unless the name tells how much differs."""
    for f in [f for f in rec.features if f.qualifiers.pop("like", None)]:
        label = str(f.qualifiers["label"][0])
        if not re.search(r"\([0-9]+ changes\)", label):
            set_label(rec, f, f"{label.replace(' [another form]', '')} [a relative]")


def _open_before(rec, cards: dict, left: list, finds: list[dict], ahead: list[dict]) -> list[dict]:
    """Genes whose reading frame is open from a start codon in front of their own."""
    out, n = [], len(rec.seq)
    for g in left:
        at = g.get("opens") or 0
        if not at or g.get("marker") or re.search(r"\bMob\b|\bRep[A-Z]?\b", g["into"]):
            continue
        # the second half of a protein turned round (circularly permuted) stands before the first
        if any("circularly permuted" in x["title"] and x["start"] - 1500 <= g["end"] <= x["end"] for x in finds):
            continue
        if any(x["start"] <= end <= x["end"] for x in ahead for end in (g["start"], g["end"])):
            continue
        # an ATG inside a promoter or an origin starts nothing
        if any(a <= at <= b for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") in ("promoter", "rep_origin") for a, b in [bounds(f, n)]):
            continue
        slug = next((slug_of(f) for f in top_parts(rec) if _names(cards.get(slug_of(f), {}), slug_of(f)) == g["into"]), "")
        out.append(finding("open_before", slug, g["start"], g["end"], f"The reading frame is open before {g['into']}",
                           f"{g['into']} has its own start codon, but its reading frame is already open from a start codon at {at:,}.", 36, minor=True, tone="check"))
    return out


def _no_origin(rec, own: list, cards: dict) -> list[dict]:
    if rec.annotations.get("topology") != "circular" or len(rec.seq) < 1500 or any(cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" for f in rec.features) \
            or any(f.type == "rep_origin" or re.search(r"\b(ori|rep)", own_label(f), re.I) for f in own):
        return []
    return [finding("no_origin", "", 1, len(rec.seq), "No origin of replication found",
                    "None of the catalog's origins is in this sequence. The sequence may be incomplete, or its origin may be one the catalog does not have.", 41)]


def _facts(rec, cards: dict, finds: list[dict]) -> dict:
    """The origins and markers. A copy number measured for an origin is not one for a copy of it that differs in ten places."""
    facts = profile(rec, cards)
    far = {_names(cards.get(x["slug"], {}), x["slug"]) for x in finds if x["kind"] == "difference" and (m := re.search(r"with (\d+) ", x["title"])) and int(m[1]) >= 10}
    return {**facts, "copies": [m for m in facts["copies"] if m["origin"] not in far]}


def _most_important_first(finds: list[dict]) -> list[dict]:
    """Warnings, then at most two of one kind, so that the list stays varied. Everything else is minor: told on the card of its part only."""
    main, minor, counts = [], [], {}
    for x in sorted(finds, key=lambda x: -x["score"]):
        counts[x["kind"]] = counts.get(x["kind"], 0) + (not x["minor"])
        shown = not x["minor"] and (x["tone"] == "check" or len(main) < MAX_FINDINGS and counts[x["kind"]] <= 2)
        (main if shown else minor).append({**x, "minor": not shown})
    return main + minor
