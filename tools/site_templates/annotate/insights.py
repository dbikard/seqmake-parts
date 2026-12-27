"""What the annotation page tells a visitor about their plasmid beyond the map:
pieces of known parts, differences from the catalog's sequence, which DNA is
still unexplained, what is worth checking, and how the file's own annotation
compares. Pure functions over an annotated SeqRecord: no network, no catalog
access beyond the ``cards`` passed in (slug -> the facts of build_site.part_card).

Every statement here is computed from the sequence and the annotation. What a
part *is* or who made it comes from the sourced stories, never from this module.
A finding is a dict: kind, tone ("found" | "check"), title, text, start, end
(1-based inclusive; start > end wraps the origin), slug, score.
"""
from __future__ import annotations

import re


from record import paper_numbers, _join
from findings import _changes_of_piece
from record import _label, _names, piece_range, _overlap, _size, bounds, own_label, rename, slug_of, top_parts
from compare import map_check
from facts import profile, stories_for
from naming import changes_in_fusions, full_names, lead_with_the_protein, lox_inside, name_by_what_fills_it, name_stretches, plain_children, published_names, reverse_tet, without_its_change
from genes import exon_chains, same_colour_in_exons, spliced_genes, whole_genes
from stretches import coat_hairpins, rows_of_sites, short_gaps, silencing_hairpin, unexplained
from findings import (
    broken_markers, differences, hairpin, held_in_the_er, other_replicon, other_markers, said_ts, broken_promises, another_code, pieces, turned_glows, repeats, unfused_tags,
    unread_markers)
from tidying import marks_that_hold, eight_histidines, other_origins, starts_a_protein, tidy, waiting_tags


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
                            f"Translation from there makes a longer protein that begins with {begin[:24]}{'\u2026' if len(begin) > 24 else ''}. Keep these bases if you copy the gene."})
    return out


def insights(rec, own: list, cards: dict, stories: dict, seqs: dict | None = None) -> dict:
    import check
    import design as D
    seqs = dict(seqs or {})
    # a piece the engine names after the part it is, but links to a longer one that holds it
    named = {c.get("name"): s for s, c in cards.items()}
    for f in top_parts(rec):
        base, span = re.sub(r" \(\d+-\d+\).*$", "", _label(f)), piece_range(_label(f))
        to = named.get(base)
        if span and to and to != slug_of(f) and str(f.extract(rec.seq)).upper() == (seqs.get(to) or ("",))[0].partition("|")[0].upper()[span[0] - 1:span[1]]:
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + to if str(x).endswith("/" + slug_of(f)) else x for x in f.qualifiers.get("db_xref", [])]
    starts_a_protein(rec, own, cards)
    proven = check.before_naming(rec, own, cards, seqs or {})
    waiting_tags(rec, cards, seqs or {})
    same_colour_in_exons(rec, cards, seqs or {})
    split = proven + exon_chains(rec, cards, seqs or {})
    whole = whole_genes(rec, cards, seqs or {})
    split += spliced_genes(rec, cards, seqs or {})
    drawn = {slug_of(f) for f in top_parts(rec)}
    whole = [x for x in whole if x["slug"] in drawn]
    named = published_names(rec, cards, seqs) + without_its_change(rec, cards)
    check.after_naming(rec, own, cards, seqs or {})
    whole = [x for x in whole if not x["title"].startswith(("Another form of", "A relative of")) or any(slug_of(f) == x["slug"] and "[another form]" in _label(f) for f in top_parts(rec))]
    full_names(rec, cards)
    plain_children(rec, cards, seqs or {})
    eight_histidines(rec)
    for f in rec.features:              # "...(4 dropped)..." reads as if something were lost
        for k in ("label", "parent"):
            if f.qualifiers.get(k):
                f.qualifiers[k] = [re.sub(r"-?\.{3}\(\d+ dropped\)\.{3}-?", "-…-", re.sub(r"( \([^()]+\))\1$", r"\1", str(x))) for x in f.qualifiers[k]]
    marks_that_hold(rec)
    lead_with_the_protein(rec, cards)
    guides = D.guides(rec, cards)
    for x in whole:                     # where the two parts of a gene are, as far as they reach now
        two = [(piece_range(_label(f)), bounds(f, len(rec.seq))) for f in top_parts(rec) if x["kind"] == "split" and slug_of(f) == x["slug"] and piece_range(_label(f))]
        if len(two) == 2 and all((r[0] - 1) % 3 == 0 for r, _ in two):
            (r1, (a1, b1)), (r2, (a2, b2)) = sorted(two)
            x["text"] = re.sub(r"^Its residues .*? are at [\d,\u2013]+, its residues .*? at [\d,\u2013]*\d", f"Its residues {r1[0] // 3 + 1}\u2013{r1[1] // 3} are at {a1:,}\u2013{b1:,}, "
                               f"its residues {r2[0] // 3 + 1}\u2013{r2[1] // 3} at {a2:,}\u2013{b2:,}", x["text"])
            both = [f for f in top_parts(rec) if slug_of(f) == x["slug"] and piece_range(_label(f)) in (r1, r2)]
            said = sorted({t for f in both for t in re.findall(r"\b[A-Z]\d+[A-Z]\b", _changes_of_piece(f, *piece_range(_label(f)), (seqs or {}).get(x["slug"]), rec))}, key=lambda t: int(t[1:-1]))
            if 0 < len(said) <= 5 and "carries" not in x["text"]:       # D10A in the first part of a Cas9
                x["text"] += f" It carries {_join(paper_numbers(said, cards.get(x['slug'], {})) or said)}."
            gap = min((a2 - b1 - 1) % len(rec.seq), (a1 - b2 - 1) % len(rec.seq))
            x["title"] = re.sub(r", [\d,]+ bp apart$", f", {gap:,} bp apart", x["title"])
    other_origins(rec, cards)
    for f in top_parts(rec):            # the file's gene starts further up, in the same frame: ours is not its beginning
        s, e = bounds(f, len(rec.seq))
        key = (slug_of(f), e if f.location.strand == 1 else s)
        if key in rec.annotations.get("starts", {}) and any(
                g.type == "CDS" and g.location is not None and g.location.strand == f.location.strand and _size(g) > _size(f) + 30 and _overlap(f, g) >= 0.95 * _size(f)
                and ((s - bounds(g, len(rec.seq))[0]) if f.location.strand == 1 else (bounds(g, len(rec.seq))[1] - e)) % 3 == 0 for g in own):
            del rec.annotations["starts"][key]
    left = unexplained(rec, own, cards, guides)
    broken = broken_markers(rec, cards, own, seqs)
    broken += [x for x in unread_markers(rec, cards) if x["slug"] not in {b["slug"] for b in broken}]
    taken = {f["slug"] for f in broken}
    finds = unfused_tags(rec, cards) + split + broken + whole + named + D.empty_sites(rec, guides) + D.needs(rec, cards) + (D.switches(rec, cards) or D.floxed(rec, cards)) + D.unequal_itrs(rec, cards) + held_in_the_er(rec, cards) + D.tet_promoters(rec, cards) + D.joined_att(rec, cards) \
        + silencing_hairpin(rec) + (hairpin(rec, cards) or repeats(rec, cards)) + differences(rec, cards, seqs) + other_replicon(rec, own, cards) + other_markers(rec, own, cards, seqs) \
        + [p for p in pieces(rec, cards, seqs or {}) if p["slug"] not in taken]
    reverse_tet(rec, cards, finds)
    turned_glows(rec, cards, finds)
    lox_inside(rec, cards, finds)
    finds += coat_hairpins(rec)
    finds += [x for x in rows_of_sites(rec, left, seqs or {}) if not any(y["kind"] == "repeat" and y["start"] <= x["end"] and x["start"] <= y["end"] for y in finds)]
    finds += said_ts(rec, own, cards, finds) + broken_promises(rec, own, cards, seqs or {})
    # genes written in another code (TGA is a residue in Mycoplasma): what is read here in the usual one is no gene cut short
    mollicute = any(slug_of(f).startswith("oriC_M_mycoides") for f in top_parts(rec))
    if mollicute:
        for f in top_parts(rec):
            if re.search(r" \[(stop codon|frame broken)\]", old := str(f.qualifiers["label"][0])) and f.location.strand in (1, -1):
                dna = str(f.extract(rec.seq)).upper()
                if not {"TAA", "TAG"} & {dna[i:i + 3] for i in range(0, _size(f) - 5, 3)}:
                    rename(rec, f, re.sub(r" \[(stop codon|frame broken)\]", "", old))
    if mollicute or any(another_code(rec, f) for f in own):
        finds = [f for f in finds if f["kind"] not in ("unfused", "broken", "open_before", "spliced", "split")
                 and not (f["kind"] == "piece" and cards.get(f["slug"], {}).get("coding"))]
    # genes of conjugation, left over in many vectors that never use them: no alarm
    for f in finds:
        if f["kind"] == "broken" and f["tone"] == "check" and re.match(r"tra[A-Z]|.*[Mm]ob", f["slug"]):
            f |= {"tone": "found", "minor": True, "score": 30, "text": f["text"].replace(" Worth checking.", "")}
    ring = str(rec.seq).upper() * 2
    for f in finds:                     # a stop codon beside unread letters may be a fault of the sequence, not of the gene
        if f["kind"] == "broken" and f.get("start") and f.get("end"):
            letters = len(re.findall("[^ACGT]", ring[f["start"] - 1:f["end"] + (len(rec.seq) if f["end"] < f["start"] else 0)]))
            if letters:
                f |= {"minor": False, "text": f["text"] + f" The sequence has {letters} unclear {'letter' if letters == 1 else 'letters'} (not A, C, G or T) in this gene, so the fault may be in the sequence and not in the plasmid."}
    for f in finds:                     # what a base change does to an origin is told only with a source
        if f["kind"] == "difference" and cards.get(f["slug"], {}).get("feature_type") == "rep_origin" and not f.get("source") and f["tone"] != "check":
            f |= {"minor": True, "score": min(f["score"], 30)}
    tidy(rec, cards)
    for f in [f for f in rec.features if f.qualifiers.pop("like", None)]:
        old = str(f.qualifiers["label"][0])
        new = f"{re.sub(r' [(][0-9]+ changes[)]', '', old.replace(' [another form]', ''))} [a relative]"
        for g in rec.features:
            if old in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]
    name_by_what_fills_it(rec, cards)
    name_stretches(rec, own, cards)
    changes_in_fusions(rec)
    check, unmatched = map_check(rec, own, cards)
    ahead = kozak_starts(rec, cards)
    finds += ahead
    for g in left:
        at = g.get("opens") or 0        # an ATG inside a promoter or an origin starts nothing
        # the second half of a protein turned round (circularly permuted) stands before the first
        turned = any("circularly permuted" in f["title"] and f["start"] - 1500 <= g["end"] <= f["end"] for f in finds)
        if any(x["start"] <= g["start"] <= x["end"] or x["start"] <= g["end"] <= x["end"] for x in ahead):
            continue
        if at and not turned and not g.get("marker") and not re.search(r"\bMob\b|\bRep[A-Z]?\b", g["into"]) and not any(bounds(x, len(rec.seq))[0] <= at <= bounds(x, len(rec.seq))[1] for x in top_parts(rec)
                                                  if cards.get(slug_of(x), {}).get("feature_type") in ("promoter", "rep_origin")):
            finds.append({"kind": "open_before", "tone": "check", "minor": True, "slug": "", "start": g["start"], "end": g["end"], "score": 36,
                          "title": f"The reading frame is open before {g['into']}",
                          "text": f"{g['into']} has its own start codon, but its reading frame is already open from a start codon at {g['opens']:,}. "
                                  "Translation that starts there makes a longer protein: right if a fusion is what you want."})
    if rec.annotations.get("topology") == "circular" and len(rec.seq) >= 1500 and not any(
            cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" for f in rec.features) and not any(f.type == "rep_origin" for f in own) \
            and not any(re.search(r"\b(ori|rep)", own_label(f), re.I) for f in own):
        finds.append({"kind": "no_origin", "tone": "found", "minor": False, "slug": "", "start": 1, "end": len(rec.seq), "score": 41,
                      "title": "No origin of replication found",
                      "text": "None of the catalog's origins is in this sequence. The sequence may be incomplete, or its origin may be one the catalog does not have."})
    facts = profile(rec, cards)
    # a copy number measured for an origin is not one for a copy of it that differs in ten places
    far = {_names(cards.get(f["slug"], {}), f["slug"]) for f in finds if f["kind"] == "difference" and (m := re.search(r"with (\d+) ", f["title"])) and int(m[1]) >= 10}
    facts["copies"] = [m for m in facts["copies"] if m["origin"] not in far]
    finds.sort(key=lambda f: -f["score"])
    # main: warnings, then at most two of one kind, so the list stays varied.
    # Everything else is kept as minor, behind the page's "Show minor" switch.
    main, minor, counts = [], [], {}
    for f in finds:
        counts[f["kind"]] = counts.get(f["kind"], 0) + (not f["minor"])
        room = f["tone"] == "check" or (len(main) < MAX_FINDINGS and counts[f["kind"]] <= 2)
        (main if room and not f["minor"] else minor).append({**f, "minor": not (room and not f["minor"])})
    return {"findings": main + minor, "unexplained": left[:6], "short_gaps": [g for g in short_gaps(rec, own, guides) if g["start"] not in {x["start"] for x in left[:6]}],
            "profile": facts, "guides": guides, "map_check": check, "unmatched": unmatched,
            "stories": stories_for(rec, stories, cards)}
