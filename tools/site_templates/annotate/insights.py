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

from seqmake.annotate.orf_detect import detect_orfs

from record import paper_numbers, _join
from findings import _changes_of_piece
from record import _label, _names, piece_range, _overlap, _size, bounds, own_label, rename, slug_of, top_parts
from compare import map_check
from facts import profile, stories_for
from naming import (
    clean_joints, defined_variants, drop_inner_relatives, drop_outmatched, exact_parent, same_ten_box, join_pieces, lox_arms, exact_sibling, nearest_sibling, fill_fusions, leading_piece, not_split, reverse_tet, without_its_change, whole_inside_piece,
    full_names, halves_of_b0015, lead_with_the_protein, most_alike, name_changes, near_elements, nearest_part,
    one_name_per_gene, plain_children, right_gateway_sites, chance_sites, longest_run_names, lox_inside, natural_kin, trc_not_tac, true_names, whole_relatives)
from genes import (
    complete_domains, cut_tails, exon_chains, missed_proteins, only_ends, permuted, permuted_core, whole_after_all, shortened_genes, spliced_genes, trim_pieces, true_starts,
    whole_genes, without_introns)
from stretches import coat_hairpins, rows_of_sites, short_gaps, silencing_hairpin, unexplained
from findings import (
    broken_markers, differences, hairpin, held_in_the_er, other_replicon, other_markers, said_ts, broken_promises, another_code, pieces, turned_glows, repeats, unfused_tags,
    unread_markers)
from tidying import (
    drop_scraps, eight_histidines, without_its_introns, clean_ends, closer_piece, fitting_form, sister_promoter, grow_pieces, read_pieces, joints, other_cloning_site, part_of_another, piece_of_a_neighbour, flag_variants, longer_promoter, told_inside, lost_sites, natural_histidines, one_row_of_uas, other_origins, tidy, waiting_tags)


MAX_FINDINGS = 5


def insights(rec, own: list, cards: dict, stories: dict, seqs: dict | None = None) -> dict:
    import check
    import design as D
    seqs = dict(seqs or {})
    core = (seqs.pop("cpEGFP", None) or ("", ""))[1].rstrip("*")      # drawn by permuted_core alone
    # a piece the engine names after the part it is, but links to a longer one that holds it
    named = {c.get("name"): s for s, c in cards.items()}
    for f in top_parts(rec):
        base, span = re.sub(r" \(\d+-\d+\).*$", "", _label(f)), piece_range(_label(f))
        to = named.get(base)
        if span and to and to != slug_of(f) and str(f.extract(rec.seq)).upper() == (seqs.get(to) or ("",))[0].partition("|")[0].upper()[span[0] - 1:span[1]]:
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + to if str(x).endswith("/" + slug_of(f)) else x for x in f.qualifiers.get("db_xref", [])]
    near_elements(rec, cards, seqs or {})
    # a Kozak sequence starts proteins: inside a gene of the other strand it is chance
    # and inside one of its own strand too, unless it is where a protein of a fusion starts
    genes = [g for g in [*own, *top_parts(rec)] if g.location is not None and _size(g) >= 300 and (g.type == "CDS" or cards.get(slug_of(g), {}).get("coding"))]
    n = len(rec.seq)
    first = lambda g: bounds(g, n)[0] if g.location.strand != -1 else bounds(g, n)[1]
    rec.features = [f for f in rec.features if not ("kozak" in slug_of(f).lower() and any(
        _overlap(f, g) == _size(f) and (g.location.strand == -f.location.strand or slug_of(g) and abs(first(f) - first(g)) > 12
                                           or not slug_of(g) and g.type == "CDS" and not any(h.location.strand == f.location.strand and abs(first(f) - first(h)) <= 12 for h in genes)) for g in genes))]
    # and one that no protein starts at is chance as well
    def opens(f):
        s, e = bounds(f, n)
        ring = rec.seq + rec.seq + rec.seq
        text = ring[n + s - 1:n + s + 3000] if f.location.strand != -1 else ring[n + e - 3000:n + e].reverse_complement()
        read = str(text)
        at = [i for i in range(_size(f) + 4) if read[i:i + 3].upper() == "ATG"]
        # a hundred codons open in front of it, and no known part begins there: it lies inside a gene
        ahead = ring[2 * n + e - 3000:2 * n + e] if f.location.strand != -1 else ring[n + s - 1:n + s + 2999].reverse_complement()
        edge = len(ahead) - _size(f)
        if at and n >= 3000 and not any(g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 16 for g in genes if slug_of(g)):
            stop = edge + at[0]
            if "*" not in str(ahead[max(stop - 300, 0):stop].translate()):
                return False
        return any(len(str(text[i:i + (len(text) - i) // 3 * 3].translate()).partition("*")[0]) >= 60 for i in at) \
            or any(g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 16 for g in genes)
    rec.features = [f for f in rec.features if "kozak" not in slug_of(f).lower() or opens(f)]
    # nor inside a much longer reading frame of the other strand, unless a known protein starts there
    if any("kozak" in slug_of(f).lower() for f in rec.features):
        long = [o for o in detect_orfs(rec, min_length_aa=300, start_codons={"ATG"}).orfs]
        def drowned(f):
            s, e = bounds(f, n)
            if s > e or any(g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 16 for g in genes if slug_of(g)):
                return False
            within = lambda o: any(a <= s - 1 and e <= b for a, b in (o.segments or [(o.start, o.end)]))
            # CCATGG reads the same on both strands: the longer frame that starts there is the gene
            within_ = lambda o: within(o) or (s - 1 <= o.start <= e if o.strand == 1 else s - 1 <= o.end <= e)
            mine = max((o.length_aa for o in long if o.strand == f.location.strand and min(abs((o.start if o.strand == 1 else n - o.end) - (s - 1 if o.strand == 1 else n - e)), n) <= 16), default=300)
            return any(o.strand != f.location.strand and within_(o) and o.length_aa > 2 * mine for o in long)
        rec.features = [f for f in rec.features if "kozak" not in slug_of(f).lower() or not drowned(f)]
    # CCATGG reads the same on both strands: of the two start codons, the one with the longer frame behind it counts
    def other_way(f):
        if any(slug_of(g) and g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 16 for g in genes):
            return False
        s, e = bounds(f, n)
        ring, m = rec.seq + rec.seq + rec.seq, n + s - 1
        size = (e - s) % n + 1
        spots = [i for i in range(m - 3, m + size + 1) if str(ring[i:i + 4]).upper() == "CATG"]
        open_ = lambda x: len(str(x[:len(x) // 3 * 3].translate()).partition("*")[0])
        def longer(i):
            plus, minus = open_(ring[i + 1:i + 1 + min(n, 9000)]), open_(ring[max(0, i + 3 - min(n, 9000)):i + 3].reverse_complement())
            return minus > 2 * plus if f.location.strand == 1 else plus > 2 * minus
        return bool(spots) and all(longer(i) for i in spots)
    rec.features = [f for f in rec.features if "kozak" not in slug_of(f).lower() or not other_way(f)]
    # nor does a protein start well inside an exon the file marks, unless a known one does
    exons = [x for x in own if x.type == "exon" and x.location is not None]
    rec.features = [f for f in rec.features if "kozak" not in slug_of(f).lower() or not any(
        x.location.strand == f.location.strand and _overlap(f, x) == _size(f) and abs(first(f) - first(x)) > 12 for x in exons)
        or any(slug_of(g) and g.location.strand == f.location.strand and abs(first(f) - first(g)) <= 12 for g in genes)]
    # the changed bases of one that is gone go with it
    left = {str(f.qualifiers["label"][0]) for f in rec.features if "kozak" in slug_of(f).lower()}
    rec.features = [f for f in rec.features if not any("Kozak" in str(x) and str(x) not in left for x in f.qualifiers.get("parent", []))]
    missed_proteins(rec, cards, seqs or {})
    check.open_fronts(rec, cards, seqs or {})
    proven = check.before_naming(rec, own, cards, seqs or {})
    waiting_tags(rec, cards, seqs or {})
    drop_outmatched(rec, cards)
    defined_variants(rec, cards, seqs or {})
    split = proven + exon_chains(rec, cards, seqs or {})
    whole = whole_genes(rec, cards, seqs or {})
    split += spliced_genes(rec, cards, seqs or {})
    whole += trim_pieces(rec, cards, seqs or {})
    whole += shortened_genes(rec, cards, seqs or {})
    without_its_introns(rec, cards, seqs or {})
    permuted_core(rec, cards, core)
    turned = permuted(rec, cards, seqs or {})
    whole = [x for x in whole if x["kind"] != "split" or x["slug"] not in {t["slug"] for t in turned}] + turned[:1]
    whole_after_all(rec, cards, seqs or {})
    natural_histidines(rec, cards)
    complete_domains(rec, cards, seqs or {})
    right_gateway_sites(rec, cards, seqs or {})
    name_changes(rec, cards, seqs or {})
    only_ends(rec, cards, seqs or {})
    without_introns(rec, cards)
    gone = nearest_part(rec, cards, seqs or {})
    whole = [x for x in whole if not (x["title"].startswith(("Another form of", "A relative of")) and x["slug"] in gone)]
    clean_joints(rec, cards, seqs or {})
    whole_relatives(rec, cards, seqs or {})
    named = true_names(rec, cards, seqs or {})
    one_name_per_gene(rec, cards, seqs or {})
    drawn = {slug_of(f) for f in top_parts(rec)}
    named = [x for i, x in enumerate(named) if not any(x["title"] == y["title"] and abs(x["end"] - y["end"]) < 30 for y in named[:i])]
    whole = [x for x in whole if x["slug"] in drawn]
    cut_tails(rec, seqs or {})
    drop_inner_relatives(rec, cards)
    halves_of_b0015(rec, cards, seqs or {})
    exact_sibling(rec, cards, seqs or {})
    trc_not_tac(rec, cards, seqs or {})
    longest_run_names(rec, cards, seqs or {})
    chance_sites(rec, cards)
    changed, lacking = most_alike(rec, cards, seqs or {})
    still = {slug_of(f) for f in top_parts(rec)}
    named = [x for x in named if x["slug"] not in changed or x["slug"] in still]
    whole = [x for x in whole if x["slug"] not in changed or x["slug"] in still] + lacking
    check.after_naming(rec, own, cards, seqs or {})
    nearest_sibling(rec, cards, seqs or {})
    lox_arms(rec, cards, seqs or {})
    exact_parent(rec, cards, seqs or {})
    same_ten_box(rec, cards, seqs or {})
    named += without_its_change(rec, cards)
    whole = [x for x in whole if not x["title"].startswith(("Another form of", "A relative of")) or any(slug_of(f) == x["slug"] and "[another form]" in _label(f) for f in top_parts(rec))]
    full_names(rec, cards)
    true_starts(rec, cards, own)
    fill_fusions(rec, cards)
    leading_piece(rec, cards)
    not_split(rec, cards)
    plain_children(rec, cards, seqs or {})
    lost_sites(rec, cards, seqs or {})
    eight_histidines(rec)
    for f in rec.features:              # "...(4 dropped)..." reads as if something were lost
        for k in ("label", "parent"):
            if f.qualifiers.get(k):
                f.qualifiers[k] = [re.sub(r"-?\.{3}\(\d+ dropped\)\.{3}-?", "-…-", re.sub(r"( \([^()]+\))\1$", r"\1", str(x))) for x in f.qualifiers[k]]
    lead_with_the_protein(rec, cards)
    guides = D.guides(rec, cards)
    part_of_another(rec, cards, seqs or {})
    flag_variants(rec, cards)
    longer_promoter(rec, cards, seqs or {})
    told_inside(rec, cards, seqs or {})
    other_cloning_site(rec, cards, seqs or {})
    piece_of_a_neighbour(rec, cards, seqs or {})
    read_pieces(rec, cards, seqs or {})
    grow_pieces(rec, cards, seqs or {})
    join_pieces(rec, cards, seqs or {})
    whole_inside_piece(rec, cards, seqs or {})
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
    if gone := closer_piece(rec, cards):
        whole = [x for x in whole if (x["slug"], x["start"]) not in gone]
    clean_ends(rec, cards, seqs or {})
    sister_promoter(rec, cards, seqs or {})
    fitting_form(rec, cards, seqs or {})
    joints(rec, cards)
    drop_scraps(rec, cards)
    other_origins(rec, cards)
    one_row_of_uas(rec)
    for f in top_parts(rec):            # the file's gene starts further up, in the same frame: ours is not its beginning
        s, e = bounds(f, len(rec.seq))
        key = (slug_of(f), e if f.location.strand == 1 else s)
        if key in rec.annotations.get("starts", {}) and any(
                g.type == "CDS" and g.location is not None and g.location.strand == f.location.strand and _size(g) > _size(f) + 30 and _overlap(f, g) >= 0.95 * _size(f)
                and ((s - bounds(g, len(rec.seq))[0]) if f.location.strand == 1 else (bounds(g, len(rec.seq))[1] - e)) % 3 == 0 for g in own):
            del rec.annotations["starts"][key]
    left = unexplained(rec, own, cards, guides)
    trim_pieces(rec, cards, seqs or {}, halves=False)       # those that got their name on the way
    broken = broken_markers(rec, cards, own, seqs)
    broken += [x for x in unread_markers(rec, cards) if x["slug"] not in {b["slug"] for b in broken}]
    taken = {f["slug"] for f in broken}
    finds = unfused_tags(rec, cards) + split + broken + whole + named + D.empty_sites(rec, guides) + D.needs(rec, cards) + (D.switches(rec, cards) or D.floxed(rec, cards)) + D.unequal_itrs(rec, cards) + held_in_the_er(rec, cards) + D.tet_promoters(rec, cards) + D.joined_att(rec, cards) \
        + silencing_hairpin(rec) + (hairpin(rec, cards) or repeats(rec, cards)) + differences(rec, cards, seqs) + other_replicon(rec, own, cards) + other_markers(rec, own, cards, seqs) \
        + [p for p in pieces(rec, cards, seqs or {}) if p["slug"] not in taken]
    # a copy that turned out to be a published relative is that one, not the part with another beginning
    finds = [x for x in finds if not ("another beginning" in x["title"] and any(y["kind"] == "named" and y["slug"] == x["slug"] and abs(y["end"] - x["end"]) < 30 for y in finds))]
    natural_kin(rec, cards, seqs or {}, finds)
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
    for f in finds:                     # what a base change does to an origin is told only with a source
        if f["kind"] == "difference" and cards.get(f["slug"], {}).get("feature_type") == "rep_origin" and not f.get("source") and f["tone"] != "check":
            f |= {"minor": True, "score": min(f["score"], 30)}
    reverse_tet(rec, cards, finds)
    tidy(rec, cards)
    for f in [f for f in rec.features if f.qualifiers.pop("like", None)]:
        old = str(f.qualifiers["label"][0])
        new = f"{re.sub(r' [(][0-9]+ changes[)]', '', old.replace(' [another form]', ''))} [a relative]"
        for g in rec.features:
            if old in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]
    check, unmatched = map_check(rec, own, cards)
    for g in left:
        at = g.get("opens") or 0        # an ATG inside a promoter or an origin starts nothing
        # the second half of a protein turned round (circularly permuted) stands before the first
        turned = any("circularly permuted" in f["title"] and f["start"] - 1500 <= g["end"] <= f["end"] for f in finds)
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
    if any(re.match(r"(?:Cre|Flp|Dre) (?:turns .* into the direction|removes a stop)", f["title"]) for f in finds):
        for f in finds:                 # the activator alone makes nothing of a gene that stands the wrong way round
            if "Tet operators" in f["title"]:
                f["text"] += " A recombinase has to act on this plasmid first, too."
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
