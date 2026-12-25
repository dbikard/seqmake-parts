"""Where a plasmid replicates, what selects for it, and the stories told beside the map."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import piece_range
from seqmake.annotate.qualifiers import is_minor

from record import (
    _NOT_A_REPLICON, _cells, _label, _names, _overlap, _size, bounds, is_piece_of_part, slug_of, spans, top_parts)


_HOST = {"e_coli": "E. coli", "bacteria": "other bacteria", "s_cerevisiae": "S. cerevisiae",
         "yeast": "yeast", "mammalian": "mammalian cells", "plants": "plants", "insect": "insect cells"}


def _leads_to(promoter, gene, n: int, most: int = 1000) -> bool:
    """The promoter reads towards the gene and ends at most ``most`` bp before it."""
    if promoter.location.strand != gene.location.strand:
        return False
    (a, b), (c, d) = bounds(promoter, n), bounds(gene, n)
    return ((c - b if gene.location.strand == 1 else a - d) % n) <= most


# origins that work only with their own replication protein
_HELPED = {"RK2_oriV": "trfA", "pWV01_ori": "repA_pWV01|repA_pSH71", "pBBR1_oriV": "pBBR1_Rep", "pVS1_oriV": "pVS1_RepA", "pJV1_ori": "pJV1_Rep", "RSF1010_oriV": "RSF1010_RepA"}


def _has_core(g) -> bool:
    """A piece that drives the gene as the whole promoter does: the first 46 bases of EM7 hold both boxes and the start
    of the RNA, and the SV40 promoter works with one of its two 72 bp repeats."""
    span = piece_range(_label(g)) or (99, 0)
    return slug_of(g) == "PEM7" and span[0] <= 2 and span[1] >= 46 or slug_of(g).startswith("PSV40") and span[0] <= 150 and span[1] >= 320


def _selected(rec, f, c: dict, cards: dict) -> list[str] | None:
    """The kinds of cell in which this copy of a resistance gene selects; empty when that is
    not known, None when it is no marker here (cat as a reporter)."""
    n, own = len(rec.seq), _cells(c)
    promoters = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") == "promoter" and (not is_piece_of_part(g, cards) or _has_core(g))
                 and not re.match(r"P?T7|P?T3|P?SP6", slug_of(g))         # read by a phage's polymerase only
                 and (slug_of(g) != "CMV" or "TATATAAGCAGAGCT" in str(g.extract(rec.seq)).upper())]     # without its TATA box it is an enhancer
    near = [g for g in promoters if _leads_to(g, f, n, 300)]
    if own == ["bacteria"] and re.match("cat|CmR", slug_of(f)) and "bacteria" not in {x for g in near for x in _cells(cards[slug_of(g)])} \
            and any(re.search("poly_?A|SV40_PA", slug_of(g)) and _leads_to(f, g, n, 1200) for g in top_parts(rec)):
        return None
    if own == ["bacteria"] and re.match("cat|CmR", slug_of(f)) and not near:
        # no promoter of the catalog and no ribosome binding site in front of it: a cassette for other cells (Toxoplasma)
        s, e = bounds(f, n)
        ring = str(rec.seq).upper() * 2
        front = ring[n + s - 26:n + s - 1] if f.location.strand != -1 else ring[e:e + 25][::-1].translate(str.maketrans("ACGT", "TGCA"))
        if len(front) == 25 and not re.search("AGGA|GGAG|GAGG|AAGG", front):
            return []
    if any(slug_of(g) == "PpHIS4" for g in top_parts(rec)) and slug_of(f).startswith("kanR_Tn903"):
        return []                       # it also selects Pichia with many copies
    if own == ["mammalian cells"] and any(_cells(cards[slug_of(g)]) == ["insect cells"] for g in promoters):
        return []                       # vectors of fly cells use the same genes
    if own == ["mammalian cells"] and not any("mammalian cells" in _cells(cards[slug_of(g)]) for g in promoters):
        return []                       # trypanosomes, algae and others are selected with the same genes
    # (no intron parts a gene of bacteria from its promoter; the SV40 promoter may stand between them)
    here = {x for g in promoters if _leads_to(g, f, n) for x in _cells(cards[slug_of(g)]) if x != "bacteria" or _leads_to(g, f, n, 600)}
    if near and "plants" not in own and all(_cells(cards[slug_of(g)]) == ["plants"] for g in near):
        return ["plants"]
    told = [x for x in own if x in here]
    if own and "bacteria" not in own and any(slug_of(g) == "PEM7" for g in near):
        # EM7 is put in front of a resistance gene to select in E. coli as well: when the other promoter is not known, say nothing
        told = ["bacteria", *told] if told else []
        if not told:
            return []
    if not told:
        if near and here and "bacteria" not in here:
            return sorted(here)         # behind a promoter of other cells the gene selects those
        if near and own != ["bacteria"]:
            return []                   # a promoter whose cells are not known
        if len(own) > 1:                # it works in several kinds of cell, and nothing here says in which
            return ["?"] if "bacteria" in own else []
        told = own
    if "plants" in told and len(told) > 1 and _transferred(f, rec, cards) is False:
        told = [x for x in told if x != "plants"]
    return told


# the stretch of an origin that replicates on its own, as its page gives it
_CORES = {"R6Kgamma_ori": (5, 281)}


def replicates(f, cards: dict) -> bool:
    """A whole origin, or a piece that holds the origin's whole core."""
    if not is_piece_of_part(f, cards):
        return True
    core, span = _CORES.get(slug_of(f)), piece_range(str(f.qualifiers["label"][0]))
    return bool(core and span and span[0] <= core[0] + 3 and span[1] >= core[1])


def profile(rec, cards: dict) -> dict:
    """Where it replicates and what selects for it, from whole parts only."""
    hosts, origins, markers, copies, selects = [], [], [], [], {}
    present = {slug_of(f) for f in top_parts(rec) if not is_piece_of_part(f, cards)}
    for f in top_parts(rec):
        if not replicates(f, cards) or (is_minor(f) and f.type == "rep_origin"):
            continue
        slug = slug_of(f)
        c = cards.get(slug, {})
        if getattr(f, "qualifiers", {}).get("unread"):
            continue
        if re.search(r"\[(frame broken|stop codon)\]", _label(f)) and "frame" not in (c.get("forms") or {}):
            continue
        # nor does a resistance gene select that lacks ten residues or more of its protein
        if c.get("marker") and (m := re.search(r"\[without ([\d, -]+)\]", _label(f))) and sum(int(b) - int(a) + 1 for a, b in re.findall(r"(\d+)-(\d+)", m[1])) >= 10:
            continue
        name = _names(c, slug)
        if slug in _HELPED and not any(re.match(_HELPED[slug], x) for x in present):
            continue                    # it does nothing without its replication protein
        if c.get("host_name") and (c.get("feature_type") != "rep_origin" or not c.get("hosts")) and c["host_name"] not in hosts:
            hosts.append(c["host_name"])        # a replication protein that says where the plasmid lives
        related = "related" in getattr(f, "qualifiers", {})
        if related:
            name = f"an origin related to the {name}"
        if (c.get("feature_type") == "rep_origin" or slug.startswith("CEN")) \
                and not _NOT_A_REPLICON.match(slug):
            if name not in origins:
                origins.append(name)
                if slug == "pSa_ori":
                    continue            # measured with its own repA, which the catalog does not have
                # a value measured with rop is not one for a plasmid that lost it
                fits = [m for m in c.get("copies") or [] if not related and present.issuperset(m["with"]) and present.isdisjoint(m["without"])]
                copies += [{**m, "origin": name, "slug": slug} for m in fits[:1]]
                # a replication protein with a changed residue may set another copy number
                if not re.match("pUC|ColE1|p15A|CloDF|RSF_ori|ColA", slug) and any(
                        re.match("rep|Rep|trfA|RSF1010_Rep|pir", slug_of(g)) and "[" in _label(g) for g in top_parts(rec)):
                    copies = [m for m in copies if m["origin"] != name]
            for h in c.get("hosts", []):
                if slug == "pSa_ori":
                    continue            # only with the RepA of a helper plasmid, as ``needs`` tells
                where = c.get("host_name") if h == "bacteria" and c.get("host_name") else _HOST.get(h)
                if where and where not in hosts:
                    hosts.append(where)
        # a gene fused to a Gateway site has lost its own start, and its promoter
        if c.get("marker") and not is_piece_of_part(f, cards) and any(slug_of(g).startswith("Gateway_att") and _overlap(f, g) >= 10 for g in top_parts(rec)):
            continue
        if c.get("marker") and (told := _selected(rec, f, c, cards)) is not None:
            if c["marker"] not in markers:
                markers.append(c["marker"])
                selects[c["marker"]] = told
            else:                       # a second copy, behind another promoter
                was = selects[c["marker"]]
                selects[c["marker"]] = [*was, *(x for x in told if x not in was)] if was and told else []
        if c.get("lacks") and name not in markers:
            markers.append(name)
            # the notes name the cells when they are not yeast ("Aspergillus, without uracil")
            # without its own start codon it is read from the gene in front of it: a reporter, or behind another promoter
            fused = _size(f) >= 300 and str(f.extract(rec.seq)[:3]).upper() != "ATG"
            # in a plasmid with nothing else for yeast it is a marker of E. coli mutants (one-hybrid reporters), or for integration
            if ", without " not in c["lacks"] and not any("yeast" in _cells(d) for g in top_parts(rec) if slug_of(g) != slug and not (d := cards.get(slug_of(g), {})).get("lacks")):
                fused = True
            # behind another promoter these two are the reporters of one-hybrid and two-hybrid plasmids
            own = {"HIS3": "HIS3_promoter", "URA3": "PURA3"}.get(slug)
            if own and not any(slug_of(g).startswith(own) and _leads_to(g, f, len(rec.seq), 300) for g in top_parts(rec)):
                fused = True
            selects[name] = [] if fused else [c["lacks"] if ", without " in c["lacks"] else f"yeast, without {c['lacks']}"]
    # each was measured alone: beside an origin that makes more copies the lower number does not hold
    if any(re.match("pUC|ColE1|p15A|CloDF|RSF_ori", m["slug"]) for m in copies):
        both = any(m["slug"].startswith("RSF1010") for m in copies)
        copies = [m for m in copies if not re.match("RK2|pBBR1|RSF1010", m["slug"]) and not (both and re.match("p15A|CloDF|RSF_ori", m["slug"]))]
    # the only gene that can select the plasmid in E. coli does so
    open_ = [k for k, v in selects.items() if "?" in v]
    alone = len(open_) == 1 and "E. coli" in hosts and not any("bacteria" in v for v in selects.values())
    for k in open_:
        selects[k] = [x for x in selects[k] if x != "?"] or (["bacteria"] if alone else [])
    # a plasmid of E. coli is selected there by one of its genes: when none is known to do it, say nothing of cells
    if "E. coli" in hosts and markers and not any("bacteria" in x for x in selects.values()):
        selects = {k: (v if v and ", without " in v[0] else []) for k, v in selects.items()}
    return {"replicates_in": hosts, "origins": origins, "copies": copies, "markers": markers, "selects": selects}


def _closed(f, rec, cards: dict) -> bool:
    """A stop codon stands before this tag in its frame, with no start codon in between, and no intron may skip it."""
    if any(cards.get(slug_of(g), {}).get("feature_type") == "intron" or g.type == "intron" for g in rec.features):
        return False
    n, st, (s, e) = len(rec.seq), f.location.strand, bounds(f, len(rec.seq))
    if st not in (1, -1) or s > e:
        return False
    ring = rec.seq + rec.seq if rec.annotations.get("topology") == "circular" else rec.seq
    text = ring[:n + s - 1] if len(ring) > n and st == 1 else ring[:s - 1] if st == 1 else ring[e:].reverse_complement()
    text = str(text).upper()[-3000:]
    for i in range(len(text) - 3, -1, -3):
        if text[i:i + 3] in ("ATG", "GTG", "TTG"):
            return False
        if text[i:i + 3] in ("TAA", "TAG", "TGA"):
            return True
    return False


def stories_for(rec, stories: dict, cards: dict) -> list[dict]:
    """The sourced stories of the whole parts on this plasmid, once each: what sets it apart
    first (its genes), then the markers and origins that many plasmids share, then promoters
    and the rest, small sites last."""
    def rank(f):
        c = cards.get(slug_of(f), {})
        kind = c.get("part_type", "")
        # lacI and the like serve the backbone; a gene that is not a marker is why the plasmid was made
        first = 1 if c.get("marker") or f.type == "rep_origin" or slug_of(f) in ("lacI", "lacIq", "lacZalpha", "rop") \
            else 0 if c.get("feature_type") == "CDS" else 2
        return (3 if kind == "operator" or _size(f) < 25 else first, min(spans(f)))
    out, seen = [], set()
    for f in sorted(top_parts(rec), key=rank):
        slug = slug_of(f)
        st = stories.get(slug)
        if not st or is_piece_of_part(f, cards) or st["key"] in seen or f.qualifiers.get("unfused") or f.qualifiers.get("related"):
            continue
        # the first residues of a whole lacZ gene are no fragment for blue/white screening
        if st["key"] == "lacZalpha" and any(g is not f and _size(g) > 2500 and slug_of(g).startswith("lacZ") and _overlap(f, g) >= 0.9 * _size(f) for g in top_parts(rec)):
            continue
        # nor is there a tag to tell of where nothing translates it
        if f.type == "protein_domain" and _size(f) <= 135 and _closed(f, rec, cards):
            continue
        # one end of Tn5 stands in every vector with its kanamycin gene: only a pair is a transposon
        if slug == "Tn5_inside_end" and sum(slug_of(g).startswith("Tn5") for g in top_parts(rec)) < 2:
            continue
        seen.add(st["key"])
        # the story of a family is headed by its common name only over a part that goes by it: the CMV enhancer is no CMV promoter
        head = st["common_name"] if slug in st.get("names", [slug]) else cards.get(slug, {}).get("name") or st["common_name"]
        out.append({**st, "slug": slug, "common_name": head})
    return out


def _transferred(f, rec, cards: dict) -> bool | None:
    """Between the T-DNA borders, on the side without a bacterial origin; None without two borders."""
    n = len(rec.seq)
    rb = [bounds(g, n)[0] for g in top_parts(rec) if slug_of(g).startswith("T-DNA_right_border") and not is_piece_of_part(g, cards)]
    lb = [bounds(g, n)[0] for g in top_parts(rec) if slug_of(g).startswith("T-DNA_left_border") and not is_piece_of_part(g, cards)]
    origins = [bounds(g, n)[0] for g in top_parts(rec) if g.type == "rep_origin" and "bacteria" in " ".join(cards.get(slug_of(g), {}).get("hosts", []) + ["bacteria"])
               and not _NOT_A_REPLICON.match(slug_of(g)) and not is_piece_of_part(g, cards)]
    if len(rb) != 1 or len(lb) != 1 or not origins:
        return None
    a, b = min(rb[0], lb[0]), max(rb[0], lb[0])
    inner = [a < x < b for x in origins]
    if len(set(inner)) > 1:
        return None
    return (a < bounds(f, n)[0] < b) != inner[0]
