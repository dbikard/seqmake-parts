"""Where a plasmid replicates, what selects for it, and the stories told beside the map."""
from __future__ import annotations

import re

from seqmake.annotate.label_format import piece_range
from seqmake.annotate.qualifiers import is_minor

from record import (
    _NOT_A_REPLICON, _cells, _label, _names, _overlap, _size, bounds, is_piece_of_part, slug_of, spans, top_parts)


_HOST = {"e_coli": "E. coli", "bacteria": "other bacteria", "s_cerevisiae": "S. cerevisiae",
         "yeast": "yeast", "mammalian": "mammalian cells", "plants": "plants", "insect": "insect cells"}


# origins that work only with their own replication protein
_HELPED = {"RK2_oriV": "trfA", "pWV01_ori": "repA_pWV01|repA_pSH71", "pBBR1_oriV": "pBBR1_Rep", "pVS1_oriV": "pVS1_RepA", "pJV1_ori": "pJV1_Rep", "RSF1010_oriV": "RSF1010_RepA"}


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
        # where a resistance gene is used is told from the gene alone, never from what stands around it
        if c.get("marker") and c["marker"] not in markers:
            markers.append(c["marker"])
            selects[c["marker"]] = _cells(c)
        if c.get("lacks") and name not in markers:
            markers.append(name)
            # the notes name the cells when they are not yeast ("Aspergillus, without uracil")
            selects[name] = [c["lacks"] if ", without " in c["lacks"] else f"yeast, without {c['lacks']}"]
    # each was measured alone: beside an origin that makes more copies the lower number does not hold
    if any(re.match("pUC|ColE1|p15A|CloDF|RSF_ori", m["slug"]) for m in copies):
        both = any(m["slug"].startswith("RSF1010") for m in copies)
        copies = [m for m in copies if not re.match("RK2|pBBR1|RSF1010", m["slug"]) and not (both and re.match("p15A|CloDF|RSF_ori", m["slug"]))]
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
