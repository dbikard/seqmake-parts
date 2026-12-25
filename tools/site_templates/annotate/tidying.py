"""What does not belong on the map: scraps, chance matches, copies of one tag, parts of parts."""
from __future__ import annotations

import re

from Bio.Seq import Seq

from seqmake.annotate.label_format import change_tokens, piece_range

from record import PART_IRI, _overlap, _overlap_span, _rename_in_fusion, _size, bounds, is_piece_of_part, rename, slug_of, top_parts
from naming import _free_children, known_form


def starts_a_protein(rec, own: list, cards: dict) -> None:
    """A Kozak sequence is ten bases: it is one where a known protein or a CDS of the file starts,
    or outside the genes with a hundred open codons behind it."""
    n = len(rec.seq)
    first = lambda g: bounds(g, n)[0] if g.location.strand != -1 else bounds(g, n)[1]
    genes = [g for g in [*own, *top_parts(rec)] if g.location is not None and (g.type == "CDS" or cards.get(slug_of(g), {}).get("coding"))]
    gone = set()
    for f in rec.features:
        if "kozak" not in slug_of(f).lower() or any(
                g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 12 for g in genes):
            continue
        at = first(f) - 1
        text = str((rec.seq + rec.seq)[at:at + 330] if f.location.strand != -1 else (rec.seq + rec.seq)[max(0, at + 1 + n - 330):at + 1 + n].reverse_complement()).upper()
        start = text.find("ATG", 0, _size(f) + 3)
        if start < 0 or "*" in str(Seq(text[start:start + 300]).translate()) or any(_overlap(f, g) for g in genes):
            gone.add(str(f.qualifiers["label"][0]))
    rec.features = [f for f in rec.features if not {str(x) for k in ("label", "parent") for x in f.qualifiers.get(k, [])} & gone]


def waiting_tags(rec, cards: dict, seqs: dict) -> None:
    """Tags of a vector whose gene is not cloned yet lie in no reading frame worth the name,
    so the engine does not look there. Eight residues in a row, or six histidines, are no
    chance match in a plasmid: they are drawn wherever they are encoded."""
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    tags = sorted(((q, s) for s, (_, q) in seqs.items() if q and cards.get(s, {}).get("feature_type") == "protein_domain"
                   and (8 <= len(q) <= 45 or q == "HHHHHH")), key=lambda x: -len(x[0]))
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    ring = rec.seq + rec.seq[:135] if circular and n > 135 else rec.seq
    m = len(ring)
    reads = [(strand, k, str(s[k:len(s) - (len(s) - k) % 3].translate()))
             for strand, s in ((1, ring), (-1, ring.reverse_complement())) for k in range(3)]
    coding = [f for f in rec.features if f.location is not None
              and (f.type in ("CDS", "protein_domain") or cards.get(slug_of(f), {}).get("coding"))]
    labels = {str(f.qualifiers["label"][0]) for f in rec.features if f.qualifiers.get("label")}
    for q, slug in tags:
        for strand, k, read in reads:
            j = read.find(q)
            while j >= 0:
                a = k + 3 * j
                size = 3 * len(q)
                lo = a if strand == 1 else m - a - size
                j = read.find(q, j + (len(q) if q == "HHHHHH" else 1))
                if lo >= n:
                    continue
                hi = lo + size
                loc = SimpleLocation(lo, hi, strand) if hi <= n else CompoundLocation(
                    [SimpleLocation(lo, n, strand), SimpleLocation(0, hi - n, strand)][::strand])
                f = SeqFeature(loc, type="protein_domain")
                # drawn already, on its own or inside a gene, a longer tag or a fusion
                if any(_overlap(f, g) >= 0.5 * size for g in coding):
                    continue
                name = label = cards[slug]["name"]
                i = 1
                while label in labels:
                    i += 1
                    label = f"{name}_{i}"
                labels.add(label)
                f.qualifiers = {"label": [label], "db_xref": [PART_IRI + slug],
                                "note": ["Exact, outside any gene found here: it ends up on a protein only where a reading frame runs into it.",
                                         *([f"original_label: {name}"] if label != name else [])]}
                coding.append(f)
                rec.features.append(f)


def eight_histidines(rec) -> None:
    """A run of histidines is called by its length."""
    from Bio.SeqFeature import SimpleLocation
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    for f in top_parts(rec):
        if slug_of(f) != "6xHis" or _size(f) != 18 or not any(f is g for g in rec.features):
            continue
        plus, (s, e) = f.location.strand != -1, bounds(f, n)
        his = ("CAT", "CAC") if plus else ("ATG", "GTG")
        base = lambda i: str(rec.seq[i % n]) if circular or 0 <= i < n else "N"
        left = right = 0
        while left + right < 14 and "".join(base(s - 4 - 3 * left + k) for k in range(3)).upper() in his:
            left += 1
        while left + right < 14 and "".join(base(e + 3 * right + k) for k in range(3)).upper() in his:
            right += 1
        raw = str(f.qualifiers["label"][0])
        if left + right and raw.startswith("6xHis"):
            # the engine draws a long run as several tags that overlap: one stands for all
            a, size = (s - 1 - 3 * left) % n, 18 + 3 * (left + right)
            if a + size <= n:
                f.location = SimpleLocation(a, a + size, f.location.strand)
            f.qualifiers["label"] = [raw.replace("6xHis", f"{6 + left + right}xHis", 1)]
            again = [g for g in top_parts(rec) if g is not f and slug_of(g) == "6xHis" and _overlap(f, g)]
            rec.features = [g for g in rec.features if not any(g is x for x in again)]
            if not any(slug_of(g) == "6xHis" and g is not f for g in top_parts(rec)):
                f.qualifiers["label"] = [f"{6 + left + right}xHis"]
                _rename_in_fusion(rec, f, "6xHis", f"{6 + left + right}xHis")
            f.qualifiers["note"] = [x for x in f.qualifiers.get("note", []) if "original_label" not in str(x)]


def other_origins(rec, cards: dict) -> None:
    """An origin that differs from the catalog's at more than one base in twenty is another
    origin of its family (ColA read as p15A), with a copy number and partners of its own."""
    for f in top_parts(rec):
        raw = str(f.qualifiers["label"][0])
        count = re.search(r"\((\d+) changes\)", raw)
        # a piece of a relative over an origin that is here whole says nothing more
        if cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" and (count or is_piece_of_part(f, cards)) and any(
                g is not f and g.type == "rep_origin" and slug_of(g) != slug_of(f) and not is_piece_of_part(g, cards) and "changes)" not in str(g.qualifiers["label"][0])
                and _overlap(f, g) >= 0.6 * _size(f) for g in top_parts(rec)):
            rec.features = [x for x in rec.features if x is not f and raw not in map(str, x.qualifiers.get("parent", []))]
            continue
        # the 589 bp form lies inside the full one: once is enough, and what it holds is the full one's too
        full = next((g for g in top_parts(rec) if slug_of(f).endswith("_589") and slug_of(g) + "_589" == slug_of(f) and not is_piece_of_part(g, cards)
                     and _overlap(f, g) >= 0.95 * _size(f)), None)
        if full is not None:
            name = str(full.qualifiers["label"][0])
            has = [x for x in rec.features if name in map(str, x.qualifiers.get("parent", []))]
            mine = [x for x in rec.features if raw in map(str, x.qualifiers.get("parent", []))]
            for x in mine:
                x.qualifiers["parent"] = [name]
            gone = [x for x in mine if any(_overlap(x, y) == _size(x) == _size(y) for y in has)]
            rec.features = [x for x in rec.features if x is not f and not any(x is y for y in gone)]
            continue
        if f.type == "rep_origin" and count and int(count[1]) > 0.05 * _size(f):
            f.qualifiers["related"] = ["yes"]
            new = f"related to {raw}"
            for g in rec.features:
                if raw in map(str, g.qualifiers.get("parent", [])):
                    g.qualifiers["parent"] = [new]
            f.qualifiers["label"] = [new]


def drop_scraps(rec, cards: dict) -> None:
    """Less than 60 bases and less than 40% of a promoter: the operator or the linker it shares
    with other promoters, not a piece of it."""
    gone = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") == "promoter" and is_piece_of_part(f, cards)
            and _size(f) < 60 and _size(f) < 0.4 * (cards[slug_of(f)].get("bp") or 1)]
    # one 21 bp repeat of the SV40 origin, beside a whole one; an intein that shares half of the RecA mini-intein is another one
    gone += [f for f in top_parts(rec) if is_piece_of_part(f, cards)
             and (cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" and _size(f) < 30 or slug_of(f).startswith("SV40_ori") and _size(f) < 40 or slug_of(f) == "TMV_omega" and _size(f) < 30 or slug_of(f) == "Mtu_RecA_mini-intein_CM" and _size(f) < 400)]
    # the last bases of a protein's end, given to a relative (the human p65 domain and the end of the mouse one)
    wholes = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("coding") and not is_piece_of_part(g, cards)]
    gone += [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("coding") and is_piece_of_part(f, cards) and _size(f) <= 120
             and any(g.location.strand == f.location.strand and (over := _overlap(f, g)) >= 0.7 * _size(f) and _size(f) - over <= 24 for g in wholes)]
    # the MND promoter begins as the LTRs do that it was made from
    n = len(rec.seq)
    gone += [f for f in top_parts(rec) if slug_of(f) == "MND_promoter" and is_piece_of_part(f, cards) and _size(f) < 150
             and any(re.search("LTR|SFFV", slug_of(g)) and g.location.strand == f.location.strand and _overlap_span(g, bounds(f, n)[0] - 10, bounds(f, n)[1] + 10, n) for g in top_parts(rec))]
    # the guide RNA of TnpB is read from the end of its gene
    gone += [f for f in top_parts(rec) if slug_of(f).startswith("TnpB") and is_piece_of_part(f, cards)
             and any(slug_of(g).startswith("reRNA_scaffold") and g.location.strand == f.location.strand
                     and (_overlap(f, g) or (g.location.start - f.location.end if f.location.strand == 1 else f.location.start - g.location.end) in range(6)) for g in top_parts(rec))]
    # the core all att sites share, inside a whole one of them
    sites = [g for g in top_parts(rec) if slug_of(g).startswith("Gateway_att") and not is_piece_of_part(g, cards)]
    gone += [f for f in top_parts(rec) if slug_of(f).startswith("Gateway_att") and is_piece_of_part(f, cards) and any(_overlap(f, g) >= 0.8 * _size(f) for g in sites)]
    # a piece that is also changed at more than one base in 20 may come from a relative (the tet promoters, the
    # attP of lambda and HK022, the two RNAs of tobacco rattle virus): it gets no name
    for f in top_parts(rec):
        m = re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))
        if m and not cards.get(slug_of(f), {}).get("coding") and cards.get(slug_of(f), {}).get("feature_type") != "rep_origin" \
                and (int(m[1]) if m[1] else m[2].count(",") + 1) > _size(f) / (9 if _size(f) >= 300 and cards[slug_of(f)].get("feature_type") == "promoter" else 20):
            gone.append(f)
            raw = str(f.qualifiers["label"][0])         # the operators in it are what they are
            for g in [g for g in rec.features if slug_of(g) and g.type == "protein_bind" and raw in map(str, g.qualifiers.get("parent", []))]:
                g.qualifiers.pop("parent")
                rename(rec, g, re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])))
    # the end of the lacZ alpha of pGEX is read from the vector, not from lacZ
    gone += [f for f in top_parts(rec) if slug_of(f) == "lacZalpha_pGEX" and (piece_range(str(f.qualifiers["label"][0])) or (0, 0))[0] >= 400]
    # a changed piece of a short element (a terminator of a family, a ribozyme) is a relative of it
    gone += [f for f in top_parts(rec) if (c := cards.get(slug_of(f), {})).get("feature_type") in ("terminator", "ribozyme", "ncRNA", "misc_RNA", "regulatory") and (c.get("bp") or 999) <= 120
             and not c.get("coding") and "scaffold" not in slug_of(f) and re.search(r"\(\d+-\d+\) \((?:\d+ changes|.*, .*)\)(?:_\d+)?$", str(f.qualifiers["label"][0]))]
    gone += [f for f in top_parts(rec) if slug_of(f).startswith("TRV_RNA2") and re.search(r"\(\d+-\d+\) \(", str(f.qualifiers["label"][0]))]
    # the end of the small t region without its intron is coding sequence of large T
    gone += [f for f in top_parts(rec) if slug_of(f) == "SV40_small_t_intron_region" and (r := piece_range(str(f.qualifiers["label"][0]))) and r[0] > 100]
    # a dozen and a half bases of a polyadenylation signal are chance
    gone += [f for f in top_parts(rec) if is_piece_of_part(f, cards) and "polyA" in slug_of(f) and _size(f) < 25 and _size(f) < 0.6 * (cards.get(slug_of(f), {}).get("bp") or 1)]
    # under 30 bases, or under 40 and less than half of a part that is no gene and no site: what it shares with a relative
    # (the end that all RiboJ have, the -35 and -10 of a promoter), or chance
    gone += [f for f in top_parts(rec) if is_piece_of_part(f, cards) and not (c := cards.get(slug_of(f), {})).get("coding") and not c.get("mcs")
             and c.get("feature_type") not in ("protein_bind", "misc_recomb", "rep_origin", "primer_bind", "terminator")
             and (_size(f) < 30 or _size(f) < 40 and _size(f) < 0.5 * (c.get("bp") or 1)) and not re.search("att[BPLR]|lox|FRT|scaffold|MCS|^bom", slug_of(f))
             # the ribosome binding site of the T7 vectors, without the first bases of its leader
             and not (slug_of(f).startswith("T7_g10_leader") and _size(f) >= 24 and (piece_range(str(f.qualifiers["label"][0])) or (0, 0))[1] >= (c.get("bp") or 0) - 1)]
    # a short element changed at more than one base in 14 is a relative (L3S2P56 beside L3S2P55), not that part
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        m = re.search(r"\((?:(\d+) changes|([^()]*\d[^()]*))\)$", re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))
        if m and not c.get("coding") and not c.get("mcs") and (c.get("bp") or 0) <= 120 and str(f.qualifiers["label"][0]) != c.get("name") and not piece_range(m[0]):
            _, dna, _ = change_tokens(re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))
            k = int(m[1]) if m[1] else len(dna)
            if k >= 3 and k > 0.07 * _size(f) and not re.search("att|lox|FRT|scaffold|ITR|LTR|TRE|[tT]et", slug_of(f)):
                gone.append(f)
    # a splice acceptor without its splice site is a stretch of exon or intron
    for f in top_parts(rec):
        span = piece_range(str(f.qualifiers["label"][0]))
        if span and re.search("splice_(acceptor|donor)", slug_of(f)) and span[1] - span[0] + 1 < 0.8 * (cards.get(slug_of(f), {}).get("bp") or 1):
            gone.append(f)
    # a longer scrap that is nothing but operators: those stay, under their own name
    for f in top_parts(rec):
        if f in gone or cards.get(slug_of(f), {}).get("feature_type") != "promoter" or _size(f) >= 100 \
                or not (is_piece_of_part(f, cards) or _size(f) <= 40 and re.search(r"\([acgt]\d+[acgt]", str(f.qualifiers["label"][0]))):       # one with a changed box is another promoter
            continue
        raw = str(f.qualifiers["label"][0])
        ops = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", [])) and g.type == "protein_bind"]
        if ops and sum(map(_size, ops)) >= 0.6 * _size(f):
            gone.append(f)
            taken = {str(g.qualifiers["label"][0]) for g in rec.features if g.qualifiers.get("label")}
            for g in ops:
                lab = re.sub(r" [\[(].*$|_\d+$", "", str(g.qualifiers["label"][0]))
                own = next((s for s, c in cards.items() if c.get("name") == lab), "")
                if own:
                    new, k = lab, 1
                    while new in taken:
                        k += 1
                        new = f"{lab}_{k}"
                    taken.add(new)
                    g.qualifiers = {"label": [new], "db_xref": [PART_IRI + own]}
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone) and not names & set(map(str, f.qualifiers.get("parent", [])))]


def _starts_a_gene(f, rec) -> bool:
    """A start codon lies 3 to 18 bases behind."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq + rec.seq
    behind = ring[e:e + 21] if f.location.strand != -1 else ring[(s - 22) % n:(s - 22) % n + 21].reverse_complement()
    return bool(re.search("[AGT]TG", str(behind).upper()[2:]))


def _inside_a_gene(f, rec, least: int = 250) -> bool:
    """A frame of the same strand, from its ATG to its stop, runs through the feature for ``least`` codons."""
    n = len(rec.seq)
    s, e = bounds(f, n)
    text = str(rec.seq if f.location.strand != -1 else rec.seq.reverse_complement()).upper()
    at = s - 1 if f.location.strand != -1 else n - e
    for k in range(3):
        lo = first = at + k
        while lo >= 3 and text[lo - 3:lo] not in ("TAA", "TAG", "TGA"):
            lo -= 3
            first = lo if text[lo:lo + 3] == "ATG" else first
        hi = at + k
        while hi + 3 <= n and text[hi:hi + 3] not in ("TAA", "TAG", "TGA"):
            hi += 3
        if first < at and (hi - first) // 3 >= least and hi > at + _size(f):
            return True
    return False


def tidy(rec, cards: dict) -> None:
    """Fit the map to a reader: one origin where two forms of it match, scraps of parts
    behind "Show minor", and a part's plain name when the copy here is the usual one or
    differs only in bases that no gene reads. What differs stays in the feature's note
    and in the findings."""
    n = len(rec.seq)
    # the right half of Tn5 (IS50R) lacks the one base that makes the neo promoter in the left half
    for f in [f for f in top_parts(rec) if slug_of(f) == "Pneo" and "t30g" in change_tokens(str(f.qualifiers["label"][0]))[1]]:
        _free_children(rec, str(f.qualifiers["label"][0]))
        rec.features = [g for g in rec.features if g is not f]
    parts = top_parts(rec)
    origins = [f for f in parts if f.type == "rep_origin"]
    for f in origins:
        if any(g is not f and _size(g) > _size(f) and g.location.strand == f.location.strand
               and _overlap(f, g) >= 0.95 * _size(f) for g in origins):
            f.qualifiers["tier"] = ["minor"]
    for f in parts:
        c = cards.get(slug_of(f), {})
        if is_piece_of_part(f, cards) and not c.get("coding") and not c.get("marker") \
                and (_size(f) < 100 or _size(f) < 0.5 * (c.get("bp") or 1)):
            f.qualifiers["tier"] = ["minor"]
        # a dozen bases like a ribosome binding site, in the middle of a gene and with no start codon behind
        if c.get("feature_type") == "RBS" and _size(f) <= 20 and not _starts_a_gene(f, rec) and _inside_a_gene(f, rec):
            f.qualifiers["tier"] = ["minor"]
        # a minimal promoter inside the full one is only named when asked
        if c.get("feature_type") == "promoter" and "minimal" in slug_of(f) and any(
                g is not f and cards.get(slug_of(g), {}).get("feature_type") == "promoter" and _overlap(f, g) == _size(f) for g in parts):
            f.qualifiers["tier"] = ["minor"]
    used = {}
    for f in parts:
        c, raw = cards.get(slug_of(f), {}), str(f.qualifiers["label"][0])
        name = c.get("name")
        if not name or re.sub(r"_\d+$", "", raw) == name or is_piece_of_part(f, cards) or re.fullmatch(r"\d+xUAS(_\d+)?", raw):
            continue
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        real = [t for t in [*dna, *residues] if not re.fullmatch(r"\d+-\d+", t)]
        if real and re.match(r"(?:TATA)?lox|FRT|.*_att[BP]|Gateway_att", slug_of(f)):
            continue                    # one base decides what such a site recombines with
        count = re.match(r"(\d+) ", real[0]) if real else None
        if not c.get("coding") and count and int(count[1]) > 0.05 * _size(f):
            continue                    # a relative of the part, not the part: the name keeps saying so
        if (residues or c.get("coding")) and not known_form(f, rec, c) and not (real and all((c.get("forms") or {}).get(t, {}).get("usual") for t in real)):
            continue
        others = {str(g.qualifiers["label"][0]) for g in rec.features if g is not f and g.qualifiers.get("label")}
        new, k = name, used.get(name, 1)
        while new in others:
            k += 1
            new = f"{name}_{k}"
        span = piece_range(re.sub(r"_\d+$", "", raw))
        if not real and span and not c.get("coding") and (c.get("bp") or 0) - (span[1] - span[0] + 1) > max(20, 0.05 * (c.get("bp") or 0)) \
                and any(g is not f and slug_of(g) == slug_of(f) and is_piece_of_part(g, cards) for g in parts):
            continue                    # another piece of it stands elsewhere: the range tells them apart
        used[name] = k
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]
        f.qualifiers["note"] = [f"Differs from the catalog's sequence: {', '.join(real)}." if real else
                                "A few bases shorter than the catalog's sequence.", *f.qualifiers.get("note", []),
                                *([f"original_label: {name}"] if new != name else [])]

