"""What does not belong on the map: scraps, chance matches, copies of one tag, parts of parts."""
from __future__ import annotations

import re

from Bio.Seq import Seq

from seqmake.annotate.label_format import change_tokens, piece_range

from record import (
    PART_IRI, _covered_by, _label, _overlap, _overlap_span, _rename_in_fusion, _set_span, _size, _translate, bounds, coverage_mask, is_piece_of_part, rename, slug_of, top_parts)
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


def natural_histidines(rec, cards: dict) -> None:
    """Six histidines well inside a long reading frame, with no known part near them, are
    residues of that protein (FoxG1 has eleven), not a tag someone added."""
    n = len(rec.seq)
    parts = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("coding") and slug_of(g) != "6xHis"]
    gone = []
    both = [str(rec.seq).upper(), str(rec.seq.reverse_complement()).upper()]

    def protein(text, at):
        """Residues from the first ATG of the frame at this base to its stop."""
        lo = first = at
        while lo - 3 >= 0 and text[lo - 3:lo] not in ("TAA", "TAG", "TGA"):
            lo -= 3
            first = lo if text[lo:lo + 3] == "ATG" else first
        hi = at
        while hi + 3 <= n and text[hi:hi + 3] not in ("TAA", "TAG", "TGA"):
            hi += 3
        return (hi - first) // 3 if text[first:first + 3] == "ATG" else 0
    for f in top_parts(rec):
        if slug_of(f) != "6xHis" or f.location.strand not in (1, -1):
            continue
        s, e = bounds(f, n)
        if s < e and not any(g.location.strand == f.location.strand and min((bounds(g, n)[0] - e) % n, (s - bounds(g, n)[1]) % n) < 180 for g in parts):
            here, there = (s - 1, n - e) if f.location.strand == 1 else (n - e, s - 1)
            i = 0 if f.location.strand == 1 else 1
            own = protein(both[i], here)
            # the acidic run of a protein (FGFR1) reads as histidines on the other strand
            if max(protein(both[1 - i], there + k) for k in range(3)) > max(300, 2 * own):
                gone.append(f)
                continue
        if s > e or any(min((bounds(g, n)[0] - e) % n, (s - bounds(g, n)[1]) % n) < 180 or _overlap(f, g) for g in parts):
            continue
        plus = f.location.strand == 1
        ring = str(rec.seq if plus else rec.seq.reverse_complement()).upper()
        at = s - 1 if plus else n - e
        stops = ("TAA", "TAG", "TGA")
        # an ATG just before (MGSSHHHHHH), or glycines and serines around: a tag, whatever the frame before it holds
        if any(ring[at - 3 * k:at - 3 * k + 3] == "ATG" for k in range(1, 11) if at - 3 * k >= 0):
            continue
        beside = [_translate(rec, ring[max(0, at - 12):at]), _translate(rec, ring[at + _size(f):at + _size(f) + 12])]
        if any(sum(x in "GS" for x in side) >= 3 for side in beside):
            continue
        up = at
        first = None
        while up - 3 >= 0 and ring[up - 3:up] not in stops:
            up -= 3
            if ring[up:up + 3] == "ATG":
                first = up
        down = at
        while down + 3 <= n and ring[down:down + 3] not in stops:
            down += 3
        if first is not None and down + 3 <= n and at - first >= 90 and down - at >= _size(f) + 90 and down - first >= 600:
            # a tag sits at the end of a protein: thirty residues or more on both sides is inside it
            gone.append(f)
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone) and not names & set(map(str, f.qualifiers.get("parent", [])))]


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


def one_row_of_uas(rec) -> None:
    """Copies of 5xUAS that lie over each other are one longer row of Gal4 sites."""
    n = len(rec.seq)
    rows = sorted((f for f in top_parts(rec) if slug_of(f) == "5xUAS" and len(f.location.parts) == 1), key=lambda f: bounds(f, n)[0])
    while rows:
        row = [rows.pop(0)]
        end = bounds(row[0], n)[1]
        while rows and bounds(rows[0], n)[0] <= end:
            row.append(rows.pop(0))
            end = max(end, bounds(row[-1], n)[1])
        if len(row) == 1:
            continue
        start, text = bounds(row[0], n)[0] - 1, str(rec.seq).upper()
        while re.fullmatch("CGG.{11}CCG", text[end + 2:end + 19]):       # sites left over at either end of the row
            end += 19
        while start >= 19 and re.fullmatch("CGG.{11}CCG", text[start - 19:start - 2]):
            start -= 19
        sites = len(re.findall("(?=CGG.{11}CCG)", str(rec.seq[start:end]).upper()))
        for g in row[1:]:
            _free_children(rec, str(g.qualifiers["label"][0]))
        rec.features = [g for g in rec.features if not any(g is x for x in row[1:])]
        _set_span(row[0], start, end, n)
        rename(rec, row[0], f"{sites}xUAS")


def lost_sites(rec, cards: dict, seqs: dict) -> None:
    """A motif or a site inside a protein whose own residues are changed here (Ser-Lys-Leu at the
    end of luciferase, the aspartate of a dead nuclease) is no longer that site."""
    whole = {str(f.qualifiers["label"][0]): f for f in rec.features if slug_of(f) and f.qualifiers.get("label") and cards.get(slug_of(f), {}).get("coding")}
    gone = []
    for g in rec.features:
        lab = str((g.qualifiers.get("label") or [""])[0])
        f = next((whole[p] for p in map(str, g.qualifiers.get("parent", [])) if p in whole), None)
        if f is None or slug_of(g) or not re.match(r"(Motif|Active site|Binding site|Site|Metal)\b", lab) or not 3 <= _size(g) <= 30 \
                or piece_range(str(f.qualifiers["label"][0])) or len(f.location.parts) > 1 or len(g.location.parts) > 1 or g.location.strand != f.location.strand:
            continue
        q = seqs.get(slug_of(f), ("", ""))[1].rstrip("*")
        got = str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
        off = (g.location.start - f.location.start) if f.location.strand == 1 else (f.location.end - g.location.end)
        if off % 3 or len(got) != len(q):
            continue
        i, k = off // 3, _size(g) // 3
        if sum(x != y for x, y in zip(q[i:i + k], got[i:i + k])) > k / 2:
            gone.append(g)
    rec.features = [g for g in rec.features if not any(g is x for x in gone)]


def without_its_introns(rec, cards: dict, seqs: dict) -> None:
    """The GFP gene of worm vectors, in a copy that has lost the introns: it is a GFP, not one with introns."""
    q = (seqs.get("GFP") or ("", ""))[1].rstrip("*")
    for f in list(top_parts(rec)):
        raw = str(f.qualifiers["label"][0])
        lost = [int(b) - int(a) + 1 for a, b in re.findall(r"Δ(\d+)-(\d+)", raw)]
        span = piece_range(raw)             # a piece of one exon says nothing of introns either
        one = bool(span) and not any(span[0] <= y and x <= span[1] for x, y in ((172, 222), (377, 427), (592, 642)))
        if slug_of(f) != "GFP_Fire_introns" or not q or not one and not any(40 <= x <= 60 for x in lost) or "GFP" not in cards or f.location.strand not in (1, -1) or len(f.location.parts) > 1:
            continue
        dna = f.extract(rec.seq)
        hits = {k: _covered_by(q, _translate(rec, str(dna[k:]))) for k in range(3)}
        k = max(hits, key=lambda k: len(hits[k]))
        if len(hits[k]) < 30:
            continue
        r0, r1 = min(hits[k]), max(hits[k])
        x, y = k + 3 * hits[k][r0], k + 3 * hits[k][r1] + 3
        if y - x != 3 * (r1 - r0 + 1):
            continue
        size, lo = _size(f), int(f.location.start)
        rec.features = [g for g in rec.features if g is f or raw not in map(str, g.qualifiers.get("parent", []))]
        _set_span(f, lo + (x if f.location.strand == 1 else size - y), lo + (y if f.location.strand == 1 else size - x), len(rec.seq))
        f.qualifiers["db_xref"] = [PART_IRI + "GFP"]
        rename(rec, f, f"{cards['GFP'].get('name', 'GFP')} ({3 * r0 + 1}-{3 * r1 + 3})")


def longer_promoter(rec, cards: dict, seqs: dict) -> None:
    """The SV40 promoter without its enhancer, where part of the enhancer stands in front of it after
    all: a long piece of the whole promoter, not the short form."""
    parent = seqs.get("PSV40", ("", ""))[0].partition("|")[0].upper()
    n, ring = len(rec.seq), rec.seq + rec.seq + rec.seq
    for f in list(top_parts(rec)):
        slug = slug_of(f)
        short = seqs.get(slug, ("", ""))[0].partition("|")[0].upper()
        if not slug.startswith("SV40_early_promoter_no_enhancer") or is_piece_of_part(f, cards) or _size(f) != len(short) or not parent or f.location.strand not in (1, -1):
            continue
        at = len(parent) - len(short)
        s, e = bounds(f, n)
        if s > e or n < 1000:
            continue
        ahead = str(ring[n + s - 1 - at:n + s - 1] if f.location.strand == 1 else ring[n + e:n + e + at].reverse_complement()).upper()
        run = best = 0
        score = 0
        for k in range(1, at + 1):          # base by base away from the short form, a change costs three
            score += 1 if ahead[-k] == parent[at - k] else -3
            if score > best:
                best, run = score, k
        lo, hi = (s - 1 - run, e) if f.location.strand == 1 else (s - 1, e + run)
        if best < 40 or lo < 0 or hi > n:
            continue
        raw = str(f.qualifiers["label"][0])
        # its elements stay where they are; its changes are counted anew
        rec.features = [g for g in rec.features if g is f or raw not in map(str, g.qualifiers.get("parent", []))
                        or not re.match(r"[acgt]\d+[acgt]$|Δ|\d*ins", str(g.qualifiers["label"][0]))]
        _set_span(f, lo, hi, n)
        here = str(f.extract(rec.seq)).upper()
        diff = [f"{x.lower()}{i}{y.lower()}" for i, (x, y) in enumerate(zip(parent[at - run:], here), at - run + 1) if x != y]
        f.type = "misc_feature"
        f.qualifiers["truncated"] = ["yes"]
        f.qualifiers["db_xref"] = [PART_IRI + "PSV40"]
        rename(rec, f, f"{cards['PSV40'].get('name', 'PSV40')} ({at - run + 1}-{len(parent)})" + (f" ({', '.join(diff) if len(diff) <= 5 else f'{len(diff)} changes'})" if diff else ""))


def told_inside(rec, cards: dict, seqs: dict | None = None) -> None:
    rec.features = [f for f in rec.features if not (f.qualifiers.get("parent") and f.location is not None and _size(f) == 1 and (m := re.fullmatch(r"[acgt]\d+([acgt])(?:_\d+)?", _label(f)))
                                                     and str(f.extract(rec.seq)).upper() != m[1].upper())]
    # the half that lox66 and lox71 share with loxP does not say which of them it is
    for f in top_parts(rec):
        span = piece_range(str(f.qualifiers["label"][0]))
        mine, plain = ((seqs or {}).get(x, ("",))[0].partition("|")[0].upper() for x in (slug_of(f), "loxP"))
        if span and slug_of(f) in ("lox66", "lox71") and plain and mine[span[0] - 1:span[1]] == plain[span[0] - 1:span[1]]:
            rename(rec, f, str(f.qualifiers["label"][0]).replace(str(cards[slug_of(f)].get("name", slug_of(f))), str(cards["loxP"].get("name", "loxP")), 1))
            f.qualifiers["db_xref"] = [PART_IRI + "loxP"]
    # a change that belongs to the catalog's part (or a site, by its residue) is only marked where this copy has that residue
    rec.features = [f for f in rec.features if not (f.qualifiers.get("parent") and f.location is not None and _size(f) == 3 and (m := re.fullmatch(r"[A-Z]\d+([A-Z])(?:_\d+)?", _label(f)) or re.search(r"site.*\(([ACDEFGHIKLMNPQRSTVWY])\d+\)(?:_\d+)?$", _label(f)))
                                                     and re.fullmatch("[ACGT]{3}", str(f.extract(rec.seq)).upper()) and str(f.extract(rec.seq).translate()) != m[1])]
    # the BC2 tag is a stretch of beta-catenin: in that protein it is no tag
    rec.features = [f for f in rec.features if not (slug_of(f) == "BC2_tag" and f.location is not None and f.location.strand == 1
                                                     and str((rec.seq + rec.seq)[f.location.end:f.location.end + 21].translate()) == "QSYLDSG")]
    """A piece drawn over a whole part that already shows that element inside it."""
    gone = []
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("coding") or not is_piece_of_part(f, cards):
            continue
        name = re.sub(r" \([^()]*\)", "", str(f.qualifiers["label"][0])).partition("_")[0].strip()
        for g in top_parts(rec):
            if g is f or _size(g) <= 1.2 * _size(f) or _overlap(f, g) < 0.95 * _size(f):
                continue
            inside = [h for h in rec.features if str(g.qualifiers["label"][0]) in map(str, h.qualifiers.get("parent", []))]
            if any(str(h.qualifiers["label"][0]).startswith(name) and _overlap(f, h) >= 0.8 * _size(f) for h in inside):
                gone.append(f)
                break
    rec.features = [f for f in rec.features if not any(f is x for x in gone)]


def piece_of_a_neighbour(rec, cards: dict, seqs: dict) -> None:
    """A changed piece of one protein that is, residue for residue, the missing piece of a relative drawn on the
    same plasmid: the first half of a split sfGFP is no GFP with two changes."""
    prot = lambda o: ((seqs.get(o) or ("", ""))[1] or "").rstrip("*")
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        span, q = piece_range(raw), prot(slug)
        if not span or not cards.get(slug, {}).get("coding") or (span[0] - 1) % 3 or span[1] % 3 or len(q) < 60 or _size(f) != span[1] - span[0] + 1 or _size(f) < 60 or len(f.location.parts) > 1:
            continue
        got = str(f.extract(rec.seq).translate())
        a = (span[0] - 1) // 3
        if got[1:] == q[a + 1:a + len(got)]:
            continue
        for g in top_parts(rec):
            other, there, p = slug_of(g), piece_range(str(g.qualifiers["label"][0])), prot(slug_of(g))
            if other == slug or not there or not cards.get(other, {}).get("coding") or g.location.strand != f.location.strand or abs(len(p) - len(q)) > 3:
                continue
            at = p.find(got)
            # the two pieces are different ones
            if at < 0 or min(there[1], 3 * (at + len(got))) - max(there[0], 3 * at + 1) > 30:
                continue
            name = cards[other].get("name", other)
            rec.features = [x for x in rec.features if x is f or raw not in map(str, x.qualifiers.get("parent", []))]
            f.qualifiers["db_xref"] = [PART_IRI + other]
            for key in ("note", "synonym", "citation"):
                f.qualifiers.pop(key, None)
            rename(rec, f, f"{name} ({3 * at + 1}-{3 * (at + len(got))})")
            break


def part_of_another(rec, cards: dict, seqs: dict) -> None:
    """A protein with several changes that is, residue for residue, a stretch of another part: the DNA-binding
    half of Tet-On 3G joined to another activator is no mutated tetR."""
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        own = ((seqs.get(slug) or ("", ""))[1] or "").rstrip("*")
        if not cards.get(slug, {}).get("coding") or is_piece_of_part(f, cards) or len(own) < 100 or _size(f) % 3 or len(f.location.parts) > 1:
            continue
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        if "*" in got or len(got) < 100 or abs(len(got) - len(own)) > 3 or sum(x != y for x, y in zip(got, own)) < 4:
            continue
        core = got[2:-1]
        fits = [(len(q), o, q.find(core) - 2) for o, v in seqs.items() if o != slug and v and len(q := (v[1] or "").rstrip("*")) >= len(got) and core in q]
        if not fits:
            continue
        size, other, at = min(fits)
        if at < 0 or size < 1.1 * len(got) and not (at <= 1 and at + len(got) >= size - 1):
            continue
        rec.features = [g for g in rec.features if g is f or raw not in map(str, g.qualifiers.get("parent", []))]
        name = cards[other].get("name", other)
        f.qualifiers["db_xref"] = [PART_IRI + other]
        if at + len(got) >= size - 1 and at <= 1:
            rename(rec, f, name)
        else:
            f.type = "misc_feature"
            f.qualifiers["truncated"] = ["yes"]
            rename(rec, f, f"{name} ({3 * at + 1}-{3 * (at + len(got))})")


def clean_ends(rec, cards: dict, seqs: dict) -> None:
    """A piece ends where it last matches: a changed base or residue at its very end belongs to what follows."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        plain = re.sub(r"_\d+$", "", raw)
        c, span, (s, e) = cards.get(slug, {}), piece_range(raw), bounds(f, n)
        m = re.fullmatch(r"(.*\(\d+-\d+\)) \(([acgt]\d+[acgt](?:, [acgt]\d+[acgt])*)\)", plain)
        if not span or f.location.strand not in (1, -1) or s > e or _size(f) != span[1] - span[0] + 1 or _size(f) < 30 or c.get("mcs"):
            continue
        a, b = span
        prot = (seqs.get(slug) or ("", ""))[1].rstrip("*")
        if c.get("coding") and prot:
            step, last = 3, 3
            if (a - 1) % 3 or b % 3:
                continue
            got, want = str(f.extract(rec.seq).translate()), prot[(a - 1) // 3:b // 3]
        elif m:
            step, last = 1, 3
            got, want = str(f.extract(rec.seq)).upper(), (seqs.get(slug) or ("", ""))[0].partition("|")[0].upper()[a - 1:b]
        else:
            continue
        if len(got) != len(want):
            continue
        size = len(got)
        x, y = 0, size
        while y - x > 20 // step and any(got[i] != want[i] for i in range(x, x + last)):
            x = max(i + 1 for i in range(x, x + last) if got[i] != want[i])
        while y - x > 20 // step and any(got[i] != want[i] for i in range(y - last, y)):
            y = min(i for i in range(y - last, y) if got[i] != want[i])
        if a == 1:
            x = 0
        if (x, y) == (0, size) or y - x < 20 // step:
            continue
        head, tail = step * x, step * (size - y)
        _set_span(f, *((s - 1 + head, e - tail) if f.location.strand == 1 else (s - 1 + tail, e - head)), n)
        a, b = a + head, b - tail
        kept = [t for t in m[2].split(", ") if a <= int(t[1:-1]) <= b] if m else []
        gone = set(m[2].split(", ")) - set(kept) if m else set()
        rec.features = [g for g in rec.features if not (raw in map(str, g.qualifiers.get("parent", [])) and re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])) in gone)]
        rename(rec, f, re.sub(r"\(\d+-\d+\)", f"({a}-{b})", m[1] if m else plain, count=1) + (f" ({', '.join(kept)})" if kept else ""))


MIN_READ_PIECE = 35     # residues in a row


def read_pieces(rec, cards: dict, seqs: dict) -> None:
    """Pieces of a protein that is coded with other codons than the catalog's (the first third of NanoLuc
    as a tag): the engine looks for pieces base by base, so these are looked for by their residues."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n, k = len(rec.seq), 9
    mask = coverage_mask([f for f in top_parts(rec) if _size(f) >= 60], n)
    free, at = [], 0
    while at < n:
        if mask[at]:
            at += 1
            continue
        end = mask.find(1, at)
        end = n if end < 0 else end
        free.append((at, end))
        at = end
    ring = rec.seq
    # the numbering of a circle starts somewhere, and a gene that lies there goes on past the end
    if rec.annotations.get("topology") == "circular" and len(free) > 1 and free[0][0] == 0 and free[-1][1] == n:
        ring, free = rec.seq + rec.seq, [*free[1:-1], (free[-1][0], n + free[0][1])]
    free = [(a, b) for a, b in free if b - a >= 3 * MIN_READ_PIECE]
    if not free:
        return
    words: dict[str, list] = {}
    reads = []
    for a, b in free:
        for st in (1, -1):
            text = ring[a:b] if st == 1 else ring[a:b].reverse_complement()
            for fr in range(3):
                read = str(Seq(str(text[fr:len(text) - (len(text) - fr) % 3])).translate())
                reads.append((a, b, st, fr, read))
                for i in range(0, len(read) - k + 1, k):        # a run of 35 holds three of these words whole
                    if "*" not in (w := read[i:i + k]):
                        words.setdefault(w, []).append((len(reads) - 1, i))
    best: dict[tuple, tuple] = {}
    drawn = {slug_of(f) for f in top_parts(rec)}        # its other pieces are told with the one on the map
    for slug, (_, q) in seqs.items():
        q = (q or "").rstrip("*")
        if len(q) < 60 or slug in drawn or slug.startswith("lacZ") and slug != "lacZalpha" or not cards.get(slug, {}).get("coding"):
            continue
        for j in range(len(q) - k + 1):
            for r, i in words.get(q[j:j + k], ()):
                read = reads[r][4]
                x, y = i, j
                while x and y and read[x - 1] == q[y - 1]:
                    x, y = x - 1, y - 1
                u, v = i + k, j + k
                while u < len(read) and v < len(q) and read[u] == q[v]:
                    u, v = u + 1, v + 1
                if u - x >= MIN_READ_PIECE and (u - x, -len(q)) > best.get((r, x), (0, 0))[:2]:
                    best[(r, x)] = (u - x, -len(q), slug, y)
    taken = bytearray(len(ring))
    for (r, x), (size, _, slug, y) in sorted(best.items(), key=lambda z: (-z[1][0], z[0])):
        a, b, st, fr, _read = reads[r]
        lo, hi = (a + fr + 3 * x, a + fr + 3 * (x + size)) if st == 1 else (b - fr - 3 * (x + size), b - fr - 3 * x)
        if any(taken[lo:hi]):
            continue
        taken[lo:hi] = b"\x01" * (hi - lo)
        # the start of mApple reads like that of mCherry: with a piece of mApple behind it, it is mApple's
        got, near = _read[x:x + size], [g for g in top_parts(rec) if piece_range(_label(g)) and g.location.strand == st and slug_of(g) != slug and cards.get(slug_of(g), {}).get("coding")
                                        and max(bounds(g, n)[0] - hi, lo - bounds(g, n)[1]) <= 3000 and _size(g) >= 150]
        alike = lambda p: any(sum(u == v for u, v in zip(got, p[k0:k0 + size])) >= 0.8 * size for k0 in range(max(0, y - 6), y + 7))
        def one_protein(g):
            """No stop between the two, and the residues in the order of the protein."""
            (u, v), r = bounds(g, n), piece_range(_label(g))
            ahead = lo + 1 < u if st == 1 else lo + 1 > u         # this stretch is read before that piece
            if u > v or (3 * (y + size) > r[0] + 30 if ahead else 3 * y + 1 < r[1] - 30):
                return False
            first, last = min(lo, u - 1), max(hi, v)
            text = ring[first:last] if st == 1 else ring[first:last].reverse_complement()
            return "*" not in _translate(rec, str(text)[0 if ahead else (1 - r[0]) % 3:])
        if any(alike((seqs.get(slug_of(g)) or ("", ""))[1]) and one_protein(g) for g in near):
            continue
        f = SeqFeature(SimpleLocation(0, 1, st), type="misc_feature")
        _set_span(f, lo, hi, n)
        f.qualifiers = {"label": [f"{cards[slug].get('name', slug)} ({3 * y + 1}-{3 * (y + size)})"], "db_xref": [PART_IRI + slug], "truncated": ["yes"], "recoded": [f"{y + 1}-{y + size}"]}
        rec.features.append(f)


def grow_pieces(rec, cards: dict, seqs: dict) -> None:
    """A piece of a protein reaches as far as its residues go on matching, whatever their codons."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, span, (s, e) = cards.get(slug, {}), piece_range(raw), bounds(f, n)
        q = (seqs.get(slug) or ("", ""))[1].rstrip("*")
        if not span or not c.get("coding") or len(q) < 40 or f.location.strand not in (1, -1) or len(f.location.parts) > 1 and s <= e or _size(f) != span[1] - span[0] + 1 or _size(f) < 30:
            continue
        a, b = span
        k = -(a - 1) % 3
        p, r = (a - 1 + k) // 3, b // 3         # the whole residues of the piece
        plus, far = f.location.strand == 1, 3 * len(q)
        ring, x = (rec.seq + rec.seq + rec.seq, n + s - 1) if circular else (rec.seq, s - 1)
        far = min(far, n - _size(f))
        left, right = ring[max(0, x - far):x], ring[x + _size(f):x + _size(f) + far]
        if not plus:
            left, right = right.reverse_complement(), left.reverse_complement()
        here = f.extract(rec.seq)
        up = str((left + here[:k])[(len(left) + k) % 3:].translate())
        cut = b - 3 * r
        down = (here[len(here) - cut:] if cut else here[:0]) + right
        down = str(down[:len(down) // 3 * 3].translate())
        x = next((i for i in range(min(p, len(up))) if up[-1 - i] != q[p - 1 - i]), min(p, len(up)))
        y = next((i for i in range(min(len(q) - r, len(down))) if down[i] != q[r + i]), min(len(q) - r, len(down)))
        # past one other residue, when four or more match again behind it, but not into another part
        x2, y2 = x, y
        if x + 5 <= min(p, len(up)) and all(up[-1 - i] == q[p - 1 - i] for i in range(x + 1, x + 5)):
            x2 = next((i for i in range(x + 1, min(p, len(up))) if up[-1 - i] != q[p - 1 - i]), min(p, len(up)))
        if y + 5 <= min(len(q) - r, len(down)) and all(down[i] == q[r + i] for i in range(y + 1, y + 5)):
            y2 = next((i for i in range(y + 1, min(len(q) - r, len(down))) if down[i] != q[r + i]), min(len(q) - r, len(down)))
        others = [bounds(g, n) for g in top_parts(rec) if g is not f and cards.get(slug_of(g), {}).get("coding")]
        others = [(u, v if v >= u else v + n) for u, v in others]
        free = lambda lo, hi: not any(u + d <= hi and lo <= v + d for u, v in others for d in ((-n, 0, n) if circular else (0,)))
        e = s - 1 + _size(f)            # past the end of the circle when the piece lies over it
        ahead, behind = (s - 3 * x2 - 3, s - 1) if plus else (e + 1, e + 3 * x2 + 3), (e + 1, e + 3 * y2 + 3) if plus else (s - 3 * y2 - 3, s - 1)
        # and only where it brings the piece close to the end of its protein: that end is then not gone
        if not f.qualifiers.get("recoded"):
            x, y = x2 if x2 > x and p - x2 <= 12 and free(*ahead) else x, y2 if y2 > y and len(q) - r - y2 <= 12 and free(*behind) else y
        a2, b2 = 3 * (p - x) + 1 if x else a, 3 * (r + y) if y else b
        if (a2, b2) == (a, b):
            continue
        head, tail = a - a2, b2 - b
        _set_span(f, *((s - 1 - head, e + tail) if plus else (s - 1 - tail, e + head)), n)
        # drawn whole already, beside this piece
        if any(g is not f and slug_of(g) == slug and not piece_range(str(g.qualifiers["label"][0])) and _overlap(f, g) >= 0.95 * _size(f) for g in rec.features if g.location is not None):
            rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]
            continue
        if a2 == 4 and b2 >= 3 * len(q) and q[0] == "M":
            a2 = 1                      # joined to what stands in front, it needs no start codon of its own
        if a2 == 1 and b2 >= 3 * len(q):
            for key in ("truncated", "partial_match", "truncated_original_type", "tier"):
                f.qualifiers.pop(key, None)
            f.type = c.get("feature_type") or f.type
        rename(rec, f, re.sub(r"\(\d+-\d+\)", f"({a2}-{b2})", re.sub(r"_\d+$", "", raw), count=1) if not (a2 == 1 and b2 >= 3 * len(q)) else c.get("name", slug))


def closer_piece(rec, cards: dict) -> set:
    """A protein drawn as a changed form of one part, on residues that are another part's to the letter but for a
    missing end: it is that other one (rtTA3 without its last residues is no changed tTA). Returns what was dropped."""
    n, gone = len(rec.seq), set()
    for f in top_parts(rec):
        raw, c = str(f.qualifiers["label"][0]), cards.get(slug_of(f), {})
        if not c.get("coding") or piece_range(raw) or not re.search(r"\[(?:another form|\d+ changes|[^\]]*,[^\]]*,[^\]]*)\](?:_\d+)?$", raw):
            continue
        for g in top_parts(rec):
            lab, d = str(g.qualifiers["label"][0]), cards.get(slug_of(g), {})
            if g is f or slug_of(g) == slug_of(f) or not d.get("coding") or not piece_range(lab) or "[" in lab or g.location.strand != f.location.strand \
                    or _overlap(f, g) < 0.85 * _size(f) or _size(g) < 0.85 * (d.get("bp") or 1):
                continue
            rec.features = [x for x in rec.features if x is not f and (slug_of(x) or raw not in map(str, x.qualifiers.get("parent", [])))]
            gone.add((slug_of(f), bounds(f, n)[0]))
            for old in (c.get("name", ""), "tetR") if re.match("r?tTA", slug_of(g)) else (c.get("name", ""),):
                _rename_in_fusion(rec, g, old, d.get("name", slug_of(g)))
            break
    return gone


def joints(rec, cards: dict) -> None:
    """A changed base at the very end of a site, or a few bases matched again behind a gap there, belong to the neighbour."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), re.sub(r"_\d+$", "", str(f.qualifiers["label"][0]))
        c, (s, e) = cards.get(slug, {}), bounds(f, n)
        size = c.get("bp") or 0
        m = re.fullmatch(r"(.+) \(((?:[acgt]\d+[acgt]|Δ\d+(?:-\d+)?)(?:, (?:[acgt]\d+[acgt]|Δ\d+(?:-\d+)?))*)\)", raw)
        # the arms of a recombination site count to their last base
        if not m or c.get("coding") or c.get("mcs") or size < 15 or piece_range(raw) or s > e or raw == c.get("name") or re.match("(TATA)?lox|FRT|F3|rox|vox|Gateway_att[LRP]", slug):
            continue
        old, cut = m[2].split(", "), 0
        kept = [t for t in old if not (t[0] != "Δ" and (int(t[1:-1]) <= 2 or int(t[1:-1]) >= size - 1))]
        if kept and kept[-1][0] == "Δ":
            first, last = (int(x) for x in (re.findall(r"\d+", kept[-1]) * 2)[:2])
            if size - last <= 5 and first > size // 2 and not any(t[0] == "Δ" for t in kept[:-1]):
                kept.pop()
                cut = size - last
        if kept == old:
            continue
        gone = set(old) - set(kept)
        rec.features = [g for g in rec.features if not (raw in {re.sub(r"_\d+$", "", str(x)) for x in g.qualifiers.get("parent", [])} and re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])) in gone
                                                        and _overlap(f, g) >= 0)]
        name = m[1]
        if cut:
            _set_span(f, *((s - 1, e - cut) if f.location.strand == 1 else (s - 1 + cut, e)), n)
            name += f" (1-{first - 1})"
            f.qualifiers["truncated"] = ["yes"]
        rename(rec, f, name + (f" ({', '.join(kept)})" if kept else ""))


def sister_promoter(rec, cards: dict, seqs: dict) -> None:
    """A short promoter drawn up to a few bases before its end, where the copy reads as another promoter does:
    it is that one (a lac promoter whose -10 box is TATGTT is no lacUV5)."""
    dna = lambda o: (seqs.get(o) or ("",))[0].partition("|")[0].upper()
    n = len(rec.seq)
    pool = {o: dna(o) for o, c in cards.items() if c.get("feature_type") == "promoter"}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        q, here, (s, e) = pool.get(slug, ""), str(f.extract(rec.seq)).upper(), bounds(f, n)
        if not 20 <= len(q) <= 100 or f.location.strand not in (1, -1) or s > e or not 0 < len(q) - len(here) <= 6 or here not in q:
            continue
        a = q.index(here)
        b, old = len(q) - a - len(here), f.location
        x, y = (s - 1 - a, e + b) if f.location.strand == 1 else (s - 1 - b, e + a)
        if x < 0 or y > n:
            continue
        _set_span(f, x, y, n)
        full = str(f.extract(rec.seq)).upper()
        other = next((o for o in sorted(pool, key=lambda o: len(pool[o])) if o != slug and full != q and full in pool[o]), None)
        if other is None:
            f.location = old
            continue
        k, name = pool[other].index(full), cards[other].get("name", other)
        f.qualifiers["db_xref"] = [PART_IRI + other]
        for key in ("note", "synonym", "citation"):
            f.qualifiers.pop(key, None)
        rec.features = [g for g in rec.features if raw not in map(str, g.qualifiers.get("parent", [])) or slug_of(g)]
        if len(full) < len(pool[other]):
            f.type, f.qualifiers["truncated"] = "misc_feature", ["yes"]
            name += f" ({k + 1}-{k + len(full)})"
        rename(rec, f, name)


def fitting_form(rec, cards: dict, seqs: dict) -> None:
    """A copy that lacks an end of one part may be all of a shorter relative (the f1 origin of pcDNA3)."""
    from check import edits
    dna = lambda o: (seqs.get(o) or ("",))[0].partition("|")[0].upper()
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), dna(slug)
        kind = c.get("feature_type")
        if kind not in ("promoter", "rep_origin", "terminator") or not q or not 100 <= len(q) <= 1000 or piece_range(raw) or f.location.strand not in (1, -1):
            continue
        here = str(f.extract(rec.seq)).upper()
        if len(q) - len(here) < 8:
            continue
        mine, best = edits(here, q), None
        for o in seqs:
            p = dna(o)
            if o != slug and cards.get(o, {}).get("feature_type") == kind and abs(len(p) - len(here)) <= 3 and ((k := edits(here, p)) <= mine - 8) and (best is None or k < best[0]):
                best = (k, o, p)
        if not best or best[0] > 0.05 * len(here):
            continue
        k, o, p = best
        true = [f"{x.lower()}{i}{y.lower()}" for i, (x, y) in enumerate(zip(p, here), 1) if x != y] if len(p) == len(here) else []
        name = cards[o].get("name", o)
        f.qualifiers["db_xref"] = [PART_IRI + o]
        rec.features = [g for g in rec.features if raw not in map(str, g.qualifiers.get("parent", [])) or slug_of(g)]
        rename(rec, f, name if not k else f"{name} ({', '.join(true)})" if 0 < len(true) <= 5 and len(true) == k else f"{name} ({k} change{'s' * (k > 1)})")


def other_cloning_site(rec, cards: dict, seqs: dict) -> None:
    """A changed piece of one cloning site that is an exact stretch of another one takes that name."""
    sites = {o: str(v[0]).upper() for o, v in seqs.items() if v and v[0] and cards.get(o, {}).get("mcs")}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        if slug not in sites or not re.search(r"\(\d+-\d+\) \(.+\)$", re.sub(r"_\d+$", "", raw)):
            continue
        got = str(f.extract(rec.seq)).upper()
        fits = [(len(q), o, q.find(got)) for o, q in sites.items() if o != slug and len(got) >= 30 and got in q]
        if not fits:
            continue
        size, other, at = min(fits)
        rec.features = [g for g in rec.features if g is f or raw not in map(str, g.qualifiers.get("parent", []))]
        f.qualifiers["db_xref"] = [PART_IRI + other]
        name = cards[other].get("name", other)
        rename(rec, f, name if size == len(got) else f"{name} ({at + 1}-{at + len(got)})")


def flag_variants(rec, cards: dict) -> None:
    """DYKDDDD without its last K, read in a frame of a protein: the FLAG epitope in a shorter form."""
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from seqmake.annotate.orf_detect import detect_orfs
    if "FLAG" not in cards:
        return
    n = len(rec.seq)
    for o in detect_orfs(rec, min_length_aa=100, start_codons={"ATG"}).orfs:
        if len(o.segments or []) > 1:
            continue
        for m in re.finditer("DYKDDDD(?!K)", o.protein_seq):
            a, b = (o.start + 3 * m.start(), o.start + 3 * m.end()) if o.strand == 1 else (o.end - 3 * m.end(), o.end - 3 * m.start())
            f = SeqFeature(SimpleLocation(a, b, o.strand), type="misc_feature", qualifiers={"label": [f"{cards['FLAG'].get('name', 'FLAG')} (1-21)"], "db_xref": [PART_IRI + "FLAG"], "truncated": ["yes"]})
            if 0 <= a < b <= n and str(f.extract(rec.seq).translate()) == "DYKDDDD" and not any("FLAG" in slug_of(g) and _overlap(f, g) for g in rec.features):
                rec.features.append(f)
