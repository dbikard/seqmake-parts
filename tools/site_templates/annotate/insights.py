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

from seqmake.annotate.label_format import change_tokens, piece_range
from seqmake.annotate.orf_detect import detect_orfs
from seqmake.annotate.qualifiers import is_minor

PART_IRI = "https://w3id.org/seqmake/parts/part/"
MAX_FINDINGS = 5
MAX_INTRON_BP = 6000
MIN_PIECE_BP = 40           # shorter pieces are listed in the table, never a finding
MIN_GAP_BP = 300            # an unexplained stretch worth naming
MIN_ORF_AA = 100
MIN_FUSED_BP = 120          # ... and one that is part of a gene fused to a known part
MIN_REPEAT_BP = 400         # the shortest exact repeat reported
K = 40                      # seed length of the repeat search

# Origins that keep a plasmid in a cell. Phage f1 (single-stranded packaging) and
# the SV40 origin and oriP (which need T antigen or EBNA1 from the host cell) are not
# here: carrying one does not by itself say where the plasmid replicates.
_NOT_A_REPLICON = re.compile(r"^(f1_ori|SV40_ori|oriP|SV40)")
_CENTRAL = {"rep_origin"}


def slug_of(f) -> str:
    for x in f.qualifiers.get("db_xref", []):
        if str(x).startswith(PART_IRI):
            return str(x)[len(PART_IRI):]
    return ""


def _label(f) -> str:
    label = str((f.qualifiers.get("label") or [f.type])[0])
    for note in f.qualifiers.get("note", []):
        m = re.search(r"original_label: (.+)$", str(note))
        if m:
            return m.group(1).strip()
    return label


def spans(f) -> list[tuple[int, int]]:
    return [(int(p.start), int(p.end)) for p in f.location.parts]


def _size(f) -> int:
    return sum(e - s for s, e in spans(f))


def whole_circle(f, n: int) -> bool:
    """Its pieces cover the whole plasmid, wherever they start."""
    at = 0
    for s, e in sorted(spans(f)):
        if s > at:
            return False
        at = max(at, e)
    return at >= n


def bounds(f, n: int) -> tuple[int, int]:
    """1-based inclusive start and end, clockwise; start > end over the origin."""
    ps = sorted(spans(f))
    if whole_circle(f, n):
        return 1, n
    if len(ps) > 1 and ps[0][0] == 0 and ps[-1][1] == n:
        # the piece that touches the end of the record comes first
        i = next(k for k in range(1, len(ps)) if ps[k][0] > ps[k - 1][1])
        return ps[i][0] + 1, ps[i - 1][1]
    return ps[0][0] + 1, ps[-1][1]


def coverage_mask(feats, n: int) -> bytearray:
    mask = bytearray(n)
    for f in feats:
        for s, e in spans(f):
            mask[s:e] = b"\x01" * (e - s)
    return mask


def _covered(f, mask) -> float:
    return sum(sum(mask[s:e]) for s, e in spans(f)) / max(1, _size(f))


def top_parts(rec) -> list:
    """Features that are catalog parts (they carry a part IRI)."""
    return [f for f in rec.features if f.location is not None and slug_of(f)]


def is_piece_of_part(f, cards: dict) -> bool:
    """Only part of the part is here. The engine calls a match whole from 90% of the
    length; a gene that lost 15 bases or more at either end is a piece whatever its
    length, since it may have lost its start or its frame's end."""
    span = piece_range(str(f.qualifiers["label"][0]))
    if span is None:
        return False
    c = cards.get(slug_of(f), {})
    lost = max(span[0] - 1, (c.get("bp") or span[1]) - span[1])
    return bool(f.qualifiers.get("truncated")) or (c.get("feature_type") == "CDS" and lost >= 15)


def _pct(x: float) -> str:
    p = 100 * x
    return "less than 1%" if p < 1 else f"{p:.0f}%"


def _names(card: dict, fallback: str) -> str:
    """What a biologist calls it first, the catalog's precise name after it."""
    name = card.get("name") or fallback
    common = re.sub(r" \([^()]*\)$", "", card.get("common") or "")     # one bracket is enough
    return f"{common} ({name})" if common and not _key(name).startswith(_key(common)) else name


def _join(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


# ------------------------------------------------------------------ findings

def also_in(slug: str, a: int, b: int, cards: dict, seqs: dict) -> list[str]:
    """Names of the other parts that hold bases a-b (from 1) of this one: compared as
    protein when the part is kept as one, else as DNA on either strand."""
    dna, prot = seqs.get(slug, ("", ""))
    key, i = (prot[(a - 1) // 3:b // 3], 1) if prot else (dna.split("|")[0][a - 1:b], 0)
    if len(key) < 15:
        return []
    return sorted({_names(cards.get(k, {}), k) for k, v in seqs.items() if k != slug and key in v[i]})


def _changes_of_piece(f, a: int, b: int, seq: tuple | None, rec) -> str:
    """The residues in which a piece of a gene differs from the catalog's, when the two line up."""
    prot = (seq[1] or "").rstrip("*") if seq else ""
    if not prot or b > 3 * len(prot) + 3 or _size(f) != b - a + 1:
        return ""
    skip = -(a - 1) % 3
    first = (a - 1 + skip) // 3
    read = str(f.extract(rec.seq))[skip:]
    got = str(type(rec.seq)(read[:len(read) // 3 * 3]).translate())
    diff = [f"{x}{first + i + 1}{y}" for i, (x, y) in enumerate(zip(prot[first:], got)) if x != y and not (first + i == 0)]
    return "" if not diff or len(diff) > max(3, len(got) // 10) else _join(diff) if len(diff) <= 6 else f"{len(diff)} changed residues"


def pieces(rec, cards: dict, seqs: dict) -> list[dict]:
    """A piece of a part, where nothing whole explains the same bases."""
    n = len(rec.seq)
    parts = top_parts(rec)
    whole = [f for f in parts if not is_piece_of_part(f, cards)]
    mask = coverage_mask(whole, n)
    whole_slugs = {slug_of(f) for f in whole}
    by_slug: dict[str, list] = {}
    for f in parts:
        c = cards.get(slug_of(f), {})
        if not is_piece_of_part(f, cards) or c.get("mcs") or _covered(f, mask) > 0.3 or f.qualifiers.get("split"):
            continue
        by_slug.setdefault(slug_of(f), []).append(f)
    out = []
    for slug, fs in by_slug.items():
        c = cards.get(slug, {})
        big = [f for f in fs if _size(f) >= MIN_PIECE_BP]
        if not big or not c.get("bp"):
            continue
        big.sort(key=_size, reverse=True)
        f = big[0]
        held = set()                    # two copies of the same stretch count once
        for g in big:
            u, v = piece_range(str(g.qualifiers["label"][0])) or (0, 0)
            held.update(range(u, v + 1))
        total = min(1.0, len(held) / c["bp"])
        a, b = piece_range(str(f.qualifiers["label"][0]))
        name = _names(c, slug)
        s, e = bounds(f, n)
        if total >= 0.9:            # nearly whole: a gene that lost an end is worth a line
            lost = [f"first {a - 1:,}" if a - 1 >= 15 else "", f"last {c['bp'] - b:,}" if c["bp"] - b >= 15 else ""]
            lost = [x for x in lost if x]
            if c.get("coding") and c.get("feature_type") == "CDS" and len(big) == 1 and lost and slug not in whole_slugs:
                out.append({"kind": "piece", "tone": "found", "slug": slug, "start": s, "end": e,
                            "minor": max(a - 1, c["bp"] - b) < 30 or (a > 1 and b == c["bp"] and a <= 151 and _runs_in(f, rec)),
                            "score": 66, "title": f"{name} without its {_join(lost)} bases",
                            "text": f"The rest of the gene, positions {a:,}\u2013{b:,} of {c['bp']:,}, is here."})
                # the lost beginning may stand further up: something was put into the gene
                q = seqs.get(slug, ("", ""))[1]
                if a - 1 >= 15 and (a - 1) % 3 == 0 and len(q) >= 40:
                    ring = rec.seq.upper() + rec.seq.upper()
                    st, far = f.location.strand, min(n - _size(f), 12000)
                    up = str(ring[(s - 1 - far) % n:(s - 1 - far) % n + far]) if st != -1 else str(ring[e:e + far].reverse_complement())
                    frames = [_translate(rec, up[k:]).rfind(q[:(a - 1) // 3]) * 3 + k for k in range(3)]
                    if (at := max(frames)) >= 0:
                        gap = far - at - (a - 1)
                        x = (s - 1 - far + at) % n + 1 if st != -1 else (e + far - at - (a - 1)) % n + 1
                        out[-1] |= {"title": f"{name} is interrupted", "minor": out[-1]["minor"] or slug.startswith("lacZalpha"),
                                    "text": f"Its first {a - 1} bases are at {x:,}\u2013{(x + a - 3) % n + 1:,} and the rest at {s:,}\u2013{e:,}, with {gap:,} bp in between."}
                if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                    out[-1]["text"] += f" It carries {changed}."
                # a cloning site between the start codon and the rest: the gene is read all the same
                if slug.startswith("lacZalpha") and "interrupted" not in out[-1]["title"] and a > 1 and (a - 1) % 3 == 0:
                    ring = str(rec.seq + rec.seq).upper()
                    up = ring[(s - 1 - 600) % n:(s - 1 - 600) % n + 600] if f.location.strand != -1 else str((rec.seq + rec.seq)[e:e + 600].reverse_complement()).upper()
                    read = _translate(rec, up).rpartition("*")[2]
                    if (m := read.find("M")) >= 0:
                        out[-1] |= {"minor": True, "title": f"{name} with another beginning",
                                    "text": f"Its reading frame is open from a start codon {3 * (len(read) - m):,} bases before the stretch that matches (positions {a:,}\u2013{b:,} of {c['bp']:,})."
                                            + (f" The rest carries {changed}." if changed else "")}
            continue
        exon = split_gene(f, seqs.get(slug, ("", ""))[1], rec) if len(big) == 1 and not slug.startswith("lacZalpha") else None
        if exon:                        # an intron holds no origin and no resistance gene
            x, y = (e, exon[0]) if f.location.strand != -1 else (exon[1], s)
            y += n if y < x else 0
            if any(_overlap_span(g, x, y, n) >= 0.5 * _size(g) and (g.type == "rep_origin" or cards.get(slug_of(g), {}).get("marker") or "oriT" in slug_of(g)) for g in parts):
                exon = None
        if exon:
            out.append({"kind": "piece", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 40,
                        "title": f"{name} is split by an intron",
                        "text": f"This is its first exon. The rest of the protein is coded at {exon[0]:,}–{exon[1]:,}."})
            continue
        cite = {}
        if len(big) == 1:
            title = f"A piece of {name}"
            text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}, "
                    f"{_pct(total)} of it.")
            if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                text += f" It is not the same all along: it carries {changed}."
                forms = c.get("forms") or {}
                text += "".join(f" {forms[t]['text']}" for t in re.findall(r"[A-Z]\d+[A-Z*]", changed) if t in forms)
                m = re.match(r"(\d+) ", changed)
                k = int(m[1]) if m else len(re.findall(r"\b[A-Z]\d+[A-Z*]\b", changed))
                if k >= 4 and k > 0.04 * _size(f) / 3:
                    title = f"A piece of {name}, or of a relative"
            elif (m := re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", re.sub(r"_\d+$", "", str(f.qualifiers["label"][0])))):
                k = int(m[1]) if m[1] else m[2].count(",") + 1
                text += f" {'One base differs' if k == 1 else f'It differs in {k} places'}."
            if slug in whole_slugs:
                title = f"An extra piece of {name}"
                text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of {name}. "
                        "A complete copy is also on this plasmid.")
            # a fluorescent protein cut in two at one of its loops is made so (BiFC): the halves
            # end or start at residue 155 to 173, and the match may run a few residues into a linker
            if any("fpbase" in r[2] for r in c.get("relatives", [])) and (a <= 9 and 450 <= b <= 525 or b >= c["bp"] - 12 and 460 <= a <= 525):
                title = f"{'The first' if a <= 9 else 'The last'} part of {name}, about {'two thirds' if a <= 9 else 'one third'}"
                text = ("Fluorescent proteins are split near here for complementation assays (BiFC): the two halves light up "
                        "when the proteins they are fused to meet.")
                cite = {"source": "PMID 11983170", "url": "https://pubmed.ncbi.nlm.nih.gov/11983170/"}
                if mate := _other_half(f, a <= 9, parts, cards, rec):
                    if a > 9:
                        continue        # told with the first part
                    x, y = bounds(mate, n)
                    title = f"A fluorescent protein with an insert: {name}"
                    text = (f"Its {'last' if a <= 9 else 'first'} part is at {x:,}\u2013{y:,}, in the same reading frame: "
                            "one protein, with other residues put into it.")
                    cite = {}
                if changed := _changes_of_piece(f, a, b, seqs.get(slug), rec):
                    text += f" This part carries {changed}."
            ring = str(rec.seq + rec.seq).upper()
            behind = ring[e - 6:e + 40] if f.location.strand != -1 else str((rec.seq + rec.seq)[(s - 41) % n:(s - 41) % n + 46].reverse_complement()).upper()
            intron = c.get("coding") and b < c["bp"] - 30 and re.search("GTAAGTTTAAA|GTAAGTTTGAT", behind)
            if intron:                  # the synthetic introns of worm vectors
                title = f"An exon of {name}"
                text = f"These {_size(f):,} bp are positions {a:,}–{b:,} of {name}. A synthetic intron of the kind used in worm vectors follows, so the gene goes on behind it."
            if c.get("feature_type") == "CDS" and a <= 3 and b < c["bp"] - 30 and _stops_after(f, rec) and not cite and not _runs_in(f, rec):
                text += " It starts at the start codon and a stop codon follows: a shortened gene."
            if c.get("coding") and a > 60 and b >= c["bp"] - 3 and _stops_after(f, rec) and (whole_frame := _frame_before(f, rec)) >= 60:
                text += f" It is the end of a reading frame of {whole_frame + _size(f) // 3:,} residues."
            others = also_in(slug, a, b, cards, seqs)
            if others:
                text += (f" {_join(others)} {'has' if len(others) == 1 else 'have'} the same stretch."
                         if len(others) <= 3 else
                         f" {len(others)} other parts have the same stretch, among them {_join(others[:2])}.")
        else:
            where = _join([f"{x:,}–{y:,}" for x, y in (bounds(g, n) for g in big[:4])])
            twice = len(held) < 0.75 * sum(map(_size, big))         # mostly the same stretch each time
            title = f"{len(big)} {'similar' if twice else 'separate'} pieces of {name}"
            text = (f"They sit at {where} and " + (f"match much the same stretch of the part, {_pct(total)} of it." if twice else
                                                   f"together make up {_pct(total)} of the part.")
                    + (" A complete copy is also on this plasmid." if slug in whole_slugs else ""))
        if slug in whole_slugs and "LTR" in slug and len(big) == 1 and any(
                slug_of(g) == slug and not is_piece_of_part(g, cards) and _size(g) >= 0.97 * c.get("bp", 0) for g in top_parts(rec)):
            title = f"A shorter copy of the {name}"
            text = (f"These {_size(f):,} bp match positions {a:,}–{b:,} of it. The whole one is also on this plasmid.")
        q = seqs.get(slug, ("", ""))[0].partition("|")[0].upper()
        if len(big) == 1 and "differ" not in text and "It is not the same" not in text and "carries" not in text and len(q) == c["bp"] and _size(f) == b - a + 1 \
                and (k := sum(x != y for x, y in zip(str(f.extract(rec.seq)).upper(), q[a - 1:b]))):
            text += f" {'One base differs' if k == 1 else f'It differs in {k} places'}."
        score = 40 + min(30, _size(f) / 20) + (12 if c.get("coding") else 0) \
            - (15 if slug in whole_slugs else 0) - (14 if is_minor(f) else 0)
        # a second LTR cut short is how many retroviral vectors are built, no leftover
        minor = all(map(is_minor, big)) or (slug in whole_slugs and "LTR" in slug) or (not c.get("coding") and _size(f) < 150) \
            or slug.startswith("lacZalpha")            # left over beside the cloning site of many vectors
        out.append({"kind": "piece", "tone": "found", "minor": minor, "title": title, "text": text,
                    "start": s, "end": e, "slug": slug, "score": score, **cite})
    return out


def other_replicon(rec, own: list, cards: dict) -> list[dict]:
    """An origin or replication protein that the visitor's file names and no catalog part covers, next to a
    known origin: the plasmid may replicate somewhere this page cannot name."""
    n, parts = len(rec.seq), top_parts(rec)
    known = [f for f in parts if cards.get(slug_of(f), {}).get("feature_type") == "rep_origin"]
    if not known:
        return []
    mask = coverage_mask([f for f in parts if slug_of(f)], n)
    ring = str(rec.seq).upper() * 3
    ring += "|" + ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    mine = []
    for f in own:
        if f.location is None or _covered(f, mask) > 0.3:
            continue
        name = f"{own_label(f)} {' '.join(map(str, f.qualifiers.get('product', [])))}"
        if f.type == "rep_origin" and _size(f) >= 60 and not re.search(r"\bf1\b|M13|phage|SV40|ssDNA|single.strand|transfer", name, re.I) \
                or f.type in ("CDS", "gene") and _size(f) >= 300 and re.search(r"\bRep[ABCE]?\b|replication (?:initiat|protein|associated|factor)|plasmid replication", name) \
                and not re.search(r"repressor|reporter|repeat|AAV|gemini|\b[AL]?C[1-4]\b", name, re.I) and "TAATATTAC" not in str(f.extract(rec.seq)).upper() + ring[bounds(f, n)[0] - 1 + n - 400:bounds(f, n)[1] + n + 400]:
            mine.append(f)
    if not mine:
        said = rec.annotations.get("said", "")
        hosts = profile(rec, cards)["replicates_in"]
        # AAV and lentiviral transfer plasmids are called shuttles too: they have no second origin
        if hosts == ["E. coli"] and re.search(r"\bshuttle (?:vector|plasmid)", said, re.I) and not any(re.search(r"ITR|LTR|lox|FRT", slug_of(f)) for f in parts):
            f = known[0]
            s, e = bounds(f, n)
            return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 61,
                     "title": "Your file speaks of a shuttle vector",
                     "text": "This page recognises only its origin for E. coli. If the plasmid also replicates in another host, the catalog has no part for that origin yet."}]
        return []
    f = min(mine, key=lambda f: (f.type != "rep_origin", bounds(f, n)[0]))
    s, e = bounds(f, n)
    label = own_label(f)
    # only a piece of an origin beside it: the one the file names is the first that works
    if not any(replicates(g, cards) for g in known):
        return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 62,
                 "title": "Your file names a replicon the catalog does not have",
                 "text": f"{'It marks an origin' if label in ('rep_origin', 'origin', 'ori') else 'It calls it ' + chr(8220) + label + chr(8221)}, at {s:,}\u2013{e:,}. This page cannot say in which hosts it works."}]
    return [{"kind": "design", "tone": "found", "minor": False, "slug": "", "start": s, "end": e, "score": 62,
             "title": "Your file names a replicon the catalog does not have",
             "text": f"{'It marks an origin' if label in ('rep_origin', 'origin', 'ori') else 'It calls it ' + chr(8220) + label + chr(8221)}, at {s:,}\u2013{e:,}. The hosts listed on this page may be incomplete."}]


def unread_markers(rec, cards: dict) -> list[dict]:
    """A resistance gene without a start codon, with a stop codon before it in its frame, selects
    nothing as it stands. Behind an FRT site that is the design (pcDNA5/FRT)."""
    import design as D
    n, out = len(rec.seq), []
    parts = top_parts(rec)
    if any(cards.get(slug_of(g), {}).get("feature_type") == "intron" for g in parts):
        return []
    for f in parts:
        c = cards.get(slug_of(f), {})
        s, e = bounds(f, n)
        if not c.get("marker") or not c.get("coding") or is_piece_of_part(f, cards) or s > e or "[" in str(f.qualifiers["label"][0]) or D._is_read(f, rec):
            continue
        f.qualifiers["unread"] = ["yes"]
        name, st = _names(c, slug_of(f)), f.location.strand
        # what stands right before it by design: a recombination site, a splice acceptor, a 2A peptide behind one
        door = next((g for g in parts if re.search(r"^FRT|^lox|att[BP]|splice_acceptor|^[PTEF]2A", slug_of(g))
                     and ((s - bounds(g, n)[1] if st == 1 else bounds(g, n)[0] - e) - 1) % n <= 60), None)
        frt = door is not None
        out.append({"kind": "broken", "tone": "found" if frt else "check", "minor": False, "slug": slug_of(f), "start": s, "end": e, "score": 90,
                    "title": f"{name} has no start codon here",
                    "text": f"It begins right behind the {_names(cards.get(slug_of(door), {}), slug_of(door))}: the gene can only be read once it is joined to a start codon, in the genome for instance." if frt else
                            "In its reading frame a stop codon comes before it, with no start codon in between. Unless it is made to be joined to one in the genome, it gives no resistance: worth checking."})
    return out


def broken_markers(rec, cards: dict) -> list[dict]:
    """The only resistance gene in sight is incomplete. Published plasmids carry
    many cut-down markers next to a whole one (a site used for cloning, a
    knock-out cassette): those are pieces, not something to check."""
    n = len(rec.seq)
    parts = top_parts(rec)
    if any(cards.get(slug_of(f), {}).get("marker") for f in parts if not is_piece_of_part(f, cards)):
        return []
    out = []
    for f in parts:
        c = cards.get(slug_of(f), {})
        frac = _size(f) / max(1, c.get("bp") or 1)
        if not c.get("marker") or not is_piece_of_part(f, cards) or frac < 0.3:
            continue
        s, e = bounds(f, n)
        a, b = piece_range(str(f.qualifiers["label"][0]))
        if frac >= 0.9 and a == 1:      # a few codons short at its end: vectors carry such forms
            continue
        out.append({"kind": "marker", "tone": "check", "slug": slug_of(f), "start": s, "end": e,
                    "score": 95, "minor": False, "title": f"The only resistance gene found, {c['marker']}, is incomplete",
                    "text": f"Positions {a:,}–{b:,} of {c['bp']:,} were matched ({_pct(frac)}). "
                            "Worth checking if you select with it."})
    return out


def _inside_unchanged(f, rec, cards: dict) -> bool:
    """The feature lies in a larger catalog part that is here whole and unchanged: its
    differences belong to that part (the two dTomato halves of a tdTomato)."""
    return any(g is not f and _size(g) > _size(f) and slug_of(g) and slug_of(g) != slug_of(f)
               and (re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])) == cards.get(slug_of(g), {}).get("name")
                    or not cards.get(slug_of(f), {}).get("coding") and not is_piece_of_part(g, cards))
               and _overlap(f, g) == _size(f) for g in rec.features)


def _all_changes(f, rec, part, most: int = 12) -> list[str]:
    """Every changed residue of a whole protein, where the map only gives their number."""
    q = ((part or ("", ""))[1] or "").rstrip("*")
    dna = f.extract(rec.seq)
    if not q or len(dna) % 3:
        return []
    got = str(dna.translate()).rstrip("*")
    d = next((d for d in range(0, 4) if len(got) == len(q) - d or d == 0 and len(got) == len(q)), None)
    if d is None:
        return []
    diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[d:], got), d + 1) if x != y and i > 1]
    return diff if 0 < len(diff) <= most else []


def paper_numbers(residues: list, c: dict) -> list[str]:
    """The changes as papers number them, where that is known for all of them and differs
    from counting residues of the protein: EGFP's extra valine makes V163A residue 164."""
    out = []
    for t in residues:
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", t)
        off = next((o for lo, hi, o in c.get("numbering", []) if m and lo <= int(m[2]) <= hi), None)
        if off is None:
            return []
        out.append(f"{m[1]}{int(m[2]) - off}{m[3]}")
    return out if out != residues else []


def missing_ends(here: str, q: str) -> list[tuple[str, int]]:
    """Which ends of a part are not in this copy, eight bases or more, though the rest may have changes."""
    out = []
    if len(q) - len(here) < 8 or len(here) < 40:
        return out
    room = min(len(q) - 24, len(q) * 2 // 5)
    for which, a, b in (("first", here[:24], q), ("last", here[::-1][:24], q[::-1])):
        off, at = min((sum(x != y for x, y in zip(a, b[k:k + 24])), k) for k in range(room + 1))
        if off <= 3 and at >= 8:
            out.append((which, at))
    return out if sum(k for _, k in out) <= len(q) - len(here) + 40 else []      # what the copy has more of elsewhere


def _other_half(f, first: bool, parts: list, cards: dict, rec):
    """The other end of a fluorescent protein, further on in the same open frame."""
    n, st = len(rec.seq), f.location.strand
    s, e = bounds(f, n)
    for g in parts:
        c, span = cards.get(slug_of(g), {}), piece_range(str(g.qualifiers["label"][0]))
        if g is f or not span or g.location.strand != st or not any("fpbase" in r[2] for r in c.get("relatives", [])):
            continue
        if not (span[1] >= c["bp"] - 12 and span[0] >= 380 if first else span[0] <= 9 and span[1] <= 560):
            continue
        x, y = bounds(g, n)
        lo, hi = (e, x - 1) if first == (st == 1) else (y, s - 1)       # what lies between, 0-based
        gap = (hi - lo) % n
        if gap > 900:
            continue
        mid = (rec.seq + rec.seq)[lo % n:lo % n + gap]
        mid = mid if st == 1 else mid.reverse_complement()
        lead = (-(piece_range(str((f if first else g).qualifiers["label"][0]))[1])) % 3      # bases that finish the last codon
        if (gap - lead) % 3 == (1 - (span[0] if first else piece_range(str(f.qualifiers["label"][0]))[0])) % 3 \
                and "*" not in str(mid[lead:lead + (gap - lead) // 3 * 3].translate()):
            return g
    return None


def count_label(tokens: list) -> bool:
    return bool(tokens) and re.match(r"\d+ (?:changes|mutations)", tokens[0]) is not None


def _goes_on(f, rec) -> bool:
    """No stop codon at the end of a gene, nor right behind it."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    ring = rec.seq + rec.seq
    behind = ring[e:e + 3] if f.location.strand != -1 else ring[(s - 4) % n:(s - 4) % n + 3].reverse_complement()
    return "*" not in str((f.extract(rec.seq) + behind).translate())


def _same_end(f, rec, prot: str) -> bool:
    """Whether a gene's last twenty residues are those of the catalog's protein."""
    got = str(f.extract(rec.seq)[-3 * (_size(f) // 3):].translate()).rstrip("*")
    return not prot or got[-20:] == prot.rstrip("*")[-20:]


def _ends_text(gone) -> str:
    return " and ".join(f"its {w} {k} bases" for w, k in gone)


def differences(rec, cards: dict, seqs: dict | None = None) -> list[dict]:
    """Whole parts whose sequence differs from the catalog's, and which annotated
    element the changes fall in."""
    n = len(rec.seq)
    seen: dict[tuple, dict] = {}
    for f in top_parts(rec):
        raw = str(f.qualifiers["label"][0])
        if is_piece_of_part(f, cards) or is_minor(f) or _inside_unchanged(f, rec, cards):
            continue
        slug = slug_of(f)
        c = cards.get(slug, {})
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        # a residue read as X comes from an undetermined base: it is not known to differ
        tokens = [t for t in [*dna, *residues] if not re.fullmatch(r"\d+-\d+|[A-Z]\d+X|[acgt]\d+[^acgt]", t)]
        both = (seqs or {}).get(slug) or ("", "")
        short = [] if c.get("coding") else missing_ends(str(f.extract(rec.seq)).upper(), both[0].partition("|")[0].upper())
        s, e = bounds(f, n)
        start = rec.annotations.get("starts", {}).get((slug, e if f.location.strand == 1 else s))
        if start:
            start = f"The copy here begins {'-'.join(start[0])}, where the catalog's part has {'-'.join(start[1])}."
        tail = rec.annotations.get("tails", {}).get((slug, s, e))
        if tail and not (tokens and re.match(r"\d+ (?:changes|mutations)", tokens[0])):
            start = " ".join(x for x in (start, f"The last {tail} residues of the catalog's part are not here.") if x)
            if not tokens:
                seen[(slug, s, "tail")] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 30,
                                           "title": f"{_names(c, slug)} without its last {tail} residues", "text": start}
                continue
        if not tokens and start:
            seen[(slug, s, "start")] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 30,
                                        "title": f"{_names(c, slug)} with another beginning", "text": start + (" The rest is the same." if _same_end(f, rec, both[1]) else "")}
            continue
        if not tokens and short:
            seen[(slug, s)] = {"kind": "difference", "tone": "found", "minor": True, "slug": slug, "start": s, "end": e, "score": 28,
                               "title": f"{_names(c, slug)} without {_ends_text(short)}", "text": f"The other {_size(f):,} bases of the part are here."}
            continue
        if not tokens or raw == c.get("name") or re.sub(r"_\d+$", "", raw) == c.get("name"):
            continue
        name = _names(c, slug)
        key = (slug, tuple(tokens))
        if key in seen:
            continue
        hit = []
        inside = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", [])) and not slug_of(g)]
        spots = [g for g in inside if str(g.qualifiers["label"][0]) in tokens]
        for child in inside:
            # a sub-feature may have changes in its own name (the operators of PA1lacO-1): that is the part as it is
            if not spots or any(_overlap(child, g) for g in spots):
                lab = str(child.qualifiers["label"][0])
                base, cd, cr = change_tokens(lab)
                if (cd or cr) and base and base not in hit:
                    hit.append(base)
        broken = any(re.search(r"^[A-Z]\d+\*$|^fs@|start lost", t) for t in residues)
        forms = c.get("forms") or {}
        known = [forms[t]["text"] for t in tokens if t in forms]
        if form := known_form(f, rec, c):
            known = [form["text"]]
        cite = form or next((forms[t] for t in tokens if t in forms), {})
        # the residue behind the start codon is changed by many cloning sites and Kozak sequences
        at_start = bool(residues) and not dna and all(re.fullmatch(r"[A-Z][23][A-Z]", t) for t in residues)
        # and the very last one by what a gene was joined to
        at_start = at_start or len(residues) == 1 and not dna and re.fullmatch(rf"[A-Z]{len((seqs or {}).get(slug, ('', ''))[1].rstrip('*'))}[A-Z]", residues[0]) is not None
        usual = not broken and (bool(form) or all(forms.get(t, {}).get("usual") for t in tokens))
        s, e = bounds(f, n)
        size = len(both[1].rstrip("*"))
        if residues and not dna and not count_label(tokens) and size >= 60 and all(int(re.sub(r"\D", "", t) or 0) >= size - 5 for t in residues) \
                and _size(f) == 3 * size and _goes_on(f, rec):
            seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": True, "score": 30,
                         "title": f"{name} ends in another way", "text": f"Its last residues differ ({_join(residues)}), and the reading frame goes on behind them."}
            continue
        what = "residue" if residues else "base"
        if "(split by an intron)" in raw or "(with introns)" in raw:
            continue
        count = re.match(r"(\d+) (?:changes|mutations)", tokens[0])
        k = int(count.group(1)) if count else len(tokens)
        text = (f"Your copy carries {_join(tokens)}." if not count
                else f"Your copy differs from the catalog's {name} at {k} positions." if c.get("coding")
                else f"Your copy differs from the catalog's {name} by at least {k} single changes." if len(both[0].partition("|")[0]) <= 3000
                else f"Your copy differs from the catalog's {name} at {k} places.")
        if short:
            text += f" It also lacks {_ends_text(short)}."
        elif count and not residues and abs(gap := _size(f) - int(c.get("bp") or _size(f))) >= 5:
            text = text.rstrip(".") + (f", {abs(gap)} of them because it is {'longer' if gap > 0 else 'shorter'}." if k > abs(gap) and "at least" in text
                                        else f". It is {abs(gap)} bp {'longer' if gap > 0 else 'shorter'}.")
        if count and c.get("coding") and (told := _all_changes(f, rec, (seqs or {}).get(slug))):
            text, k = f"Your copy carries {_join(paper_numbers(told, c) or told)}.", len(told)
            # all of them side by side at one end: a gene that ends, or starts, in other sequence
            at, size = [int(t[1:-1]) for t in told], len(seqs[slug][1].rstrip("*"))
            tail, head = at[-1] >= size - 1 and at[0] > size - 15, at[0] <= 3 and at[-1] < 15
            if (tail or head) and len(at) >= 0.7 * (at[-1] - at[0] + 1) and not known and not broken:
                got = str(f.extract(rec.seq).translate()).rstrip("*")
                shift = size - len(got)
                part_of = slice(at[0] - 1, size) if tail else slice(0, at[-1])
                more = ""
                if tail:                # the frame may go on past the part's own end
                    ring = str(rec.seq + rec.seq + rec.seq)
                    x, y = bounds(f, n)
                    y += n if y < x else 0
                    on = ring[y:y + 300] if f.location.strand != -1 else str((rec.seq + rec.seq)[(x - 301) % n:(x - 301) % n + 300].reverse_complement())
                    from Bio.Seq import Seq
                    more = str(Seq(on[:len(on) // 3 * 3]).translate()).partition("*")[0]
                    if "*" in str(f.extract(rec.seq).translate()):
                        more = ""
                seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e, "minor": True, "score": 30,
                             "title": f"{name} {'ends' if tail else 'starts'} in another way",
                             "text": f"Its {'last' if tail else 'first'} residues read {got[max(0, part_of.start - shift):part_of.stop - shift]}{more if len(more) <= 30 else ', and the frame goes on'}, "
                                     f"where the catalog's part has {seqs[slug][1].rstrip('*')[part_of]}. The rest is the same."}
                continue
        if not count and (papers := paper_numbers(residues, c)):
            text += f" Papers number {'it' if len(residues) == 1 else 'them'} {_join(papers)}."
        if start:
            text += " " + start
        if blank := len(re.findall("[^ACGT]", str(f.extract(rec.seq)).upper())):
            text += f" {blank} of its bases {'is' if blank == 1 else 'are'} undetermined in your file."
        if known:
            text += " " + " ".join(dict.fromkeys(known))
        elif hit:
            text += f" {'The change is in' if k == 1 else 'The changes touch'} its {_join([h for h in hit if "crossover" in h] or hit[:3])}.".replace(" / 7 bp overlap", "")
        if slug == "loxP" and any("spacer" in x for x in hit):
            text += " Cre joins two sites whose spacers match, so this one may not recombine with a loxP (PMID 9714735)."
        crossover = slug.startswith("phiC31_att") and any("crossover" in x for x in hit)
        if crossover:
            text += (" The two bases where the strands are exchanged decide which sites join, and in which direction (PMID 15009897). "
                     "Sites with other bases there are used in pairs, to join several fragments in order (PMID 24225316).")
        if broken:
            start_only = not any(re.search(r"^[A-Z]\d+\*$|^fs@", t) for t in residues)
            title, why = ((f"The start codon of {name} is changed", " Worth checking.") if start_only else
                          (f"The reading frame of {name} is interrupted",
                           " The protein would stop early or change after that point. Worth checking."))
            seen[key] = {"kind": "broken", "tone": "check", "score": 98, "slug": slug, "start": s, "end": e,
                         "title": title, "minor": False, "text": text + why}
            continue
        # a component's changes are those of the whole it belongs to, which is told on its own
        within = any(g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and not is_piece_of_part(g, cards)
                     and _size(g) > 1.1 * _size(f) and _overlap(f, g) >= 0.95 * _size(f) for g in top_parts(rec))
        # several changes nobody has described: it may be a natural relative and not our part, changed
        kin = " or a relative," if not known and not usual and not broken and (k >= 3 if c.get("coding") else k >= 3 and _size(f) < 300) else ""
        seen[key] = {"kind": "difference", "tone": "found", "slug": slug, "start": s, "end": e,
                     "title": f"{name}{kin} with {k} {'difference' if not residues and (count or any(re.search("ins|del|Δ|dup", t) for t in tokens)) else what + ' change'}{'s' if k != 1 else ''}{', without ' + _ends_text(short) if short else f', without its last {tail} residues' if tail and start else ', and another beginning' if start else ''}", "text": text,
                     "minor": not crossover and (usual or at_start or within or slug.startswith("lacZalpha") or not (residues or {"-35", "-10"} & {h[-3:] for h in hit})),
                     "score": 34 + (16 if hit else 0) + (14 if residues else 0) - (6 if k > 5 else 0)}
        if cite.get("url"):
            seen[key] |= {"source": cite["source"], "url": cite["url"]}
    return list(seen.values())


def gaps(rec, own=(), least: int = MIN_GAP_BP) -> list[tuple[int, int]]:
    """Stretches of at least MIN_GAP_BP that no catalog feature covers, 0-based
    half-open; on a circular record a gap over the origin has end > n."""
    n = len(rec.seq)
    mask = coverage_mask([f for f in [*rec.features, *own]
                          if f.location is not None and f.type not in ("source", "CDS_unknown")
                          and "fusion" not in f.qualifiers.get("source", [])], n)
    runs, i = [], 0
    while i < n:
        if mask[i]:
            i += 1
            continue
        j = i
        while j < n and not mask[j]:
            j += 1
        runs.append([i, j])
        i = j
    if rec.annotations.get("topology") == "circular" and len(runs) > 1 \
            and runs[0][0] == 0 and runs[-1][1] == n:
        first = runs.pop(0)
        runs[-1][1] = n + first[1]
    return [(a, b) for a, b in runs if b - a >= least]


def repeat_unit(seq: str) -> tuple[str, int] | None:
    """The unit of 2 to 12 bases that a stretch repeats over most of its length, and how often:
    telomere repeats are no gene, though one of their frames is open."""
    for k in range(2, 13):
        if len(seq) > 60 and sum(x == y for x, y in zip(seq, seq[k:])) >= 0.8 * (len(seq) - k):
            words: dict = {}
            for i in range(len(seq) - k + 1):
                words[seq[i:i + k]] = words.get(seq[i:i + k], 0) + 1
            unit = max(words, key=words.get)
            turns = [unit[i:] + unit[:i] for i in range(k)]
            unit = next((u for u in turns if u in ("TTAGGG", "CCCTAA")), unit)
            return (unit, seq.count(unit)) if len(set(unit)) > 1 else None
    return None


def _past_promoters(rec, o, cards: dict):
    """A frame drawn from an ATG inside the promoter that reads into it starts at the first ATG
    behind the promoter (and behind a T7 promoter that follows it)."""
    from types import SimpleNamespace
    if len(o.segments or []) > 1:
        return o
    lo, hi = (o.segments or [(o.start, o.end)])[0]
    n, at = len(rec.seq), 0
    spots = sorted((bounds(f, n)[0] - 1 - lo, bounds(f, n)[1] - lo) if o.strand == 1 else (hi - bounds(f, n)[1], hi - bounds(f, n)[0] + 1)
                   for f in top_parts(rec) if f.location.strand == o.strand and cards.get(slug_of(f), {}).get("feature_type") == "promoter"
                   and bounds(f, n)[0] <= bounds(f, n)[1])
    for s, e in spots:
        if s <= at + (150 if at else 0) and at < e < hi - lo:
            at = e
    k = o.protein_seq.find("M", (at + 2) // 3) if at else 0
    if k <= 0 or o.length_aa - k < 60:
        return o
    s, e = (lo + 3 * k, hi) if o.strand == 1 else (lo, hi - 3 * k)
    return SimpleNamespace(start=s, end=e, segments=[(s, e)], strand=o.strand, length_bp=e - s, length_aa=o.length_aa - k, protein_seq=o.protein_seq[k:])


def _overlap_span(f, a: int, b: int, n: int) -> int:
    """Bases of ``f`` in the stretch from ``a`` to ``b`` (0-based; ``b`` may lie past the origin)."""
    return sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in spans(f) for d in (0, n))


def unexplained(rec, own=(), cards: dict | None = None, known=()) -> list[dict]:
    """The stretches the catalog does not explain, each with the longest open reading
    frame that fills it, so the visitor can look it up. A frame may run on into a known
    part (a gene fused to a fluorescent protein): then it says which, and a stretch
    shorter than MIN_GAP_BP counts too when such a frame spans it."""
    n = len(rec.seq)
    seq = str(rec.seq).upper()
    orfs = [p for o in detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs for p in _at_2a(rec, _past_promoters(rec, o, cards or {}))]
    big = coverage_mask([f for f in top_parts(rec) if _size(f) >= 90], n)
    coding = [f for f in top_parts(rec) if (cards or {}).get(slug_of(f), {}).get("coding") and _size(f) >= 90]
    out = []
    for a, b in gaps(rec, known, least=MIN_FUSED_BP):
        best, most, partner, rival, opens = None, 0, "", 0, 0
        fits = []                   # of two frames of about one length, the one behind a promoter is the gene
        for o in orfs:
            segs = o.segments or [(o.start, o.end)]
            inside = sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in segs for d in (0, n))
            fused, before = "", 0
            # a frame through several stretches with only short sites and tags between them is one protein
            through = inside >= 0.5 * (b - a) and sum(big[i % n] for s, e in segs for i in range(s, e, 3)) < 0.03 * o.length_bp
            if inside < 0.8 * o.length_bp and not through:      # it leaves the stretch: only into a part read in the same frame
                if inside < max(MIN_FUSED_BP, 0.5 * (b - a)):
                    continue
                # of several parts in the frame, the one next to the stretch
                mate = min((f for f in coding if f.location.strand == o.strand and _in_orf(f, segs)
                            and str(f.extract(rec.seq).translate())[1:21] in o.protein_seq),
                           key=lambda f: min((bounds(f, n)[0] - b) % n, (a - bounds(f, n)[1]) % n), default=None)
                if mate is None:
                    continue
                fused = _names(cards[slug_of(mate)], slug_of(mate))
                if (other := next((r[0] for r in cards[slug_of(mate)].get("relatives") or [] if _label(mate).startswith(r[0])), None)):
                    fused = other
                # it has a start codon of its own: an open frame before it does not make a fusion
                ms, me = bounds(mate, n)
                if str(mate.extract(rec.seq)[:3]).upper() in ("ATG", "GTG", "TTG") and (piece_range(_label(mate)) or (1, 0))[0] == 1 \
                        and ((ms - b) % n if o.strand == 1 else (a - me) % n) < 100:
                    before = o.start % n + 1 if o.strand == 1 else (o.end - 1) % n + 1
                    # unless a tag, another known protein or a gene of the visitor's file is read in that frame
                    ahead = lambda f: f is not mate and f.location is not None and f.location.strand == o.strand and _in_orf(f, segs) \
                        and ((ms - bounds(f, n)[1]) if o.strand == 1 else (bounds(f, n)[0] - me)) % n < o.length_bp
                    if not ((mc := (cards or {}).get(slug_of(mate), {})).get("marker") and "bacteria" in _cells(mc)) and (any(ahead(f) and (cards or {}).get(slug_of(f), {}).get("coding") and _size(f) >= 18
                           and str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()) in o.protein_seq for f in top_parts(rec)) \
                            or any(f.type == "CDS" and f.location is not None and f.location.strand == o.strand and _overlap(f, mate) >= 0.9 * _size(mate)
                                   and _overlap_span(f, a, b, n) >= 90 for f in own) \
                            or any(ahead(f) and (f.type in ("CDS", "gene", "sig_peptide", "transit_peptide") or f.type == "misc_feature" and own_label(f) != f.type) and _size(f) >= 90 and _overlap_span(f, a, b, n) >= 0.5 * _size(f)
                                   and str(f.extract(rec.seq)[3:_size(f) // 3 * 3].translate()).rstrip("*") in o.protein_seq for f in own)):
                        before = 0
            # a tag or a cleavage site in the same frame speaks for it as well
            tagged = any(f.location.strand == o.strand and (cards or {}).get(slug_of(f), {}).get("coding") and _size(f) >= 18
                         and _in_orf(f, segs) and str(f.extract(rec.seq).translate()) in o.protein_seq for f in top_parts(rec))
            # the frame of a gene that the file draws here
            named = any(f.type in ("CDS", "gene") and f.location is not None and f.location.strand == o.strand and _size(f) >= 90 and _overlap_span(f, a, b, n) >= 0.5 * _size(f)
                        and str(f.extract(rec.seq)[3:_size(f) // 3 * 3].translate()).rstrip("*")[-60:] in o.protein_seq for f in own)
            fits.append((inside * (3 if named else 1) * (1.4 if tagged else 1) * (1.4 if _expressed(rec, o.strand, segs, cards or {}) else 1), inside, o, fused, before))
        if fits:
            top, most, best, partner, opens = max(fits, key=lambda x: x[0])
            # a gene and its mirror image can both be open: neither the length nor the codons tell which is read
            rival = next((o.length_aa for score, _, o, fused, _ in fits if o.strand != best.strand and not fused and not partner and score > 0.8 * top), 0)
        size, protein = (best.length_aa, best.protein_seq) if best else (0, "")
        on = False
        # a frame that runs on from a part without a start codon of its own (behind a 2A peptide)
        if run := _runs_on(rec, a, b, cards or {}):
            if 3 * len(run[0]) > 0.7 * most:
                protein, partner, size, on = run[0], run[1], len(run[0]), True
                opens = 0
        if b - a < MIN_GAP_BP and not (best and partner and most >= 0.8 * (b - a)):
            continue
        unit = repeat_unit((seq + seq)[a:b])
        if unit:
            size, protein, partner, on, rival, opens = 0, "", "", False, 0, 0
        here = None if best is None or on or not size else best
        held = sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in (here.segments or [(here.start, here.end)]) for d in (0, n)) if here else 0
        orf = [here.start % n + 1, (here.end - 1) % n + 1][::here.strand] if here else None
        said, told = [], 0          # what the visitor's file calls it, if anything, and how much of it that is
        for f in sorted(own, key=_size, reverse=True):
            inside = sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in spans(f) for d in (0, n))
            name = own_label(f)
            if f.type not in _SKIP_OWN - {"gene"} and _size(f) >= 60 and inside >= 0.5 * _size(f) \
                    and name != f.type and name not in said:
                said.append(name)
                told = max(told, inside if _size(f) <= 1.3 * (b - a) else 0)
        out.append({"start": a % n + 1, "end": b if b <= n else b - n, "length": b - a, "yours": said[:4], "all_yours": len(said) == 1 and told >= 0.95 * (b - a),
                    "seq": (seq + seq)[a:b], "into": partner, "runs_on": on, "opens": opens, "beyond": bool(here) and held < here.length_bp - 3, "whole": held >= b - a, "orf": orf, "split": getattr(here, "split", ""), "marker": opens and any(_names(c, k) == partner and c.get("marker") and "bacteria" in _cells(c) for k, c in (cards or {}).items()),
                    "orf_aa": size, "protein": protein, "rival_aa": 0 if on else rival,
                    **({"repeat": unit[0], "times": unit[1]} if unit else {})})
    for g in out:
        g["frame"] = frame_text(g)
    return sorted(out, key=lambda g: (-g["orf_aa"], -g["length"]))


def _at_2a(rec, o) -> list:
    """A frame with 2A peptides makes several proteins: each is a frame of its own."""
    from types import SimpleNamespace
    if len(o.segments or []) > 1:
        return [o]
    lo, hi = (o.segments or [(o.start, o.end)])[0]
    ends = sorted(bounds(f, len(rec.seq))[1 if o.strand == 1 else 0] - (0 if o.strand == 1 else 1) for f in top_parts(rec)
                  if re.match(r"[PTEF]2A", slug_of(f)) and f.location.strand == o.strand and _in_orf(f, [(lo, hi)])
                  and str(f.extract(rec.seq).translate()) in o.protein_seq)
    if not ends:
        return [o]
    out = []
    edges = [lo, *ends, hi]
    for k, (s, e) in enumerate(zip(edges, edges[1:])):
        first, last = (k == 0, k == len(edges) - 2)[::o.strand]
        at = (s - lo if o.strand == 1 else hi - e) // 3
        prot = o.protein_seq[at:at + (e - s) // 3].rstrip("*")
        if len(prot) >= 30:
            out.append(SimpleNamespace(start=s, end=e, segments=[(s, e)], strand=o.strand, length_bp=e - s, length_aa=len(prot), protein_seq=prot,
                                       split="up to" if first else "behind" if last else "between"))
    return out


def short_gaps(rec, own=(), known=()) -> list[dict]:
    """The stretches too short for a line of their own, longest first: a page that shows
    none would read as if everything had been explained."""
    n = len(rec.seq)
    found = sorted(((b - a, a, b) for a, b in gaps(rec, known, least=60) if b - a < MIN_GAP_BP), reverse=True)[:6]
    return [{"start": a % n + 1, "end": b if b <= n else b - n, "length": size} for size, a, b in sorted(found, key=lambda x: x[1])]


def _expressed(rec, strand, segs, cards: dict) -> bool:
    """A promoter part reads into this frame, or a terminator lies right behind it."""
    n = len(rec.seq)
    lo, hi = segs[0][0] + 1, segs[-1][1]
    for f in top_parts(rec):
        if f.location.strand != strand or is_piece_of_part(f, cards):
            continue
        kind = cards.get(slug_of(f), {}).get("feature_type")
        s, e = bounds(f, n)
        if kind == "promoter" and ((lo - e if strand == 1 else s - hi) % n) <= 400:
            return True
        if (kind == "terminator" or "polyA" in slug_of(f)) and ((s - hi if strand == 1 else lo - e) % n) <= 200:
            return True
    return False


def frame_text(g: dict) -> str:
    """What is said of the reading frame of a stretch: where it starts and stops and what is
    read with it, nothing on what it may be for. ``g`` is a row of ``unexplained``."""
    n, into, at = g["orf_aa"], g["into"], g.get("orf")
    where = f", from {at[0]:,} to {at[1]:,}," if at else ""
    # a 2A peptide ends one protein and starts the next: each is a piece of the frame
    one = f"An open reading frame of {n:,} codons{where}" if not g.get("split") else \
        f"A piece of an open reading frame, {n:,} codons{where.rstrip(',')} ({'between two 2A peptides' if g['split'] == 'between' else g['split'] + ' a 2A peptide'}),"
    if g.get("repeat"):
        flip = g["repeat"][::-1].translate(str.maketrans("ACGT", "TGCA"))
        return f"The {len(g['repeat'])} bases {g['repeat']} ({flip} on the other strand), repeated {g['times']} times."
    if not n:
        return "No open reading frame of 100 codons or more lies wholly inside it."
    two_a = re.search(r"\b[PTEF]2A\b", into or "")
    if g["runs_on"]:
        return (f"The reading frame goes on behind the {into}, for {n:,} codons: a protein of its own, which the 2A peptide separates from the one before." if two_a
                else f"The reading frame of {into} goes on into this stretch, for {n:,} codons: they are read as one protein.")
    if into:
        if two_a:
            return f"{one} holds {'' if g['whole'] else 'part of '}this stretch and the {into}, which separates the proteins on either side of it."
        if g["opens"]:
            return f"{one} leads from this stretch into {into}, which has a start codon of its own."
        return f"{one} holds {'' if g['whole'] else 'part of '}this stretch and {into}: they are read as one protein."
    if g["rival_aa"]:
        return f"Two long open reading frames lie in it, wholly or in part, one on each strand, of {n:,} and {g['rival_aa']:,} codons."
    return (f"{one} lies partly in it." if g["beyond"]
            else f"{one} lies in it." if g.get("split") else f"An open reading frame in it{where} would encode {n:,} amino acids.")


def _runs_on(rec, a: int, b: int, cards: dict) -> tuple[str, str] | None:
    """The reading frame of a coding part that ends at the edge of the stretch, read on to its
    stop codon: (protein, name of the part). The part must be read itself, from a start codon:
    the nuclear signal in the tail of SV40 large T antigen, left behind many inserts, is not."""
    read_here = detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs
    n = len(rec.seq)
    ring = rec.seq + rec.seq if rec.annotations.get("topology") == "circular" else rec.seq
    best, closest = None, 0
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if not c.get("coding") or _size(f) % 3 or str(f.extract(rec.seq)[-3:]).upper() in ("TAA", "TAG", "TGA"):
            continue
        if not any(o.strand == f.location.strand and _in_orf(f, o.segments or [(o.start, o.end)]) and str(f.extract(rec.seq).translate()) in o.protein_seq for o in read_here):
            continue
        s, e = bounds(f, n)
        if f.location.strand == 1:
            at = next((x for x in (e, e + n) if -3 <= a - x <= 60), None)
            dna = str(ring[at:at + 6000]) if at is not None else ""
        else:
            at = next((x for x in (s - 1, s - 1 + n) if -3 <= x - b <= 60), None)
            dna = str(ring[max(0, at - 6000):at].reverse_complement()) if at is not None else ""
        read = _translate(rec, dna).partition("*")[0]
        # behind this signal: the tail of large T antigen itself, which vectors keep between the small t intron and the poly(A) signal
        if at is None or slug_of(f) == "SV40_NLS" and read.startswith("EDPKDFP"):
            continue
        # of several parts in one frame, the one next to the stretch: behind a 2A peptide it is another protein
        far = abs(a - at) if f.location.strand == 1 else abs(at - b)
        if len(read) >= MIN_ORF_AA and 3 * len(read) <= (b - a) + 600 and (best is None or far < closest):
            best, closest = (read, _names(c, slug_of(f))), far
    return best


def _in_orf(f, segs) -> bool:
    return any(sum(max(0, min(e, y) - max(s, x)) for s, e in segs) >= 0.9 * _size(f) for x, y in spans(f))


def hairpin(rec, cards: dict) -> list[dict]:
    """The same 100 bases or more on both sides of an intron, in opposite directions: the
    insert of a hairpin RNA vector."""
    n = len(rec.seq)
    ring = str(rec.seq).upper() * 2
    out = []
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") != "intron" or is_piece_of_part(f, cards):
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        left, right = ring[max(0, s - 1 + n - 1500):s - 1 + n], (ring + ring)[e:e + 1500]
        back = right[::-1].translate(str.maketrans("ACGT", "TGCA"))
        words = {left[i:i + 40]: i for i in range(len(left) - 39)}
        best = (0, 0, 0)
        for j in range(len(back) - 39):
            i = words.get(back[j:j + 40])
            if i is None or j and i and back[j - 1] == left[i - 1]:
                continue
            k = 40
            while i + k < len(left) and j + k < len(back) and left[i + k] == back[j + k]:
                k += 1
            best = max(best, (k, i, j))
        size, i, j = best
        if size < 100 or len(left) + len(right) > n:
            continue
        a = (s - 1 - len(left) + i) % n
        b = (e + len(right) - j - size) % n
        name = _names(cards.get(slug_of(f), {}), slug_of(f))
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": slug_of(f), "start": a + 1, "end": (b + size - 1) % n + 1, "score": 75,
                    "title": f"The two arms of a hairpin around the {name}",
                    "text": f"The same {size:,} bp start at {a + 1:,} and at {b + 1:,}, in opposite directions, with the intron between them. "
                            "RNA read through both folds back on itself, the layout used to silence a gene by RNA interference."})
    return out[:1]


def repeats(rec, cards: dict) -> list[dict]:
    """Two exact copies of a long stretch. Terminal repeats (LTR, ITR) come in
    pairs by design and are left out."""
    n = len(rec.seq)
    seq = str(rec.seq).upper()
    circ = rec.annotations.get("topology") == "circular"
    text = seq + (seq[:K - 1] if circ else "")
    comp = str(rec.seq.reverse_complement()).upper()
    ctext = comp + (comp[:K - 1] if circ else "")
    by_design = coverage_mask([f for f in top_parts(rec)
                               if re.search(r"LTR|ITR|R-U5|repeat|end\b", str(f.qualifiers["label"][0]))], n)
    index: dict[str, int] = {}
    more: dict[str, list[int]] = {}         # further places of a word that is already repeated (a promoter with its enhancer twice)
    direct: dict[int, list[int]] = {}       # distance between the copies -> where the first one matches
    for i in range(len(text) - K + 1):
        k = text[i:i + K]
        if k in index:
            j, d = index[k], i - index[k]
            if circ and d > n - d:          # shorter the other way round
                j, d = i, n - d
            direct.setdefault(d, []).append(j)
            for h in more.get(k, ()):
                j, d = h, i - h
                if circ and d > n - d:
                    j, d = i, n - d
                direct.setdefault(d, []).append(j)
            if len(more.setdefault(k, [])) < 4:
                more[k].append(i)
        else:
            index[k] = i
    inverted: dict[int, list[int]] = {}
    for i in range(len(ctext) - K + 1):
        j = index.get(ctext[i:i + K])
        if j is not None:
            inverted.setdefault((i - j) % n if circ else i - j, []).append(i)
    found = []
    for kind, diag in (("direct", direct), ("inverted", inverted)):
        for off, pos in diag.items():
            pos = sorted(set(pos))
            if circ and pos[0] == 0 and pos[-1] == n - 1 and len(pos) < n:      # a run over the origin is one run
                k = next(k for k in range(1, len(pos)) if pos[k] > pos[k - 1] + 1)
                pos = pos[k:] + [p + n for p in pos[:k]]
            start = prev = pos[0]
            for p in [*pos[1:], None]:
                if p is not None and p == prev + 1:
                    prev = p
                    continue
                length = prev - start + K
                if length >= MIN_REPEAT_BP:
                    if kind == "direct":
                        a, b = sorted((start % n, (start + off) % n))
                        length = min(length, off, n - off if circ else n)       # copies never overlap
                    else:
                        a, b = (start - off) % n, (n - start - length) % n
                    if length >= MIN_REPEAT_BP:
                        found.append((min(length, n), kind, a, b))
                if p is not None:
                    start = prev = p
    out, used = [], set()
    for length, kind, a, b in sorted(found, reverse=True):
        key = frozenset((a // 50, b // 50))
        if a == b or key in used or sum((by_design + by_design)[a:a + length]) > 0.3 * length:
            continue
        used.add(key)
        names = []
        for f in top_parts(rec):
            s = (bounds(f, n)[0] - 1 - a + 5) % n if circ else bounds(f, n)[0] - 1 - a + 5
            if s >= 0 and s + _size(f) <= length + 10 and _size(f) >= 0.3 * length:
                nm = _names(cards.get(slug_of(f), {}), slug_of(f))
                if nm not in names:
                    names.append(nm)
        around = [_names(cards.get(slug_of(f), {}), slug_of(f)) for f in top_parts(rec)
                  if _size(f) > 1.2 * length and (a - bounds(f, n)[0] + 1) % n + length <= _size(f)]
        what = f" It is a part of {around[0]}." if around else f" It includes {_join(names[:3])}." if names else ""
        if not around and any(_overlap_span(f, a, a + length, n) < 0.9 * _size(f) for f in top_parts(rec) if _names(cards.get(slug_of(f), {}), slug_of(f)) in names[:3]):
            what = ""
        how = "in the same direction" if kind == "direct" else "in opposite directions"
        ring = seq + (seq[:length - 1] if circ else "")
        one = (seq + seq)[a:a + length]
        other = one[::-1].translate(str.maketrans("ACGT", "TGCA"))
        places = sorted({m.start() for x in (one, other) for m in re.finditer(f"(?={x})", ring)})
        if len(places) > 2:
            text = f"Positions {_join([f'{x + 1:,}' for x in places[:6]])} start identical stretches{', some of them in the other direction' if len({one, other}) == 2 and one in ring and other in ring else ''}.{what}"
        else:
            text = f"Positions {a + 1:,} and {b + 1:,} start identical stretches, {how}.{what}"
        times = "twice" if len(places) <= 2 else f"{len(places)} times"
        # copies that overlap are one short unit, repeated
        unit = min((y - x for x, y in zip(places, places[1:])), default=length)
        if len(places) > 2 and unit < length and all((y - x) % unit == 0 for x, y in zip(places, places[1:]) if y - x < length):
            lo, hi = places[0], places[0] + length
            while lo > 0 and seq[lo - 1] == seq[lo - 1 + unit]:
                lo -= 1
            while hi < n and seq[hi] == seq[hi - unit]:
                hi += 1
            out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": lo + 1, "end": hi, "score": 60 + min(20, length / 100),
                        "title": f"A unit of {unit:,} bp repeats {(hi - lo) // unit} times in a row",
                        "text": f"From {lo + 1:,} to {hi:,} the sequence repeats itself every {unit:,} bp."})
            continue
        out.append({"kind": "repeat", "tone": "found", "minor": False, "slug": "", "start": a + 1,
                    "end": (a + length - 1) % n + 1, "score": 60 + min(20, length / 100),
                    "title": f"The same {length:,} bp appear {times}",
                    "text": text})
    return out[:1]


# ------------------------------------------------------------------ profile

_HOST = {"e_coli": "E. coli", "bacteria": "other bacteria", "s_cerevisiae": "S. cerevisiae",
         "yeast": "yeast", "mammalian": "mammalian cells", "plants": "plants", "insect": "insect cells"}


def _cells(c: dict) -> list[str]:
    """The kinds of cell a part works in, in a reader's words."""
    return [x for x, hs in (("bacteria", {"e_coli", "bacteria"}), ("yeast", {"yeast", "s_cerevisiae"}),
                            ("mammalian cells", {"mammalian"}), ("plants", {"plants"}),
                            ("insect cells", {"insect"})) if hs & set(c.get("hosts", []))]


def _leads_to(promoter, gene, n: int, most: int = 1000) -> bool:
    """The promoter reads towards the gene and ends at most ``most`` bp before it."""
    if promoter.location.strand != gene.location.strand:
        return False
    (a, b), (c, d) = bounds(promoter, n), bounds(gene, n)
    return ((c - b if gene.location.strand == 1 else a - d) % n) <= most


# origins that work only with their own replication protein
_HELPED = {"RK2_oriV": "trfA", "pWV01_ori": "repA_pWV01|repA_pSH71", "pBBR1_oriV": "pBBR1_Rep", "pVS1_oriV": "pVS1_RepA", "pJV1_ori": "pJV1_Rep", "RSF1010_oriV": "RSF1010_RepA"}


def _selected(rec, f, c: dict, cards: dict) -> list[str] | None:
    """The kinds of cell in which this copy of a resistance gene selects; empty when that is
    not known, None when it is no marker here (cat as a reporter)."""
    n, own = len(rec.seq), _cells(c)
    promoters = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") == "promoter" and not is_piece_of_part(g, cards)]
    near = [g for g in promoters if _leads_to(g, f, n, 300)]
    if own == ["bacteria"] and re.match("cat|CmR", slug_of(f)) and "bacteria" not in {x for g in near for x in _cells(cards[slug_of(g)])} \
            and any(re.search("poly_?A|SV40_PA", slug_of(g)) and _leads_to(f, g, n, 1200) for g in top_parts(rec)):
        return None
    if any(slug_of(g) == "PpHIS4" for g in top_parts(rec)) and slug_of(f).startswith("kanR_Tn903"):
        return []                       # it also selects Pichia with many copies
    if own == ["mammalian cells"] and any(_cells(cards[slug_of(g)]) == ["insect cells"] for g in promoters):
        return []                       # vectors of fly cells use the same genes
    if own == ["mammalian cells"] and not any("mammalian cells" in _cells(cards[slug_of(g)]) for g in promoters):
        return []                       # trypanosomes, algae and others are selected with the same genes
    here = {x for g in promoters if _leads_to(g, f, n) for x in _cells(cards[slug_of(g)])}
    if near and "bacteria" not in own and not here & set(own):
        # behind a promoter of other cells the gene selects those; behind one whose cells are not known, nothing is said
        return sorted(here) if here and "bacteria" not in here else []
    if near and "plants" not in own and all(_cells(cards[slug_of(g)]) == ["plants"] for g in near):
        return ["plants"]
    told = [x for x in own if x in here] or own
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
                # a value measured with rop is not one for a plasmid that lost it
                fits = [m for m in c.get("copies") or [] if not related and present.issuperset(m["with"]) and present.isdisjoint(m["without"])]
                copies += [{**m, "origin": name} for m in fits[:1]]
                # a replication protein with a changed residue may set another copy number
                if not re.match("pUC|ColE1|p15A|CloDF|RSF_ori|ColA", slug) and any(
                        re.match("rep|Rep|trfA|RSF1010_Rep|pir", slug_of(g)) and "[" in _label(g) for g in top_parts(rec)):
                    copies = [m for m in copies if m["origin"] != name]
            for h in c.get("hosts", []):
                where = c.get("host_name") if h == "bacteria" and c.get("host_name") else _HOST.get(h)
                if where and where not in hosts:
                    hosts.append(where)
        if c.get("marker") and (told := _selected(rec, f, c, cards)) is not None:
            if c["marker"] not in markers:
                markers.append(c["marker"])
                selects[c["marker"]] = told
            else:                       # a second copy, behind another promoter
                was = selects[c["marker"]]
                selects[c["marker"]] = [*was, *(x for x in told if x not in was)] if was and told else []
        if c.get("lacks") and name not in markers:
            markers.append(name)
            selects[name] = [f"yeast, without {c['lacks']}"]
    # a plasmid of E. coli is selected there by one of its genes: when none is known to do it, say nothing of cells
    if "E. coli" in hosts and markers and not any("bacteria" in x for x in selects.values()):
        selects = {k: (v if v and v[0].startswith("yeast, without") else []) for k, v in selects.items()}
    return {"replicates_in": hosts, "origins": origins, "copies": copies, "markers": markers, "selects": selects,
            "shuttle": "E. coli" in hosts and any(h not in ("E. coli", "other bacteria") for h in hosts)}


# ------------------------------------------------------------------ the file's own map

_SKIP_OWN = {"source", "primer_bind", "primer", "gene", "misc_difference", "variation", "conflict",
             "old_sequence", "exon"}


def _overlap(a, b) -> int:
    return sum(max(0, min(e, y) - max(s, x)) for s, e in spans(a) for x, y in spans(b))


def own_label(f) -> str:
    keys = ("label", "gene", "product", "standard_name", "note")
    # the gene of these is the one they serve or lie in, not their own name
    if f.type in ("regulatory", "promoter", "terminator", "polyA_signal", "RBS", "enhancer", "misc_feature", "misc_binding", "protein_bind", "sig_peptide", "mat_peptide", "misc_recomb") and 0 < len(str((f.qualifiers.get("note") or [""])[0])) <= 40:
        keys = ("label", "standard_name", "note", "gene", "product")
    for k in keys:
        if f.qualifiers.get(k):
            return " ".join(str(f.qualifiers[k][0]).split())[:80]
    if f.type == "regulatory" and (kind := str((f.qualifiers.get("regulatory_class") or ["other"])[0])) != "other":
        return kind.replace("_", " ")
    return f.type


def _key(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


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
    everything = own
    own = [f for f in own if f.type not in _SKIP_OWN and f.location is not None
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
            if f.type == "CDS" and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and f.location.strand != g.location.strand:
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
    new = []
    for g in top_parts(rec):
        if id(g) in ours_hit or is_minor(g) or _covered(g, own_mask) > 0.5 or any(
                f.type in ("gene", "exon") and f.location is not None and _overlap(f, g) > 0.5 * max(_size(f), _size(g)) for f in everything):
            continue
        s, e = bounds(g, n)
        new.append({"label": _label(g), "slug": slug_of(g), "start": s, "end": e,
                    "common": _names(cards.get(slug_of(g), {}), slug_of(g))})
    return {"n_own": len(own), "matched": matched, "only_yours": only_yours, "new": new}, keep


# ------------------------------------------------------------------ all of it

def stories_for(rec, stories: dict, cards: dict) -> list[dict]:
    """The sourced stories of the whole parts on this plasmid, once each: what sets it apart
    first (its genes), then the markers and origins that many plasmids share, then promoters
    and the rest, small sites last."""
    def rank(f):
        c = cards.get(slug_of(f), {})
        kind = c.get("category", "")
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
        # one end of Tn5 stands in every vector with its kanamycin gene: only a pair is a transposon
        if slug == "Tn5_inside_end" and sum(slug_of(g).startswith("Tn5") for g in top_parts(rec)) < 2:
            continue
        seen.add(st["key"])
        # the story of a family is headed by its common name only over a part that goes by it: the CMV enhancer is no CMV promoter
        head = st["common_name"] if slug in st.get("names", [slug]) else cards.get(slug, {}).get("name") or st["common_name"]
        out.append({**st, "slug": slug, "common_name": head})
    return out


def _covered_by(prot: str, read: str, k: int = 7) -> dict[int, int]:
    """Residues of ``prot`` (from 0) found in ``read`` in runs of ``k`` or more, each with its place in ``read``."""
    at: dict[str, int] = {}
    for i in range(len(read) - k + 1):
        at.setdefault(read[i:i + k], i)
    out: dict[int, int] = {}
    for i in range(len(prot) - k + 1):
        j = at.get(prot[i:i + k])
        if j is not None:
            for d in range(k):
                out.setdefault(i + d, j + d)
    return out


def whole_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene the engine drew as a piece although all of it is here: another form of the
    protein, or a frame broken by one base more or less. The feature is stretched to the
    whole gene and the finding says what it is."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    out, done = [], []
    for f in top_parts(rec):
        slug = slug_of(f)
        prot = seqs.get(slug, ("", ""))[1]
        c = cards.get(slug, {})
        related = False
        if len(prot) < 60 or not is_piece_of_part(f, cards) or _size(f) < 0.15 * 3 * len(prot):
            continue
        a, b = piece_range(str(f.qualifiers["label"][0]))
        minus = f.location.strand == -1
        lo, hi = bounds(f, n)
        lo -= 1
        hi += n if hi <= lo else 0
        slack = min(300, max(90, (n - 3 * len(prot)) // 2 - 1))
        before, after = a - 1 + slack, max(0, 3 * len(prot) - b) + slack
        w0, w1 = (lo - after, hi + before) if minus else (lo - before, hi + after)
        if not circular:
            w0, w1 = max(0, w0), min(n, w1)
        if w1 - w0 > n:
            continue
        window = rec.seq[:0] + "".join(str(rec.seq[i % n]) for i in range(w0, w1))
        if minus:
            window = window.reverse_complement()
        reads = [_covered_by(prot, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3)]
        single = max(range(3), key=lambda i: len(reads[i]))
        # a relative that differs all along (AAV6 Rep read as AAV2's): shorter runs, in one open frame
        # (not when the protein itself is here, spread over the frames)
        if 0.3 * len(prot) <= len(reads[single]) < 0.85 * len(prot) and len(set().union(*reads)) < 0.9 * len(prot):
            read = str(window[single:len(window) - (len(window) - single) % 3].translate())
            loose = _covered_by(prot, read, 4)
            j = sorted(loose.values())
            k0, k1 = (j[len(j) // 50], j[-1 - len(j) // 50]) if j else (0, 0)
            if len(loose) >= 0.7 * len(prot) and k1 - k0 >= 0.85 * len(prot) and "*" not in read[k0:k1]:
                reads[single], related = loose, True
        union = set().union(*reads)
        name = _names(c, slug)
        read = str(window[single:len(window) - (len(window) - single) % 3].translate())
        j = sorted(reads[single].values())
        open_ = bool(j) and "*" not in read[j[0]:j[-1]]
        if len(reads[single]) >= 0.85 * len(prot) and not open_ and len(union) < 0.9 * len(prot):
            continue                    # introns or a broken gene: not one reading frame
        if (len(reads[single]) >= 0.85 * len(prot) and open_) or related:
            pairs = {single: reads[single]}
            # a base lost near the start leaves the first residues in another frame: a piece, not one frame
            edge = max(0, j[0] - min(reads[single]))
            if "*" in read[edge:j[0]]:
                continue
        elif len(union) >= 0.9 * len(prot):
            pairs = reads_of = dict(enumerate(reads))
        else:
            continue
        # a gene that lost its start or its end is a piece, however little is gone
        if min(union) > 12 or max(union) < len(prot) - 13:
            continue
        # where the first and the last recognised residue lie, stretched to the protein's ends
        spots = sorted((r, 3 * j + i) for i, m in pairs.items() for r, j in m.items())
        x = max(0, spots[0][1] - 3 * spots[0][0])
        y = min(len(window), spots[-1][1] + 3 * (len(prot) - spots[-1][0]))
        if y - x < 0.85 * 3 * len(prot):
            continue                    # the end comes before the start: circularly permuted, as in GCaMP
        if len(pairs) == 1 and y - x > 3 * len(prot) + max(60, 0.15 * 3 * len(prot)):
            continue                    # another protein is inserted in it: ``trim_pieces`` tells
        s, e = (w1 - y, w1 - x) if minus else (w0 + x, w0 + y)
        s, e = s % n, (e - 1) % n + 1
        if any(slug == d and abs(s - q) < 30 for d, q in done):      # its other piece, already joined
            f.qualifiers["tier"] = ["minor"]
            continue
        # a gene without a start codon, in no larger reading frame, is the rest of one
        if min(union) > 3 and str(window[x:x + 3]).upper() not in ("ATG", "GTG", "TTG"):
            continue
        if min(union) > 1 and str(window[x:x + 3]).upper() not in ("GTG", "TTG") and "M" not in _translate(rec, str(window)[x % 3:x + 45]).rpartition("*")[2]:
            continue
        done.append((slug, s))
        strand = f.location.strand
        f.location = SimpleLocation(s, e, strand) if s < e else CompoundLocation(
            [SimpleLocation(s, n, strand), SimpleLocation(0, e, strand)][::-1 if minus else 1])
        raw = str(f.qualifiers["label"][0])
        f.type = "CDS"
        for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
            f.qualifiers.pop(k, None)
        row = {"slug": slug, "start": s + 1, "end": e}
        if len(pairs) == 1:
            # read whole, it may be the catalog's own protein: one that starts without Met
            got = str(rec.seq[:0] + f.extract(rec.seq).translate()).rstrip("*")
            diff = [f"{p}{i}{q}" for i, (p, q) in enumerate(zip(prot, got), 1) if p != q and i > 1] if len(got) == len(prot) else None
            label = f"{c.get('name', slug)} [another form]"
            if diff is not None and len(diff) <= 5:
                label = c.get("name", slug) + (f" [{', '.join(diff)}]" if diff else "")
            same = len(reads[single])
            # which of its two active sites a modified Cas9 has kept
            dead = [t for t, rx in (("D10A", "YSIGLAIG"), ("H840A", "DV?[VI]?DAIVPQ")) if re.search(rx, got)] if slug == "cas9" else []
            to = {("D10A",): "nCas9_D10A", ("H840A",): "nCas9_H840A", ("D10A", "H840A"): "dCas9"}.get(tuple(dead))
            if to in cards and label.endswith("form]"):
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + to if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                slug, c = to, cards[to]
                name, label, row = _names(c, slug), f"{c.get('name', slug)} [another form]", {**row, "slug": slug}
            m = reads[single]
            keys = sorted(m)
            lost = max(((q - p - 1 - (m[q] - m[p] - 1), p + 2, q) for p, q in zip(keys, keys[1:]) if q - p > 8), default=(0, 0, 0))
            if label.endswith("form]") and lost[0] >= 8 and not related and len(m) >= 0.97 * (len(prot) - (lost[2] - lost[1] + 1)):
                label = f"{c.get('name', slug)} [without {lost[1]}-{lost[2]}]"
                put = lost[2] - lost[1] + 1 - lost[0]
                out.append({**row, "kind": "broken", "tone": "check", "minor": False, "score": 88,
                            "title": f"{name} without residues {lost[1]}–{lost[2]}",
                            "text": f"The reading frame is open, but residues {lost[1]}–{lost[2]} of the catalog's part are not here"
                                    + (f"; {put} other{' stands' if put == 1 else 's stand'} in their place" if put > 0 else "") + ". The rest is the same or nearly so."})
            elif not label.endswith("form]"):
                pass                    # ``differences`` tells of its changes
            else:
                like = same / max(len(prot), len(got)) < 0.9 and not related
                if like:                # another gene of the family (IgG3 beside IgG1): not that part
                    f.qualifiers["like"] = ["yes"]
                out.append({**row, "kind": "difference", "tone": "found", "minor": True, "score": 40,
                            "title": f"{'A relative' if like else 'Another form'} of {name}",
                            "text": f"It is one open reading frame, about as long as the catalog's. " if abs(len(got) - len(prot)) <= 0.03 * len(prot) else
                                    f"It is one open reading frame of {len(got):,} residues, against {len(prot):,} in the catalog's part. "
                                    + ("The protein is a relative of the catalog's, not the same." if related else
                                       "All but a few of its residues are those of the catalog's." if same / len(prot) > 0.985 else
                                       f"About {_pct(same / max(len(prot), len(got)))} of the protein is the same as the catalog's."
                                       + (" It may be another gene of the same family." if like else ""))})
        elif y - x >= 3 * len(prot) + 40:
            broken = c.get("marker") and "bacteria" in _cells(c) and not any(cards.get(slug_of(g), {}).get("feature_type") == "intron" for g in top_parts(rec))
            if broken:
                f.qualifiers["unread"] = ["yes"]
            # a protein of a phage or a bacterium has no introns: something was put into its gene
            plain = _cells(c) and set(_cells(c)) <= {"bacteria", "E. coli"} or re.match(_PHAGE_GENE, slug)
            label = f"{c.get('name', slug)} [{'interrupted' if broken or plain else 'with introns'}]".replace("[with introns]", "(with introns)")
            out.append({**row, "kind": "broken" if broken else "spliced", "tone": "check" if broken else "found", "minor": not broken, "score": 92 if broken else 50,
                        "title": f"{name}, interrupted",
                        "text": "The parts that encode the protein are all here, in order, with extra bases between them"
                                + (". Read as it is, it gives no resistance in bacteria: worth checking." if broken else "." if plain else ", as in a gene with introns.")})
        elif len(set().union(*(m for i, m in reads_of.items() if i != single)) - set(reads[single])) < 10:
            label = f"{c.get('name', slug)} [stop codon]"
            out.append({**row, "kind": "broken", "tone": "check" if c.get("marker") else "found", "minor": not c.get("marker"), "score": 96 if c.get("marker") else 45,
                        "title": f"The reading frame of {name} is interrupted",
                        "text": "All of the gene is here, but a stop codon inside it would cut the protein short."})
        else:
            # the relative that all frames together fit best gives the name (superfolder or its monomeric form)
            def fit(o):
                q = seqs[o][1]
                return len(set().union(*(_covered_by(q, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3))))
            kin = [o for o, (_, q) in seqs.items() if o != slug and len(q.rstrip("*")) == len(prot.rstrip("*")) and cards.get(o, {}).get("coding")
                   and sum(p != r for p, r in zip(q, prot)) <= 12]
            if kin and fit(new := max(kin, key=fit)) > len(union):
                f.qualifiers["db_xref"] = [str(r).rpartition("/")[0] + "/" + new if str(r).endswith("/" + slug) else r for r in f.qualifiers.get("db_xref", [])]
                slug, c, prot = new, cards[new], seqs[new][1]
                name, row = _names(c, slug), {**row, "slug": new}
                if (new, s) in done:        # its other piece, already joined
                    rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]
                    continue
                done.append((new, s))
                reads_of = {i: _covered_by(prot, str(window[i:len(window) - (len(window) - i) % 3].translate())) for i in range(3)}
                union = set().union(*reads_of.values())
            label = f"{c.get('name', slug)} [frame broken]"
            # a stretch of residues that no frame has: they are gone, not shifted
            here = sorted(union)
            lost = max(((q - p - 1, p + 1, q - 1) for p, q in zip(here, here[1:])), default=(0, 0, 0))
            if lost[0] >= 10:
                left = max(3 * j + i for i, m in reads_of.items() for r, j in m.items() if r == lost[1] - 1) + 3
                right = min(3 * j + i for i, m in reads_of.items() for r, j in m.items() if r == lost[2] + 1)
                stuff = str(window[left - 6:right + 6]).upper()
                from design import _TYPE_IIS, _rc
                opens = [z for z, site in _TYPE_IIS.items() if site in stuff and _rc(site) in stuff]
                label = f"{c.get('name', slug)} [without {lost[1] + 1}-{lost[2] + 1}]"
                out.append({**row, "kind": "broken", "tone": "found" if opens else "check", "minor": False, "score": 90,
                            "title": f"{name} without residues {lost[1] + 1}–{lost[2] + 1}",
                            "text": f"The gene stands here in two parts, with {right - left} other bases in the place of residues {lost[1] + 1}–{lost[2] + 1}. "
                                    + (f"These hold {opens[0]} sites in both directions: a cloning site inside the gene." if opens else "Read as it is, the frame does not go on behind them.")})
                f.qualifiers["label"] = [label]
                continue
            known = (c.get("forms") or {}).get("frame")
            out.append({**row, "kind": "broken", "tone": "found" if known else "check", "minor": bool(known), "score": 96,
                        "title": f"The reading frame of {name} is interrupted",
                        **({"source": known["source"], "url": known["url"]} if known else {}),
                        "text": "All of the gene is here, but bases added or lost inside it split it over two reading frames. "
                                + (known["text"] if known else "It was knocked out on purpose, or it carries a mutation or an error in the sequence: worth checking.")})
        f.qualifiers["label"] = [label]
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [label]
    return out


def _stops_after(f, rec) -> bool:
    """A stop codon within three codons behind a piece, in its frame."""
    n, minus = len(rec.seq), f.location.strand == -1
    s, e = bounds(f, n)
    size = _size(f) - _size(f) % 3
    ring = rec.seq + rec.seq
    a = s - 1
    dna = (ring[a:a + _size(f) + 12] if not minus else ring[(s - 13) % n:(s - 13) % n + _size(f) + 12].reverse_complement())
    return "*" in str(dna[size:size + 12].translate())


def _frame_before(f, rec) -> int:
    """Codons from the first ATG of the frame that runs into this piece to the piece."""
    n = len(rec.seq)
    s, e = bounds(f, n)
    text = str(rec.seq if f.location.strand != -1 else rec.seq.reverse_complement()).upper() * 2
    at = n + (s - 1 if f.location.strand != -1 else n - e)
    at -= n if at + 3 > len(text) else 0
    first, i = 0, 1
    while at - 3 * i >= max(0, at - n) and text[at - 3 * i:at - 3 * i + 3] not in ("TAA", "TAG", "TGA"):
        first = i if text[at - 3 * i:at - 3 * i + 3] == "ATG" else first
        i += 1
    return first


def _runs_in(f, rec) -> bool:
    """The frame of a piece is open for 60 bases before it: a gene fused behind another one."""
    n = len(rec.seq)
    s, e = bounds(f, n)
    ring = rec.seq + rec.seq
    dna = ring[(s - 61) % n:(s - 61) % n + 60] if f.location.strand != -1 else ring[e:e + 60].reverse_complement()
    return "*" not in str(dna.translate())


_PHAGE_GENE = r"f1_p|M13_|T7_lys|phiX"      # genes that no splicing reads


def split_gene(f, prot: str, rec) -> tuple[int, int] | None:
    """The second exon of a gene whose first exon is ``f``: the rest of the protein, coded
    downstream on the same strand behind an intron that runs GT...AG. (start, end), 1-based."""
    span = piece_range(str(f.qualifiers["label"][0]))
    if not prot or not span or span[0] > 3:
        return None
    n, minus = len(rec.seq), f.location.strand == -1
    lo, hi = bounds(f, n)
    down = "".join(str(rec.seq[i % n]) for i in (range(hi, hi + MAX_INTRON_BP) if not minus else range(lo - 1 - MAX_INTRON_BP, lo - 1)))
    if rec.annotations.get("topology") != "circular":
        down = str(rec.seq[hi:hi + MAX_INTRON_BP]) if not minus else str(rec.seq[max(0, lo - 1 - MAX_INTRON_BP):lo - 1])
    down = (str(rec.seq[:0] + down) if not minus else str((rec.seq[:0] + down).reverse_complement())).upper()
    rest = prot[span[1] // 3 + 1:]      # past the residue the intron may split
    if len(rest) < 10 or "GT" not in down[:12]:
        return None
    for k in range(3):
        read = _translate(rec, down[k:])
        for j in range(len(read) - len(rest) + 1):
            at = k + 3 * j
            if at > 60 and "AG" in down[at - 6:at] \
                    and sum(x != y for x, y in zip(rest, read[j:])) <= len(rest) // 8:
                size = 3 * len(rest)
                a = (hi + at) % n + 1 if not minus else (lo - 1 - at - size) % n + 1
                return a, (a + size - 2) % n + 1
    return None


def _translate(rec, dna: str) -> str:
    return str((rec.seq[:0] + dna[:len(dna) - len(dna) % 3]).translate())


def drop_outmatched(rec, cards: dict) -> None:
    """Related elements (the LTRs of mouse retroviruses) match each other poorly. A
    non-coding part that differs at more than 5% of its bases goes when a longer part, with
    fewer changes, covers the same bases."""
    def rate(f):
        raw = str(f.qualifiers["label"][0])
        m = re.search(r"[(\[](\d+) changes[)\]]", raw)
        return (int(m[1]) if m else len(change_tokens(re.sub(r"_\d+$", "", raw))[1])) / max(1, _size(f))
    parts = top_parts(rec)
    gone = [f for f in parts if not cards.get(slug_of(f), {}).get("coding") and rate(f) > 0.05
            and any(g is not f and _size(g) > _size(f) and rate(g) < rate(f)
                    and _overlap(f, g) >= 0.8 * _size(f) for g in parts)]
    # a scrap that is not even exact (the TATA box of any CMV promoter, as the end of TRE3G)
    gone += [f for f in parts if is_piece_of_part(f, cards) and not cards.get(slug_of(f), {}).get("coding")
             and _size(f) < min(100, 0.25 * cards.get(slug_of(f), {}).get("bp", 0)) and rate(f) > 0]
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone)
                    and not names & set(map(str, f.qualifiers.get("parent", [])))]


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
                                "note": ["Exact, outside any gene found here: a tag waiting for the gene it will be fused to, "
                                         "or part of a gene that is not in the catalog.",
                                         *([f"original_label: {name}"] if label != name else [])]}
                coding.append(f)
                rec.features.append(f)


def _behind_stop(x, g, text: str, n: int, st: int, circular: bool) -> bool:
    """A stop codon in the frame of gene ``g`` lies between it and the tag ``x`` behind it."""
    first = lambda f: bounds(f, n)[0] - 1 if st == 1 else n - bounds(f, n)[1]
    a, t = first(g), first(x)
    if (a - t) % n <= 150:              # in front of the gene
        return False
    t += n if t < a else 0
    ring = text + text if circular else text
    return any(ring[i:i + 3] in ("TAA", "TAG", "TGA") for i in range(a, t - 2, 3))


def unfused_tags(rec, cards: dict) -> list[dict]:
    """A short tag behind the stop codon of the gene in front of it, in no frame that starts
    in between: it is on the plasmid, but not on that protein."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    introns = [g for g in rec.features if g.location is not None and (cards.get(slug_of(g), {}).get("feature_type") == "intron" or "intron" in _label(g))]
    ring = str(rec.seq).upper()
    back = ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    stops = ("TAA", "TAG", "TGA")
    genes = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") == "CDS" and _size(f) >= 300
             and not is_piece_of_part(f, cards) and not re.match("ccdB|sacB|lacZ|cat", slug_of(f))]     # those a cloning takes out
    out = []
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if c.get("feature_type") != "protein_domain" or _size(f) > 135 or is_piece_of_part(f, cards):
            continue
        st = f.location.strand
        s, e = bounds(f, n)
        first = lambda g: bounds(g, n)[0] - 1 if st == 1 else n - bounds(g, n)[1]      # 0-based start, read along its strand
        tag, text = first(f), ring if st == 1 else back
        near = [(d, g) for g in genes if g.location.strand == st
                and 0 <= (d := (tag - first(g) - _size(g)) % n) <= 300 and (circular or tag >= first(g) + _size(g))]
        # a tag in front of an insert, with a stop codon right behind it
        ring3, at = (text * 3, tag + n) if circular else (text, tag)
        i = at
        while i >= max(0, at - 180) and ring3[i:i + 3] not in stops:
            i -= 3
        met = next((k for k in range(i, at + 1, 3) if ring3[k:k + 3] == "ATG"), None) if i >= 0 and ring3[i:i + 3] in stops else None
        shut = next((k for k in range(at + _size(f), at + _size(f) + 10, 3) if ring3[k:k + 3] in stops), None)
        if not near and met is not None and shut is not None and not introns and not re.search("2A$|linker|signal|intein|NLS|NES", slug_of(f), re.I) and not any(
                g is not f and _size(g) >= 90 and g.type not in ("misc_feature",) and (first(g) - shut % n) % n <= 300 and cards.get(slug_of(g), {}).get("feature_type") in ("terminator", "promoter", "rep_origin")
                for g in top_parts(rec)):
            f.qualifiers["unfused"] = ["yes"]
            out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 46,
                        "title": f"A stop codon stands behind the {_names(c, slug_of(f))}",
                        "text": f"The reading frame that holds it starts with an ATG and ends after {(shut - met) // 3} residues, so what follows is not fused to the tag."})
            continue
        if not near:
            # behind an insert no part explains: a frame of 100 residues or more that stops shortly before the tag, in its frame
            ring2, at = (text * 3, tag + n) if circular else (text, tag)
            i = at - 3
            while i >= max(0, at - 150) and ring2[i:i + 3] not in (*stops, "ATG", "GTG", "TTG"):
                i -= 3
            splice = [x for x in introns if (tag - first(x)) % n < 9000 and _size(x) < 9000 and not re.search(r"^CAG|^CBh|^chimeric|_5UTR", slug_of(x))]
            if splice or i < max(0, at - 150) or ring2[i:i + 3] not in stops \
                    or re.search("2A$|linker|signal|intein|NLS|NES", slug_of(f), re.I):
                continue
            k, first_met = i - 3, 0
            while k >= max(0, i - 9000) and ring2[k:k + 3] not in stops:
                first_met = k if ring2[k:k + 3] == "ATG" else first_met
                k -= 3
            if first_met and (i - first_met) // 3 >= 100:
                away = at - i - 3
                f.qualifiers["unfused"] = ["yes"]
                out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 44,
                            "title": f"A stop codon lies before the {_names(c, slug_of(f))}",
                            "text": f"The open reading frame of {(i - first_met) // 3:,} residues in front of it ends "
                                    + (f"{away:,} bases before the tag." if away else "right before the tag.")})
            continue
        d, g = min(near, key=lambda x: x[0])
        if any(slug_of(x) == slug_of(f) and bounds(x, n) != (s, e) and x.location.strand == st
               and min((first(x) - first(g)) % n, (first(g) - first(x)) % n) <= _size(g) + 150 and not _behind_stop(x, g, text, n, st, circular) for x in rec.features if x.location is not None):
            continue                    # the protein carries another copy of the same tag
        text = text + text if circular else text
        a = first(g)
        if any(0 <= (first(x) - a) % n < _size(g) + d for x in introns):
            continue                    # a splice may skip the stop codon
        end = next((i for i in range(a, a + _size(g) + d + 3, 3) if text[i:i + 3] in stops), None)
        if end is None or end < a + _size(g) - 6:       # reads through to the tag, or a broken gene
            continue
        at = a + _size(g) + d                           # the tag's first base
        if end + 3 > at:
            continue
        # from the tag back to the gene's stop: a start codon of its own makes it another protein's tag
        own = False
        for i in range(at, end, -3):
            if text[i:i + 3] in stops:
                break
            own = own or text[i:i + 3] in ("ATG", "GTG", "TTG")
        if own:
            continue
        tag_name, gene = _names(c, slug_of(f)), _names(cards.get(slug_of(g), {}), slug_of(g))
        f.qualifiers["unfused"] = ["yes"]
        out.append({"kind": "unfused", "tone": "found", "minor": True, "slug": slug_of(f), "start": s, "end": e, "score": 45,
                    "title": f"The {tag_name} is not on {gene}",
                    "text": f"{gene} ends at its stop codon, {at - end - 3:,} bases before the tag." if at - end - 3 else
                            f"{gene} ends at its stop codon, right before the tag."})
    # copies of one tag in a row (3xFLAG) are told once
    return [x for k, x in enumerate(out) if not any(y["title"] == x["title"] and y["kind"] == "unfused" and abs(y["start"] - x["start"]) < 200 for y in out[:k])]


def defined_variants(rec, cards: dict, seqs: dict) -> None:
    """A longer relative with exactly the changes that make a shorter catalog part is that
    part: lac with its two -10 changes, drawn 57 bp long with its operator, is lacUV5."""
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        at = [int(t[1:-1]) for t in dna if re.fullmatch(r"[acgt]\d+[acgt]", t)]
        if residues or not dna or len(at) != len(dna) or c.get("coding") or _size(f) != c.get("bp"):
            continue
        here = str(f.extract(rec.seq)).upper()
        fits = []
        for s, (q, _) in seqs.items():
            q = q.partition("|")[0]
            j = here.find(q) if s != slug and 25 <= len(q) < len(here) else -1
            if j >= 0 and all(j < p <= j + len(q) for p in at) and cards.get(s, {}).get("feature_type") == c.get("feature_type"):
                fits.append((len(q), s))
        if not fits:
            continue
        new = max(fits)[1]
        label = cards[new]["name"]
        kids = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
        for g in kids:
            g.qualifiers["parent"] = [label]
            g.qualifiers["label"] = [change_tokens(str(g.qualifiers["label"][0]))[0] or str(g.qualifiers["label"][0])]
        rec.features = [g for g in rec.features if not (any(g is k for k in kids) and g.type == "misc_feature"
                                                        and str(g.qualifiers["label"][0]) in dna)]
        f.qualifiers["label"] = [label]
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                   for x in f.qualifiers.get("db_xref", [])]


def known_form(f, rec, c: dict) -> dict | None:
    """The form of a protein that is known by its start (page_notes.json, "start:MGKEK...")."""
    starts = {k[6:]: v for k, v in (c.get("forms") or {}).items() if k.startswith("start:")}
    if not starts:
        return None
    lo, hi = bounds(f, len(rec.seq))
    around = "".join(str(rec.seq[i % len(rec.seq)]) for i in range(lo - 31, (hi if hi >= lo else hi + len(rec.seq)) + 30))
    read = rec.seq[:0] + around
    read = str(read.reverse_complement() if f.location.strand == -1 else read)
    return next((v for s, v in starts.items() for k in range(3) if s in _translate(rec, read[k:])), None)


def name_changes(rec, cards: dict, seqs: dict) -> None:
    """A coding part inside a fusion is drawn under its plain name even when residues of it
    are changed (the D10A of a Cas9 nickase in a base editor): read it again and say so."""
    for f in top_parts(rec):
        slug = slug_of(f)
        c, prot = cards.get(slug, {}), seqs.get(slug, ("", ""))[1]
        raw = str(f.qualifiers["label"][0])
        # "YFP (4-717)": whole but for a codon or two, which the engine draws without its changes
        span = piece_range(raw)
        nearly = bool(span) and span[0] % 3 == 1 and span[0] <= 12 and span[1] >= c.get("bp", 0) - 12 and not change_tokens(raw)[2]
        if not prot or re.sub(r"_\d+$", "", raw) != c.get("name") and not nearly:
            continue
        dna = f.extract(rec.seq)
        if len(dna) % 3:
            continue
        got = str(dna.translate()).rstrip("*")
        if nearly:
            got = prot[:span[0] // 3] + got
            got += prot[len(got):]
        if len(got) != len(prot):
            continue
        # the first codon of a fused gene is often gone or changed: that is no mutation of it
        diff = [f"{a}{i}{b}" for i, (a, b) in enumerate(zip(prot, got), 1) if a != b and i > 1 and b != "X"]
        if not diff:
            continue
        plain = c["name"] if nearly else raw
        label = f"{plain} [{', '.join(diff)}]" if len(diff) <= 5 else f"{plain} [{len(diff)} changes]"
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [label]
        f.qualifiers["label"] = [label]


def rename(rec, f, name: str) -> str:
    """Give a feature a plain name, numbered when the map has it already, and keep its children."""
    raw = str(f.qualifiers["label"][0])
    others = {str(g.qualifiers["label"][0]) for g in rec.features if g is not f and g.qualifiers.get("label")}
    new, k = name, 1
    while new in others:
        k += 1
        new = f"{name}_{k}"
    for g in rec.features:
        if raw in map(str, g.qualifiers.get("parent", [])):
            g.qualifiers["parent"] = [new]
    f.qualifiers["label"] = [new]
    if new != name:
        f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"original_label: {name}"]
    return new


def permuted(rec, cards: dict, seqs: dict) -> list[dict]:
    """A GFP whose second half is read before its first: circularly permuted, as in sensors."""
    out, n = [], len(rec.seq)
    ring = rec.seq + rec.seq + rec.seq
    for f in top_parts(rec):
        slug, span = slug_of(f), piece_range(str(f.qualifiers["label"][0]))
        q, st = (seqs.get(slug) or ("", ""))[1].rstrip("*"), f.location.strand
        if not span or not 220 <= len(q) <= 260 or not colour(q) or st not in (1, -1) or _size(f) % 3:
            continue
        p, r = span[0] // 3, span[1] // 3
        if p <= 12 and 130 <= r <= 180:
            rest, first = q[r:], False
        elif p >= 130 and r >= len(q) - 15:
            rest, first = q[:p], True
        else:
            continue
        s, e = bounds(f, n)
        e += n if e < s else 0
        far = 3 * (len(rest) + 40)
        ahead = first == (st == 1)                  # to the right on the map
        lo, hi = (s - 1, e + far) if ahead else (s - 1 - far, e)
        if hi - lo > n:
            continue
        bit = ring[n + lo:n + hi]
        read = str((bit if st == 1 else bit.reverse_complement()).translate())
        own = _size(f) // 3
        side = read[own:] if first else read[:-own]
        hits = sorted(_covered_by(rest, side, 4).values())
        if len(set(hits)) < 0.6 * len(rest) or hits[-1] - hits[0] > len(rest) + 25:
            continue
        gap = side[:hits[0]] if first else side[hits[-1] + 1:]
        if "*" in side[hits[0]:hits[-1] + 1] or "*" in gap or len(gap) > 40:
            continue
        x, y = (0, own + hits[-1] + 1) if first else (hits[0], len(read))
        a, b = (lo + 3 * x, lo + 3 * y) if st == 1 else (hi - 3 * y, hi - 3 * x)
        a, b = a % n + 1, (b - 1) % n + 1
        # both halves together say which GFP it is, not the half that was found first
        whole = read[x:y]
        fit = lambda o: len(_covered_by(seqs[o][1].rstrip("*"), whole, 5))
        slug = max((o for o, v in seqs.items() if v and 220 <= len((v[1] or "").rstrip("*")) <= 260 and colour(v[1])), key=lambda o: (fit(o), o == slug, o == "sfGFP"))
        for g in top_parts(rec):
            if g.location.strand == st and piece_range(str(g.qualifiers["label"][0])) and colour((seqs.get(slug_of(g)) or ("", ""))[1]) and (
                    g is f or a <= bounds(g, n)[0] + 6 and bounds(g, n)[1] <= b + 6):
                g.qualifiers["split"] = ["yes"]
                if slug_of(g) != slug and len(seqs[slug_of(g)][1].rstrip("*")) == len(seqs[slug][1].rstrip("*")):
                    old, (u, v) = str(g.qualifiers["label"][0]), piece_range(str(g.qualifiers["label"][0]))
                    new = f"{cards[slug].get('name', slug)} ({u}-{v})"
                    rec.features = [h for h in rec.features if old not in map(str, h.qualifiers.get("parent", []))]
                    g.qualifiers["label"], g.qualifiers["db_xref"] = [new], [PART_IRI + slug]
        out.append({"kind": "split", "tone": "found", "minor": False, "slug": slug, "start": a, "end": b, "score": 72,
                    "title": f"A circularly permuted {_names(cards[slug], slug)}",
                    "text": "The second part of the protein comes before the first, joined by a short linker. A GFP rebuilt this way can "
                            "still become fluorescent, and many sensors are made with one.",
                    "source": "PMID 10500161", "url": "https://pubmed.ncbi.nlm.nih.gov/10500161/"})
    return out


def colour(q: str) -> str:
    """The aromatic residue of the chromophore of an Aequorea GFP: with Tyr it is no CFP,
    with Trp no GFP, however few residues differ."""
    m = re.search(r"T[LF].([YWHF])G[VILA]QC", q)
    return m[1] if m else ""


def _spread(rec, f, q: str, at: int, size: int, c: dict) -> None:
    """A piece named by another part may go on to both of its ends: then all of that part is
    here (GCaMP6s, found by its likeness to jGCaMP8f), and what it is made of needs no names."""
    n, st = len(rec.seq), f.location.strand
    s, e = bounds(f, n)
    if s > e:
        return
    ring = rec.seq + rec.seq + rec.seq
    first = (n + s - 1 if st == 1 else n + e)       # where the piece starts to be read
    k = next((k for k in range(9) if q[at:at + 12] == str((ring[first + k:first + k + 36] if st == 1 else ring[first - k - 36:first - k].reverse_complement()).translate())), None)
    if k is None:
        return
    lo = first + k - 3 * at if st == 1 else first - k + 3 * at
    whole = ring[lo:lo + 3 * len(q)] if st == 1 else ring[lo - 3 * len(q):lo].reverse_complement()
    if lo < 0 or str(whole.translate())[1:] != q[1:]:
        return
    a = lo - n if st == 1 else lo - n - 3 * len(q)
    if a < 0 or a + 3 * len(q) > n:
        return
    _is_whole(f)
    _set_span(f, a, a + 3 * len(q), n)
    rename(rec, f, c["name"])
    inner = [g for g in rec.features if g is not f and slug_of(g) and g.location.strand == st and _size(g) < 0.9 * _size(f) and _overlap(f, g) == _size(g)]
    names = [str(g.qualifiers["label"][0]) for g in inner]
    for g in [g for g in rec.features if not slug_of(g) and _size(g) > _size(f) and _overlap(f, g) == _size(f)]:
        raw = str(g.qualifiers["label"][0])
        bare = [re.sub(r"_\d+$| \[[^\]]*\]$", "", x) for x in names]
        spots = [(raw.index(x), raw.index(x) + len(x)) for x in bare if x in raw]
        if len(spots) >= 2:
            new = raw[:min(spots)[0]] + c["name"] + raw[max(y for _, y in spots):]
            for h in rec.features:
                if raw in map(str, h.qualifiers.get("parent", [])):
                    h.qualifiers["parent"] = [new]
            g.qualifiers["label"] = [new]
    rec.features = [g for g in rec.features if not any(g is x for x in inner) and not set(names) & set(map(str, g.qualifiers.get("parent", [])))]


def nearest_part(rec, cards: dict, seqs: dict) -> list[str]:
    """The engine may draw a protein as one relative with eleven changes when another is
    nearer (EGFP found as Citrine): the part with the fewest changed residues gives the name.
    Returns the names no longer used."""
    gone = []
    names = {s: q.rstrip("*") for s, (_, q) in seqs.items() if q and len(q) > 100 and cards.get(s, {}).get("coding")}
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        plain, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        span = piece_range(raw)
        nearly = bool(span) and span[0] <= 12 and span[1] >= c.get("bp", 0) - 16
        if raw.endswith(" [another form]"):
            plain, dna, nearly = raw.removesuffix(" [another form]"), [], True
        # a long piece whose residues are not its part's, but another's: that one names it (mEGFP drawn as mEmerald)
        if slug in names and span and not nearly and _size(f) >= 300:
            dna_ = f.extract(rec.seq)
            k = (1 - span[0]) % 3
            got = str(dna_[k:len(dna_) - (len(dna_) - k) % 3].translate())[1:-1]
            fits = [s for s, q in names.items() if got in q]
            if "*" not in got and got not in names[slug] and fits:
                new = min(fits, key=lambda s: (s not in ("EGFP", "mEGFP"), len(names[s]), s))
                at = 3 * (names[new].index(got) - 1)
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                _rename_in_fusion(rec, f, plain, cards[new]["name"])
                rename(rec, f, f"{cards[new]['name']} ({max(1, at + 1)}-{at + 3 * (len(got) + 2)})")
                _spread(rec, f, names[new], at // 3 + 1, len(got), cards[new])
                continue
        if slug not in names or dna or not (nearly or residues and not is_piece_of_part(f, cards)):
            continue
        dna_ = f.extract(rec.seq)
        k = (1 - span[0]) % 3 if span else 0
        got = str(dna_[k:len(dna_) - (len(dna_) - k) % 3].translate()).rstrip("*")
        if len(got) < 100 or "*" in got:
            continue

        def apart(q):
            """Fewest changed residues between the two, a few at either end aside, and the shift."""
            other = 20 if colour(q) and colour(got) and colour(q) != colour(got) else 0
            return min(((other if (m := sum(x != y for x, y in zip(got[max(0, -d) + 3:-3], q[max(0, d) + 3:]))) > 3 else 0) + m + abs(len(q) - d - len(got)) // 4, abs(d), d) for d in range(-3, 6))
        here = apart(names[slug])
        best = min(((apart(q), s) for s, q in names.items() if abs(len(q) - len(got)) <= 6), default=None)
        if not best or best[0][0] >= here[0] or best[0][0] > 0.05 * len(got):
            continue
        (_, _, d), new = best
        q = names[new]
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[max(0, d):], got[max(0, -d):]), max(0, d) + 1) if x != y and 3 < i <= len(q) - 3]
        f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                   for x in f.qualifiers.get("db_xref", [])]
        _drop_changes(rec, raw)
        _is_whole(f)
        _rename_in_fusion(rec, f, plain, cards[new]["name"])
        rename(rec, f, cards[new]["name"] + (f" [{', '.join(diff)}]" if 0 < len(diff) <= 5 else f" [{len(diff)} changes]" if diff else ""))
        gone.append(slug)
    return gone


def true_names(rec, cards: dict, seqs: dict) -> list[dict]:
    """A protein found as a changed copy of one part may be another protein, by every residue
    behind the first three: another catalog part (EGFP without its start codon, found as GFP),
    or a published relative of one (Citrine, found as YFP with Q69M). It gets that name."""
    ours, theirs = None, None
    finds = []
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c = cards.get(slug, {})
        plain, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        # one that lost its first codons in a fusion is drawn as a piece; it is as whole as they are
        span = piece_range(raw) if is_piece_of_part(f, cards) else None
        nearly = bool(span) and span[0] <= 12 and span[1] >= c.get("bp", 0) - 12
        if not c.get("coding") or not (nearly or residues and not span):
            continue
        read = f.extract(rec.seq)
        read = read[-span[0] % 3 + 1 if span and span[0] % 3 != 1 else 0:]
        core = _translate(rec, str(read)).rstrip("*")[3:]
        if len(core) < 80 or "*" in core:
            continue

        def same(q, core=core):
            j = q.find(core)
            return 0 <= j <= 8 and len(q) - j - len(core) <= 3
        ours = ours or {s: q.rstrip("*") for s, (_, q) in seqs.items() if q and len(q) > 100}
        fits = [s for s, q in ours.items() if same(q) and s != slug and cards.get(s, {}).get("coding")]
        if len(fits) == 1:
            new = fits[0]
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + new if str(x).endswith("/" + slug) else x
                                       for x in f.qualifiers.get("db_xref", [])]
            _drop_changes(rec, raw)
            _is_whole(f)
            _rename_in_fusion(rec, f, plain, cards[new]["name"])
            rename(rec, f, cards[new]["name"])
            continue
        if theirs is None:
            theirs = {}
            for s, card in cards.items():
                for name, diff, url, *what in card.get("relatives", []) if s in ours else []:
                    q = list(ours[s])
                    for t in diff.split():
                        q[int(t[1:-1]) - 1] = t[-1]
                    theirs[name, s] = ("".join(q), url, s, diff.split(), "".join(what))
        fits = [(name, *rest) for (name, _), (q, *rest) in theirs.items() if same(q)]
        but = ""
        if not fits:                    # two changes that came along with many copies of GFP
            fits = [(name, *rest) for (name, _), (q, *rest) in theirs.items() if same(_usual_gfp(q), _usual_gfp(core))]
            if fits:
                q = theirs[min(fits, key=lambda x: x[0].lower())[0::2][:2]][0]
                but = _join([f"{x}{at}{y}" for at, x, y, text in (
                    (80, "Q", "R", "HMKRHDFF"), (80, "R", "Q", "HMKQHDFF"), (231, "H", "L", "ITLGMDEL"), (231, "L", "H", "ITHGMDEL"))
                    if text in core and text not in q])
        if not fits and any("fpbase" in r[2] for r in c.get("relatives", [])) and core:
            # no published protein is the same: one that is much closer than the catalog's part gives the name (YPet with A206K)
            off = lambda q: [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q[-len(core):], core), len(q) - len(core) + 1) if x != y] if len(core) <= len(q) <= len(core) + 8 else ["?"] * 99
            mine = off(seqs[slug][1].rstrip("*"))
            near = min(((len(off(q)), name.lower(), name, off(q), url, base) for (name, _), (q, url, base, *_) in theirs.items() if "fpbase" in url), default=None)
            if near and near[0] <= 2 and 2 * near[0] <= len(mine) and len(mine) >= 4:
                _, _, name, extra, url, base = near
                f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x for x in f.qualifiers.get("db_xref", [])]
                told = _join(paper_numbers(extra, cards[base]) or extra)
                if nearly:
                    _is_whole(f)
                _drop_changes(rec, raw)
                s, e = bounds(f, n := len(rec.seq))
                # its own start codon, where the first residues are others
                if read[:3].upper() != "ATG" and s <= e and 30 < s and e < n - 30:
                    up = str(rec.seq[s - 25:s - 1] if f.location.strand == 1 else rec.seq[e:e + 24].reverse_complement()).upper()
                    codons = [up[i:i + 3] for i in range(0, 24, 3)][::-1]
                    k = codons.index("ATG") + 1 if "ATG" in codons else 0
                    if k and not {"TAA", "TAG", "TGA"} & set(codons[:k]):
                        _set_span(f, s - 1 - (3 * k if f.location.strand == 1 else 0), e + (0 if f.location.strand == 1 else 3 * k), n)
                        s, e = bounds(f, n)
                finds.append({"kind": "named", "tone": "found", "slug": base, "start": s, "end": e, "minor": False, "score": 60,
                              "title": f"{name} with {told}", "text": f"Of the published fluorescent proteins, this one is closest to {name}, a relative of {_names(cards[base], base)}. It differs from {name} by {told}.",
                              "source": "FPbase", "url": url})
                _rename_in_fusion(rec, f, plain, name)
                rename(rec, f, f"{name} {' '.join(paper_numbers(extra, cards[base]) or extra)}")
                continue
        if not fits:
            continue
        name, url, base, diff, what = min(fits, key=lambda x: x[0].lower())
        if nearly or base != slug:      # told against the part it was made from, not the one it happened to match
            f.qualifiers["db_xref"] = [str(x).rpartition("/")[0] + "/" + base if str(x).endswith("/" + slug) else x
                                       for x in f.qualifiers.get("db_xref", [])]
            slug, c, residues = base, cards[base], diff
        _is_whole(f)
        s, e = bounds(f, len(rec.seq))
        others = sorted({x[0] for x in fits if x[0] != name})
        also = f", also called {_join(others)}" if others else ""
        listed = paper_numbers(residues, c) or residues
        told = f" It differs from {'GFPmut2, the GFP of the catalog,' if slug == 'GFP' else _names(c, slug)} by {_join(listed)}." if len(residues) <= 6 and not re.match(r"\d+ ", residues[0]) else ""
        finds.append({"kind": "named", "tone": "found", "slug": slug, "start": s, "end": e, "minor": not what, "score": 60 if what else 40,
                      "title": f"{_names(c, slug)} here is {name}" if what else f"{name}, a relative of {_names(c, slug)}", "text": f"Its residues are those of {name}{also}{f', but for {but}' if but else ''}.{told}{' ' + what if what else ''}",
                      "source": "FPbase" if "fpbase" in url else ("PMID " if "pubmed" in url else "UniProt " if "uniprot" in url else "GenBank " if "nuccore" in url else "Addgene ") + url.rstrip("/").rpartition("/")[2], "url": url})
        _rename_in_fusion(rec, f, plain, name)
        rename(rec, f, name)
    return finds


def _rename_in_fusion(rec, f, old: str, new: str) -> None:
    for g in rec.features:
        raw = str((g.qualifiers.get("label") or [""])[0])
        if g.type == "CDS" and not slug_of(g) and _overlap(f, g) >= 0.9 * _size(f):
            told = re.sub(rf"(?<![\w(]){re.escape(old)}(?![\w(])", new, raw, count=1)
            if told != raw:
                for k in rec.features:
                    if raw in map(str, k.qualifiers.get("parent", [])):
                        k.qualifiers["parent"] = [told]
                g.qualifiers["label"] = [told]


def _usual_gfp(q: str) -> str:
    return q.replace("HMKRHDFF", "HMKQHDFF").replace("ITHGMDEL", "ITLGMDEL")


def _is_whole(f) -> None:
    f.type = "CDS"
    for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
        f.qualifiers.pop(k, None)


def _drop_changes(rec, raw: str) -> None:
    """Take the marks of single changes off a feature that turned out to be another part."""
    rec.features = [g for g in rec.features if not (raw in map(str, g.qualifiers.get("parent", [])) and g.type == "misc_feature"
                    and re.fullmatch(r"[A-Z]\d+[A-Z]", str(g.qualifiers["label"][0])))]


def true_starts(rec, cards: dict, own=()) -> None:
    """A reading frame that opens inside a promoter or its intron starts at its first ATG
    behind that part: what lies before is not translated."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    n = len(rec.seq)
    whole = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") in ("promoter", "intron") and not is_piece_of_part(g, cards)]
    whole += [g for g in own if g.location is not None and g.location.strand in (1, -1) and _size(g) >= 60
              and (g.type == "promoter" or g.type == "regulatory" and "promoter" in str(g.qualifiers.get("regulatory_class", "")) + own_label(g))]
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or f.location is None or "source" in f.type or f.location.strand not in (1, -1):
            continue
        plus, (s, e) = f.location.strand == 1, bounds(f, n)
        size = _size(f)
        first = s if plus else e
        cut = 0
        for g in whole:
            a, b = bounds(g, n)
            if g.location.strand == f.location.strand and (first - a) % n < _size(g):
                cut = max(cut, ((b - s) % n if plus else (e - a) % n) + 1)
        inside = [g for g in rec.features if g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding")
                  and g.location.strand == f.location.strand and _overlap(f, g) >= 0.9 * _size(g)]
        room = min(((bounds(g, n)[0] - s) % n if plus else (e - bounds(g, n)[1]) % n for g in inside), default=size - 90)
        # what lies before the first protein is the back of a gene read the other way: no protein
        before = SimpleLocation(s - 1, s - 1 + room) if plus else SimpleLocation(e - room, e)
        back = inside and room >= 60 and 0 <= before.start and before.end <= n and any(
            g is not f and slug_of(g) and cards.get(slug_of(g), {}).get("coding") and g.location.strand == -f.location.strand
            and max(0, min(bounds(g, n)[1], before.end) - max(bounds(g, n)[0] - 1, before.start)) >= 0.6 * room for g in rec.features)
        if not back and (not cut or cut > 1500 or cut >= size):
            continue
        read = str(f.extract(rec.seq)).upper()
        at = room if back else next((k for k in range(cut + (-cut % 3), room + 1, 3) if read[k:k + 3] == "ATG"), None)
        if at is None:
            continue
        x, y = (s - 1 + at, s - 1 + size) if plus else (s - 1, s - 1 + size - at)
        x, y = (x - n, y - n) if x >= n else (x, y)
        st = f.location.strand
        f.location = SimpleLocation(x, y, st) if y <= n else CompoundLocation(
            [SimpleLocation(x, n, st), SimpleLocation(0, y - n, st)][::1 if plus else -1])
        # the unnamed stretch in front may run past the first part drawn inside
        was = re.match(r"\[(\d+) aa\]-", raw)
        aa = max((room - at) // 3, int(was[1]) - at // 3 if was else 0)
        new = re.sub(r"^\[\d+ aa\]-", f"[{aa} aa]-" if aa >= 10 else "", raw)
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]


def plain_children(rec, cards: dict, seqs: dict) -> None:
    """A sub-feature that is a catalog part to the last base needs no list of changes behind its name."""
    by_name = {c.get("name"): s for s, c in cards.items()}
    for f in rec.features:
        raw = str(f.qualifiers.get("label", [""])[0])
        m = re.fullmatch(r"(.+) \(((?:[acgt]\d+[acgt](?:, )?)+)\)", raw)
        slug = by_name.get(m[1]) if m and f.qualifiers.get("parent") else None
        if slug and str(f.extract(rec.seq)).upper() == (seqs.get(slug) or ("",))[0].partition("|")[0].upper():
            f.qualifiers["label"] = [m[1]]


def fill_fusions(rec, cards: dict) -> None:
    """A fusion's name leaves a protein that is here in another form as a number of residues
    ("[1374 aa]"): when one protein drawn inside fills that place, its name goes there."""
    for f in [f for f in rec.features if f.qualifiers.get("label") and re.search(r"\[\d+ aa\]", str(f.qualifiers["label"][0]))]:
        raw = str(f.qualifiers["label"][0])
        room = [m for m in re.finditer(r"(?<![^-])\[(\d+) aa\](?![^-])", raw) if int(m[1]) >= 100]
        inside = [g for g in rec.features if g is not f and _size(g) < _size(f) and g.location.strand == f.location.strand
                  and _overlap(f, g) == _size(g) and cards.get(slug_of(g), {}).get("coding")]
        fits = []
        for m in room:
            for g in inside:
                name = re.sub(r" (\[[^\]]*\]|\(\d+-\d+\))$", "", re.sub(r"_\d+$", "", str(g.qualifiers["label"][0])))
                if 0.9 * int(m[1]) <= _size(g) / 3 <= int(m[1]) and name not in raw:
                    fits.append((m, name))
        if len(fits) != 1:
            continue
        m, name = fits[0]
        new = raw[:m.start()] + name + raw[m.end():]
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new if x == raw else x for x in map(str, g.qualifiers["parent"])]
        f.qualifiers["label"] = [new]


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
            f.qualifiers["note"] = [x for x in f.qualifiers.get("note", []) if "original_label" not in str(x)]


def lead_with_the_protein(rec, cards: dict) -> None:
    """The map cuts long names: "NLS (nucleoplasmin)-dCas9-VP64" would read "NLS (nucleopl...".
    A long fusion is called by its proteins; its small tags are drawn on their own, and the
    note keeps the whole order."""
    small = {c.get("name") for c in cards.values() if c.get("feature_type") == "protein_domain" and 0 < (c.get("bp") or 0) <= 100}
    small |= {f"{k}xHis" for k in range(6, 20)}
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or len(raw) <= 20 or not any(raw.startswith(f"{x}-") for x in small if x):
            continue
        rest = raw
        while hit := next((x for x in sorted(filter(None, small), key=len, reverse=True) if rest.startswith(f"{x}-")), None) \
                or (m := re.match(r"(\[[1-5]?\d aa\]|…)-", rest)) and m[1]:
            rest = rest[len(hit) + 1:]
        if rest in small or rest.startswith("[") or len(raw) - len(rest) <= 10:      # short enough to leave the protein in sight
            continue
        labels = {str(g.qualifiers["label"][0]) for g in rec.features if g.qualifiers.get("label")}
        if rest in labels:                          # the protein alone has that name on this map
            rest += " fusion"
        if rest in labels:
            continue
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [rest]
        f.qualifiers["label"] = [rest]
        f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"In order: {raw}"]


def full_names(rec, cards: dict) -> None:
    """The name of a fusion leaves out what stands in brackets right behind a part's name:
    ChR2(H134R) fused to YFP is not ChR2-YFP."""
    names = [(slug_of(g), g) for g in rec.features if slug_of(g)]
    for f in rec.features:
        raw = str((f.qualifiers.get("label") or [""])[0])
        if f.type != "CDS" or slug_of(f) or "-" not in raw:
            continue
        new = raw
        for s, g in names:
            m = re.fullmatch(r"([^\s()]+)(\([^\s()]+\))", cards.get(s, {}).get("name", ""))
            if m and _overlap(f, g) >= 0.9 * _size(g):
                new = re.sub(rf"(?<![\w]){re.escape(m[1])}(?![\w(])", m[0], new)
        if new != raw:
            for g in rec.features:
                if raw in map(str, g.qualifiers.get("parent", [])):
                    g.qualifiers["parent"] = [new]
            f.qualifiers["label"] = [new]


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


def spliced_genes(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene split by an intron the catalog knows (HygR of plant vectors): the piece drawn
    is one exon. When the rest of the protein is read on the other side of the intron, the
    gene is whole and is drawn from its start to its end."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SimpleLocation
    n, out = len(rec.seq), []
    introns = [g for g in top_parts(rec) if cards.get(slug_of(g), {}).get("feature_type") == "intron"]
    for f in list(top_parts(rec)):
        slug = slug_of(f)
        c, q = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1]
        if not introns or not q or c.get("feature_type") != "CDS" or not is_piece_of_part(f, cards) or f not in rec.features:
            continue
        q = q.rstrip("*")
        st, (s, e) = f.location.strand, bounds(f, n)
        for g in introns:
            a, b = bounds(g, n)
            if g.location.strand != st or min(b, e) - max(a, s) > 30 or min(abs(a - e), abs(s - b)) > 60:
                continue
            ahead = (a < s) == (st == 1)                    # the intron lies before this exon
            lo, hi = (s, min(n, b + 3 * len(q) + 30)) if b > e else (max(1, a - 3 * len(q) - 30), e)
            if b > e:
                other = (b + 1 - 60, hi)
            else:
                other = (lo, a - 1 + 60)
            piece = rec.seq[max(0, other[0] - 1):other[1]]
            piece = piece if st == 1 else piece.reverse_complement()
            mine = rec.seq[s - 1:e] if st == 1 else rec.seq[s - 1:e].reverse_complement()
            here = max((str(mine[k:len(mine) - (len(mine) - k) % 3].translate()) for k in range(3)),
                       key=lambda x: sum(x[i:i + 8] in q for i in range(0, len(x) - 8, 8)))
            # the drawn piece may run a few residues into the intron
            known = [i for i in range(len(here) - 7) if here[i:i + 8] in q]
            core = here[known[0]:known[-1] + 8] if known else ""
            at = q.find(core)
            if len(core) < 20 or at < 0:
                continue
            rest = q[:at] if ahead else q[at + len(core):]
            # the last codons before the splice site may be split by it
            want = rest[:-8] if ahead else rest[8:]
            if len(want) < 12:
                continue
            for k in range(3):
                read = str(piece[k:len(piece) - (len(piece) - k) % 3].translate())
                j = read.find(want)
                if j < 0:
                    continue
                x = k + 3 * j                                # where it starts in ``piece``, along the strand
                y = x + 3 * len(want) + (0 if ahead else 3)
                p0, p1 = max(0, other[0] - 1), min(n, other[1])
                u, v = (p0 + x, p0 + y) if st == 1 else (p1 - y, p1 - x)
                left, right = min(u, s - 1), max(v, e)
                raw = str(f.qualifiers["label"][0])
                f.location = SimpleLocation(left, right, st)
                f.qualifiers["label"] = [f"{c.get('name', slug)} (split by an intron)"]
                f.qualifiers.pop("truncated", None)
                f.type = "gene"
                names = {raw}
                rec.features = [h for h in rec.features if h is f or not names & set(map(str, h.qualifiers.get("parent", [])))]
                out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": slug, "start": left + 1, "end": right, "score": 50,
                            "title": f"{_names(c, slug)} is split by an intron",
                            "text": f"The {_names(cards.get(slug_of(g), {}), slug_of(g))} lies inside the gene. Joined, the two exons encode the whole protein."})
                break
            else:
                continue
            break
    return out


def _joined(ring: str, exons: list, q: str) -> str:
    """The protein read from exons cut exactly at GT and AG; empty when no such cut keeps its length."""
    from Bio.Seq import Seq
    text, at = "", 0                       # ``ring`` starts at the start codon
    for (_, y), (x, _), r in zip(exons, exons[1:], range(len(exons))):
        done = len(text) + y - at                       # bases of the protein up to here
        # the next exon starts at residue: the lengths of all exons and the gaps in residues between them
        want = next((3 * i for i in range(max(0, done // 3 - 2), done // 3 + 5) if q[i:i + 6] and str(Seq(ring[x:x + 18]).translate())[:len(q[i:i + 6])] == q[i:i + 6]), None)
        if want is None:
            return ""
        cut = next(((y + a, x - b) for a in sorted(range(-6, 10), key=abs) if (b := want - done - a) is not None and -9 <= b <= 9
                    and ring[y + a:y + a + 2] == "GT" and ring[x - b - 2:x - b] == "AG"), None)
        if cut is None:
            return ""
        text += ring[at:cut[0]]
        at = cut[1]
    text += ring[at:exons[-1][1]]
    read = str(Seq(text[:len(text) // 3 * 3]).translate())
    return read + q[len(read):] if "*" not in read and 0 <= len(q) - len(read) <= 2 else ""


def exon_chains(rec, cards: dict, seqs: dict) -> list[dict]:
    """A gene written with several introns, as worm vectors have it: exon after exon of one
    protein, from its start to its end, on one strand. The pieces become the gene."""
    from Bio.Seq import Seq
    n, out = len(rec.seq), []
    text = {1: str(rec.seq).upper(), -1: str(rec.seq.reverse_complement()).upper()}
    if rec.annotations.get("topology") == "circular":
        text = {k: v + v[:6000] for k, v in text.items()}
    for f in list(top_parts(rec)):
        slug, st = slug_of(f), f.location.strand
        c, own = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*")
        span = piece_range(str(f.qualifiers["label"][0]))
        if span is None and c.get("feature_type") == "CDS" and len(own) >= 100 and not is_minor(f):
            head = str(f.extract(rec.seq)[:42].translate())         # called whole, though it starts in other sequence
            if sum(x != y for x, y in zip(head[1:14], own[1:14])) >= 5:
                span = (43, 3 * len(own))
        if c.get("feature_type") != "CDS" or len(own) < 100 or not span or not any(f is g for g in rec.features):
            continue
        s, e = bounds(f, n)
        start = (s - 1 if st == 1 else n - e) - (span[0] - 1)
        if span[0] > 9:                 # the start lies upstream, before an intron
            at = s - 1 if st == 1 else n - e
            reach = text[st][max(0, at - 1500):at + 30]
            heads = {q[:8] for _, q in seqs.values() if q and own[14:34] in q[:60]}
            hits = [k + 3 * i for k in range(3) for t in [str(Seq(reach[k:len(reach) - (len(reach) - k) % 3]).translate())] for h in heads if (i := t.rfind(h)) >= 0]
            if not hits:
                continue
            start = max(0, at - 1500) + max(hits)
        if start < 0:
            continue
        ring = text[st][start:start + 3 * len(own) + 3000]
        reads = [str(Seq(ring[k:len(ring) - (len(ring) - k) % 3]).translate()) for k in range(3)]
        family = [slug] + [k for k, (_, q) in seqs.items() if k != slug and q and (q[4:24] == own[4:24] or own[14:34] in q[:60]) and abs(len(q.rstrip("*")) - len(own)) < 12]
        best = None
        for name in family:
            q = seqs[name][1].rstrip("*")
            done, at, exons, same = 1, 0, [], 0
            while done < len(q) - 2:
                hit = None
                for skip in range(0, 3):                    # up to two residues lie across the splice sites
                    word = q[done + skip:done + skip + 7]
                    if len(word) < min(7, len(q) - done - skip) or len(word) < 3:
                        break
                    for k in range(3):
                        i = reads[k].find(word, max(0, (at - k) // 3))
                        if i >= 0 and k + 3 * i - at <= 1100 and (hit is None or k + 3 * i < hit[0]):
                            hit = (k + 3 * i, k, i, skip)
                    if hit:
                        break
                if hit is None:
                    break
                x, k, i, skip = hit
                r, j = done + skip, 0
                miss = 0
                while r + j < len(q) and i + j < len(reads[k]):
                    if reads[k][i + j] != q[r + j]:
                        if reads[k][i + j + 1:i + j + 5] != q[r + j + 1:r + j + 5] or r + j + 5 > len(q):
                            break
                        miss += 1                           # a changed residue inside an exon
                    j += 1
                exons.append((x, x + 3 * j))
                same += j - miss
                done, at = r + j, x + 3 * j
            def spliced(x, y):          # GT...AG, and no reading frame through it
                gap = ring[x:y]
                return y - x >= 40 and "GT" in ring[max(0, x - 6):x + 8] and "AG" in ring[y - 8:y + 6] \
                    and (len(gap) % 3 or "*" in str(Seq(gap).translate()) or bool(re.search("TTT[CT]AG", ring[y - 12:y + 6])))
            if not all(spliced(u[1], v[0]) for u, v in zip(exons, exons[1:])):
                continue
            if len(exons) > 1 and done >= len(q) - 2 and (best is None or same > best[0]):
                if read := _joined(ring, exons, q):
                    best = (same, name, exons, len(q), read)
        if not best or best[0] < 0.95 * best[3]:
            continue
        same, name, exons, size, read = best
        # the residues at the joints count as well: they may hold the chromophore
        near = [(sum(x != y for x, y in zip(read[1:], v[1].rstrip("*")[1:])) + (20 if colour(v[1]) and colour(v[1]) != colour(read) else 0), o != name, o)
                for o, v in seqs.items() if v[1] and len(v[1].rstrip("*")) == len(read) and cards.get(o, {}).get("feature_type") == "CDS"]
        miss, _, name = min(near, default=(99, 0, name))
        if miss > 0.05 * len(read) or _cells(cards[name]) == ["bacteria"] and cards[name].get("marker") or re.match(_PHAGE_GENE, name):
            continue
        q = seqs[name][1].rstrip("*")
        changed = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, read), 1) if x != y and i > 1]
        lo, hi = start, start + exons[-1][1]
        # a gap that holds another gene is an insert, not an intron (mCherry cloned into lacZα)
        gaps = [(start + u[1], start + v[0]) for u, v in zip(exons, exons[1:])]
        if any(cards.get(slug_of(g), {}).get("feature_type") != "intron" and _size(g) >= 90 and slug_of(g) != name and any(
                sum(min(y, q + k) - max(x, p + k) for k in (0, n) if min(y, q + k) > max(x, p + k)) >= 0.9 * _size(g)
                for x, y in gaps for p, q in [(bounds(g, n)[0] - 1, bounds(g, n)[0] - 1 + _size(g)) if st == 1 else (n - bounds(g, n)[1], n - bounds(g, n)[1] + _size(g))])
               for g in top_parts(rec) if not is_piece_of_part(g, cards)):
            continue
        lo, hi = (lo, hi) if st == 1 else (n - hi, n - lo)
        card = cards[name]
        others = [g for g in top_parts(rec) if g is not f and cards.get(slug_of(g), {}).get("coding") and is_piece_of_part(g, cards)]
        f.qualifiers = {"label": [f"{card.get('name', name)} (with introns)"], "db_xref": [PART_IRI + name]}
        f.type = "gene"
        _set_span(f, lo, hi, n)
        gone = [g for g in others if _overlap(f, g) >= 0.9 * _size(g)]
        names = {str(g.qualifiers["label"][0]) for g in gone}
        rec.features = [g for g in rec.features if not any(g is x for x in gone) and not names & set(map(str, g.qualifiers.get("parent", [])))]
        a, b = bounds(f, n)
        out.append({"kind": "spliced", "tone": "found", "minor": True, "slug": name, "start": a, "end": b, "score": 50,
                    "title": f"{_names(card, name)} with {len(exons) - 1} intron{'s' if len(exons) > 2 else ''}",
                    "text": f"Its {len(exons)} exons, joined, encode the whole protein" + (
                        "." if not changed else f", with {_join(paper_numbers(changed, card) or changed)}." if len(changed) <= 8 else f", with {len(changed)} changed residues.")})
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


def _set_span(f, lo: int, hi: int, n: int) -> None:
    """Put a feature on the 0-based stretch lo..hi, which may pass the end of a circle."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    st, lo, hi = f.location.strand, lo % n, (hi - 1) % n + 1
    f.location = SimpleLocation(lo, hi, st) if lo < hi else CompoundLocation(
        [SimpleLocation(lo, n, st), SimpleLocation(0, hi, st)][::1 if st == 1 else -1])


def trim_pieces(rec, cards: dict, seqs: dict, halves: bool = True) -> list[dict]:
    """A piece of a gene found by its protein may run on into its neighbours, and the rest of
    the protein may lie elsewhere on the plasmid (a protein with another one inserted in it):
    cut the first to what matches, look for the second, and say what is there."""
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n, out = len(rec.seq), []
    parts = top_parts(rec)
    for f in list(parts):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*")
        span = piece_range(raw)
        if not span or len(q) < 55 or c.get("feature_type") != "CDS" or _size(f) < 90:
            continue
        dna = f.extract(rec.seq)
        best = None
        for k in range(3):
            t = str(dna[k:len(dna) - (len(dna) - k) % 3].translate())
            hits = [(i, p) for i in range(len(t) - 7) if (p := q.find(t[i:i + 8])) >= 0]
            if hits and (best is None or len(hits) > len(best[2])):
                best = (k, t, hits)
        if not best:
            continue
        k, t, hits = best
        (i, p), (j, r) = hits[0], hits[-1]
        while i > 0 and p > 0 and t[i - 1] == q[p - 1]:
            i, p = i - 1, p - 1
        j, r = j + 8, r + 8
        while j < len(t) and r < len(q) and t[j] == q[r]:
            j, r = j + 1, r + 1
        # changed residues near an end are no reason to cut it: only a stretch that is another protein's
        def foreign(a, b, least=5):
            m = min(len(a), len(b))
            return len(a) >= least and sum(x == y for x, y in zip(a[-m:] if m else "", b[-m:] if m else "")) < 0.4 * len(a)
        cut5 = i if foreign(t[:i], q[:p], 1 if p > 12 or c.get("name", "").startswith("lacZ") else 5) else 0
        tail = t[j:].rstrip("*")
        few = 1 if r < len(q) - 12 else 5
        cut3 = len(tail) if foreign(tail[::-1], q[r:][::-1][-len(tail) or None:], few) and foreign(tail, (q[r:] + " " * len(tail))[:len(tail)], few) else 0
        # the match may go on past the piece's edge
        s, e = bounds(f, n)
        wide = (rec.seq + rec.seq)[e:e + 90] if f.location.strand == 1 else (rec.seq + rec.seq)[(s - 91) % n:(s - 91) % n + 90].reverse_complement()
        more = 0
        if j == len(t) and (len(dna) - k) % 3 == 0 and s <= e and e + 90 <= n and s > 90:
            for x, y in zip(str(wide.translate()), q[r:]):
                if x != y:
                    break
                more += 1
        if more and 3 * r >= span[1] - 2:
            f.location = SimpleLocation(s - 1 - (3 * more if f.location.strand == -1 else 0), e + (3 * more if f.location.strand == 1 else 0), f.location.strand)
            j, r, cut3 = j + more, r + more, 0
            span = (span[0], 3 * r)
        if p == 0 and i == 1 and t[0] == "M":     # a start codon put before the part's first residue
            cut5 = 1
        if cut5 or cut3 or more:
            a = k + 3 * i if cut5 else 0
            b = _size(f) - (k + 3 * j) if cut3 else 0
            s, e = bounds(f, n)
            lo = s - 1 + (a if f.location.strand == 1 else b)
            _set_span(f, lo, lo + _size(f) - a - b, n)
            span = (3 * p + 1 if cut5 else span[0], 3 * r if cut3 else span[1])
            old = raw
            raw = re.sub(r"\(\d+-\d+\)", f"({span[0]}-{span[1]})", raw, count=1)
            s, e = bounds(f, n)
            keep = []
            for g in rec.features:
                if old in map(str, g.qualifiers.get("parent", [])):
                    if _overlap(f, g) < _size(g):
                        continue
                    g.qualifiers["parent"] = [raw]
                keep.append(g)
            rec.features = keep
            f.qualifiers["label"] = [raw]
            f.qualifiers["truncated"] = ["yes"]
        # the rest of the protein, exact, somewhere else
        if not halves or any(g is not f and slug_of(g) == slug for g in parts):
            continue
        head, end = q[:max(0, span[0] // 3)], q[(span[1] + 2) // 3:]
        rest, first = (head, 0) if len(head) >= len(end) else (end, len(q) - len(end))
        if len(rest) < 20:
            continue
        found = _read_elsewhere(rec, rest)
        if not found or found[3] < 0.6 * len(rest):
            continue
        # relatives of one length differ by a few residues: the one that fits what is read here gives the name
        if j - i == r - p and t[i:j] != q[p:r]:
            off = lambda s: sum(x != y for x, y in zip(t[i:j], s[p:r]))
            kin = [(off(s), o, s) for o, v in seqs.items() if o != slug and cards.get(o, {}).get("feature_type") == "CDS"
                   and len(s := (v or ("", ""))[1].rstrip("*")) == len(q) and s[first:first + len(rest)] == rest]
            if kin and min(kin)[0] < off(q):
                _, slug, q = min(kin)
                c, old = cards[slug], raw
                raw = f"{c.get('name', slug)} ({span[0]}-{span[1]})"
                for g in rec.features:
                    if old in map(str, g.qualifiers.get("parent", [])):
                        g.qualifiers["parent"] = [raw]
                f.qualifiers["label"], f.qualifiers["db_xref"] = [raw], [PART_IRI + slug]
        lo, hi, at, size = found
        st = f.location.strand
        a, b = 3 * (first + at) + 1, 3 * (first + at + size)
        name = _names(c, slug)
        g = SeqFeature(SimpleLocation(lo, hi, _strand_of(rec, lo, hi, rest[at:at + size])), type="misc_feature")
        g.qualifiers = {"label": [f"{c.get('name', slug)} ({a}-{b})"], "db_xref": [PART_IRI + slug], "truncated": ["yes"], "split": ["yes"]}
        # the two follow each other without a base between them: one piece
        s, e = bounds(f, n)
        x, y = ((s, e, *span), (lo + 1, hi, a, b)) if a > span[0] else ((lo + 1, hi, a, b), (s, e, *span))
        if g.location.strand == st and s <= e and lo + 1 <= hi and y[2] == x[3] + 1 and (y[0] == x[1] + 1 if st == 1 else x[0] == y[1] + 1):
            old, joined = str(f.qualifiers["label"][0]), f"{c.get('name', slug)} ({x[2]}-{y[3]})"
            gone = [h for h in parts if h is not f and slug_of(h) == slug and piece_range(_label(h)) and _overlap(g, h) >= 0.5 * _size(h)]
            rec.features = [h for h in rec.features if not any(h is z for z in gone)]
            _set_span(f, min(s - 1, lo), max(e, hi), n)
            for h in rec.features:
                if old in map(str, h.qualifiers.get("parent", [])):
                    h.qualifiers["parent"] = [joined]
            f.qualifiers["label"], f.qualifiers["truncated"] = [joined], ["yes"]
            continue
        over = [h for h in parts if any(h is x for x in rec.features) and _overlap(g, h) >= 0.5 * _size(g)]
        # a short piece that several relatives share was named for one of them: this protein has it too
        if any(not piece_range(str(h.qualifiers["label"][0])) or cards.get(slug_of(h), {}).get("feature_type") != "CDS"
               or _overlap(g, h) < 0.9 * _size(h) for h in over):
            continue
        gone = {str(h.qualifiers["label"][0]) for h in over}
        rec.features = [x for x in rec.features if not any(x is h for h in over) and not gone & set(map(str, x.qualifiers.get("parent", [])))]
        rec.features.append(g)
        f.qualifiers["split"] = ["yes"]
        s, e = bounds(f, n)
        # from the end of the first part to the start of the second, as the gene is read
        front, back = ((s, e), (lo + 1, hi)) if a > span[0] else ((lo + 1, hi), (s, e))
        gap = (back[0] - 1 - front[1]) % n if st == 1 else (front[0] - 1 - back[1]) % n
        near = g.location.strand == st and gap <= 3000
        changed = [f"{q[p + x]}{p + x + 1}{t[i + x]}" for x in range(min(j - i, r - p)) if t[i + x] != q[p + x]] if j - i == r - p else []
        told = ""
        if 0 < len(changed) <= 5:
            told = f" It carries {_join(paper_numbers(changed, c) or changed)}."
        x, y = sorted([(lo + 1, hi, a, b), (s, e, span[0], span[1])], key=lambda v: v[2])
        out.append({"kind": "split", "tone": "found", "minor": False, "slug": slug, "start": s, "end": e, "score": 70,
                    "title": f"{name} is here in two parts" + (f", {gap:,} bp apart" if near else ""),
                    "text": f"Its residues {x[2] // 3 + 1}\u2013{x[3] // 3} are at {x[0]:,}\u2013{x[1]:,}, its residues "
                            f"{y[2] // 3 + 1}\u2013{y[3] // 3} at {y[0]:,}\u2013{y[1]:,}."
                            + (" What lies between them is read in the same protein, and the catalog's part does not have it." if near and _open_between(rec, f, g) else "") + told})
    return out


def _read_elsewhere(rec, prot: str):
    """The longest exact run (12 residues or more) of ``prot`` in the six frames: (lo, hi, where in ``prot``, residues)."""
    n, best = len(rec.seq), None
    for st, s in ((1, rec.seq), (-1, rec.seq.reverse_complement())):
        for k in range(3):
            t = str(s[k:n - (n - k) % 3].translate())
            for p in range(0, len(prot) - 11, 4):
                i = t.find(prot[p:p + 12])
                if i < 0:
                    continue
                a, b, u = p, p + 12, i
                while a > 0 and u > 0 and t[u - 1] == prot[a - 1]:
                    a, u = a - 1, u - 1
                while b < len(prot) and u + b - a < len(t) and t[u + b - a] == prot[b]:
                    b += 1
                x, y = k + 3 * u, k + 3 * (u + b - a)
                if best is None or b - a > best[3]:
                    best = (x, y, a, b - a) if st == 1 else (n - y, n - x, a, b - a)
    return best


def _strand_of(rec, lo: int, hi: int, prot: str) -> int:
    return 1 if str(rec.seq[lo:hi].translate()) == prot else -1


def _open_between(rec, f, g) -> bool:
    """One reading frame runs through both pieces."""
    n = len(rec.seq)
    (a, b), (c, d) = sorted((bounds(f, n), bounds(g, n)))
    if a > b or c > d or (d - a + 1) % 3:
        return False
    dna = rec.seq[a - 1:d] if f.location.strand == 1 else rec.seq[a - 1:d].reverse_complement()
    return "*" not in str(dna.translate())[:-1]


def held_in_the_er(rec, cards: dict) -> list[dict]:
    """A protein of the catalog whose reading frame ends in KDEL: the signal is four residues, too short for a part, and changes where the protein goes."""
    n, out, seen = len(rec.seq), [], set()
    ring = {1: str(rec.seq).upper() * 2, -1: str(rec.seq.reverse_complement()).upper() * 2}
    for f in top_parts(rec):
        c = cards.get(slug_of(f), {})
        if not c.get("coding") or c.get("marker") or f.location.strand not in (1, -1) or is_piece_of_part(f, cards) or _size(f) < 60 or _size(f) % 3:
            continue
        s, e = bounds(f, n)
        strand = f.location.strand
        at, text = (s - 1 if strand == 1 else (n - e) % n), ring[strand]
        k = at + _size(f)
        if text[k - 3:k] in ("TAA", "TAG", "TGA"):
            k -= 3
        while k + 3 <= at + n and text[k:k + 3] not in ("TAA", "TAG", "TGA"):
            k += 3
        if k + 3 > at + n or k - at - _size(f) > 6000:
            continue
        tail = str(type(rec.seq)(text[k - 12:k]).translate())
        if tail != "KDEL":
            continue
        lo = (k - 12) % n if strand == 1 else (n - k) % n
        if lo in seen:
            continue
        seen.add(lo)
        out.append({"kind": "design", "tone": "found", "minor": False, "slug": slug_of(f), "score": 60, "start": lo + 1, "end": (lo + 11) % n + 1,
                    "title": "This protein ends in KDEL, the signal that keeps proteins in the ER",
                    "text": f"The reading frame of {_names(c, slug_of(f))} ends in these four residues. They hold a protein in the endoplasmic reticulum once it has entered it.",
                    "source": "PMID 3545499", "url": "https://pubmed.ncbi.nlm.nih.gov/3545499/"})
    return out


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


def without_introns(rec, cards: dict) -> None:
    """A gene with introns is found by its protein too, on a copy that has none: that copy
    is the plain gene, which is drawn beside it."""
    parts = top_parts(rec)
    gone = [f for f in parts if cards.get(slug_of(f), {}).get("feature_type") == "gene" and _size(f) < 0.9 * cards[slug_of(f)].get("bp", 0)
            and any(g is not f and cards.get(slug_of(g), {}).get("coding") and _overlap(f, g) >= 0.8 * _size(f) for g in parts)]
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone)
                    and not names & set(map(str, f.qualifiers.get("parent", [])))]


def right_gateway_sites(rec, cards: dict) -> None:
    """attL1 and attL2 share most of their length: the bases of the core say which one it is."""
    for f in top_parts(rec):
        m = re.fullmatch(r"Gateway_att([LRBP])([12])", slug_of(f))
        if not m:
            continue
        s = str(f.extract(rec.seq)).upper()
        s += "|" + s[::-1].translate(str.maketrans("ACGT", "TGCA"))
        one, two = "TTTTGTACAAA" in s, "CTTGTACAAAG" in s
        if one == two or (one and m[2] == "1") or (two and m[2] == "2"):
            continue
        slug = f"Gateway_att{m[1]}{'2' if two else '1'}"
        if slug in cards and not is_piece_of_part(f, cards):
            f.qualifiers["db_xref"] = [PART_IRI + slug if str(x).endswith("/" + slug_of(f)) else x for x in f.qualifiers.get("db_xref", [])]
            rename(rec, f, cards[slug]["name"])


def only_ends(rec, cards: dict, seqs: dict) -> None:
    """Changes that belong to the joint, not to the part: the last residue of a protein that
    is fused to another one, and the first residues of a tag right behind an intron."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    ring = str(rec.seq).upper()
    back = ring[::-1].translate(str.maketrans("ACGT", "TGCA"))
    for f in top_parts(rec):
        c, prot = cards.get(slug_of(f), {}), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        raw = str(f.qualifiers["label"][0])
        _, dna, residues = change_tokens(re.sub(r"_\d+$", "", raw))
        if not prot or dna or not residues or is_piece_of_part(f, cards):
            continue
        s, e = bounds(f, n)
        text, at = (ring, s - 1) if f.location.strand == 1 else (back, n - e)
        text += text if circular else ""
        after = text[at + _size(f):at + _size(f) + 3]
        keep = []
        gone = {int(m[1]) for t in residues if (m := re.fullmatch(r"[A-Z](\d+)[A-Z]", t))}
        last = len(prot)                # changes that run up to the joint without a break belong to it
        while last in gone and last > len(prot) - 5:
            last -= 1
        if last < len(prot) and last - 1 in gone:       # one residue that is the same by chance
            last -= 2
        for t in residues:
            m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", t)
            i = int(m[2]) if m else 0
            if m and i > last and after not in ("TAA", "TAG", "TGA", ""):
                continue
            # the first two residues of a tag are often those of the linker or the exon before it
            if m and i <= 2 and len(prot) <= 45 and c.get("feature_type") != "CDS":
                continue
            here = at + 3 * (i - 1) - max(0, 3 * len(prot) - _size(f))      # the first residues may lie in the exon before
            if m and i <= 3 and text[here:here + 3] in ("CAG", "TAG") and text[max(0, here - 4):here].count("T") >= 3 \
                    and any("GT" in text[max(0, here - k):max(0, here - k) + 2] for k in range(40, 200)):
                continue
            keep.append(t)
        if len(keep) < len(residues):
            f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"At the joint with what lies beside it: {', '.join(t for t in residues if t not in keep)}."]
            rename(rec, f, c["name"] + (f" [{', '.join(keep)}]" if keep else ""))


def complete_domains(rec, cards: dict, seqs: dict) -> None:
    """A tag drawn as a piece although every residue of it is here."""
    n = len(rec.seq)
    ring = rec.seq + rec.seq
    for f in top_parts(rec):
        c, q = cards.get(slug_of(f), {}), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        span = piece_range(str(f.qualifiers["label"][0]))
        if not span or not 8 <= len(q) <= 80 or c.get("feature_type") == "CDS" or (span[0] - 1) % 3:
            continue
        s, e = bounds(f, n)
        size = 3 * len(q)
        lo = s - 1 - (span[0] - 1) if f.location.strand == 1 else e + span[0] - 1 - size
        if (lo < 0 or lo + size > n) and rec.annotations.get("topology") != "circular":
            continue
        dna = ring[lo % n:lo % n + size]
        got = str((dna if f.location.strand == 1 else dna.reverse_complement()).translate())
        diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y]
        ends = sum(x != y for x, y in [*zip(q[:3], got[:3]), *zip(q[-3:], got[-3:])])
        if len(got) == len(q) and len(diff) <= 0.15 * len(q) and "*" not in got and ends < 2:
            _set_span(f, lo, lo + size, n)
            for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
                f.qualifiers.pop(k, None)
            rename(rec, f, c["name"] + (f" [{', '.join(diff)}]" if diff else ""))


def drop_scraps(rec, cards: dict) -> None:
    """Less than 60 bases and less than 40% of a promoter: the operator or the linker it shares
    with other promoters, not a piece of it."""
    gone = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("feature_type") == "promoter" and is_piece_of_part(f, cards)
            and _size(f) < 60 and _size(f) < 0.4 * (cards[slug_of(f)].get("bp") or 1)]
    # one 21 bp repeat of the SV40 origin, beside a whole one; an intein that shares half of the RecA mini-intein is another one
    gone += [f for f in top_parts(rec) if is_piece_of_part(f, cards)
             and (slug_of(f).startswith("SV40_ori") and _size(f) < 40 or slug_of(f) == "TMV_omega" and _size(f) < 30 or slug_of(f) == "Mtu_RecA_mini-intein_CM" and _size(f) < 400)]
    # a piece that is also changed at more than one base in 20 may come from a relative (the tet promoters, the
    # attP of lambda and HK022, the two RNAs of tobacco rattle virus): it gets no name
    for f in top_parts(rec):
        m = re.search(r"\(\d+-\d+\) \((?:(\d+) changes|(.+))\)$", str(f.qualifiers["label"][0]))
        if m and not cards.get(slug_of(f), {}).get("coding") and cards.get(slug_of(f), {}).get("feature_type") != "rep_origin" \
                and (int(m[1]) if m[1] else m[2].count(",") + 1) > _size(f) / (9 if _size(f) >= 300 and cards[slug_of(f)].get("feature_type") == "promoter" else 20):
            gone.append(f)
    gone += [f for f in top_parts(rec) if slug_of(f).startswith("TRV_RNA2") and re.search(r"\(\d+-\d+\) \(", str(f.qualifiers["label"][0]))]
    # under 30 bases, or under 40 and less than half of a part that is no gene and no site: what it shares with a relative
    # (the end that all RiboJ have, the -35 and -10 of a promoter), or chance
    gone += [f for f in top_parts(rec) if is_piece_of_part(f, cards) and not (c := cards.get(slug_of(f), {})).get("coding") and not c.get("mcs")
             and c.get("feature_type") not in ("protein_bind", "misc_recomb", "rep_origin", "primer_bind", "terminator")
             and (_size(f) < 30 or _size(f) < 40 and _size(f) < 0.5 * (c.get("bp") or 1)) and not re.search("att[BPLR]|lox|FRT|scaffold|MCS|^bom", slug_of(f))]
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
        if real and re.match(r"lox|FRT|.*_att[BP]|Gateway_att", slug_of(f)):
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
        used[name] = k
        for g in rec.features:
            if raw in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]
        f.qualifiers["note"] = [f"Differs from the catalog's sequence: {', '.join(real)}." if real else
                                "A few bases shorter than the catalog's sequence.", *f.qualifiers.get("note", []),
                                *([f"original_label: {name}"] if new != name else [])]


def near_elements(rec, cards: dict, seqs: dict) -> None:
    """Short elements the exact search misses: a 2A peptide with up to three changed residues
    and its end intact, a lac operator with the 17 bases of its core. And one it draws too
    many: a Kozak sequence opposite the start of a long frame, which is that start read backwards."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    fwd = str(rec.seq).upper()
    texts = {1: fwd, -1: str(Seq(fwd).reverse_complement())}
    twos = {s: seqs[s][1].rstrip("*") for s in ("P2A", "T2A", "E2A", "F2A") if s in seqs and s in cards}

    def draw(slug, label, a, b, strand, kind):
        lo, hi = (a, b) if strand == 1 else (n - b, n - a)
        g = SeqFeature(SimpleLocation(lo, hi, strand), type=kind)
        if any(slug_of(f) == slug and _overlap(f, g) for f in rec.features):
            return
        g.qualifiers = {"label": [label], "db_xref": [PART_IRI + slug]}
        rec.features.append(g)

    for strand, text in texts.items():
        for k in range(3):
            read = str(Seq(text[k:n - (n - k) % 3]).translate())
            for m in re.finditer("NPGP", read) if twos else ():
                end, best = m.end(), None
                for slug, q in twos.items():
                    got = read[max(0, end - len(q)):end]
                    diff = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(q, got), 1) if x != y] if len(got) == len(q) else None
                    if diff is not None and len(diff) <= 3 and (best is None or len(diff) < len(best[1])):
                        best = (slug, diff, len(q))
                if best and best[1]:
                    slug, diff, size = best
                    a, b = k + 3 * (end - size), k + 3 * end
                    lo, hi = (a, b) if strand == 1 else (n - b, n - a)
                    if not any(slug_of(f) in twos and _overlap(f, SeqFeature(SimpleLocation(lo, hi, strand))) for f in rec.features):
                        draw(slug, f"{cards[slug].get('name', slug)} [{', '.join(diff)}]", a, b, strand, "protein_domain")
    core = "TTGTGAGCGGATAACAA"
    if "lacO" in cards and core in seqs.get("lacO", ("",))[0].partition("|")[0].upper():
        for strand, text in texts.items():
            for m in re.finditer(core, text):
                a, b = (m.start(), m.end()) if strand == 1 else (n - m.end(), n - m.start())
                if not any(re.match(r"lacO|lac[ _]?operator|symmetric lac", slug_of(f) or str(f.qualifiers.get("label", [""])[0]), re.I) and _overlap(f, SeqFeature(SimpleLocation(a, b, 1))) >= 15 for f in rec.features):
                    draw("lacO", f"{cards['lacO'].get('name', 'lacO')} (3-19)", m.start(), m.end(), strand, "protein_bind")
        for strand, text in texts.items():
            for m in re.finditer("CCCTATCAGTGATAGA", text) if "tetO2" in cards else ():
                a, b = (m.start(), m.end()) if strand == 1 else (n - m.end(), n - m.start())
                spot = SeqFeature(SimpleLocation(a, b, 1))
                if not any(re.search("tet|TRE|/TO|CuO", slug_of(f) + str(f.qualifiers.get("label", [""])[0])) and _overlap(f, spot) >= 12
                           and not is_piece_of_part(f, cards) for f in rec.features):
                    draw("tetO2", f"{cards['tetO2'].get('name', 'tetO2')} (2-17)", m.start(), m.end(), strand, "protein_bind")
    # a T-DNA border with one or two changes; every border has GGATATAT in its middle
    borders = {k: seqs[k][0].partition("|")[0].upper() for k in seqs if k.startswith("T-DNA_") and "_border" in k and k in cards}
    for strand, text in texts.items():
        for m in re.finditer("GGATATAT", text) if borders else ():
            found = []
            for slug, q in borders.items():
                a = m.start() - q.find("GGATATAT")
                got = text[max(0, a):a + len(q)]
                if "GGATATAT" in q and len(got) == len(q):
                    found.append(([f"{x}{i}{y}".lower() for i, (x, y) in enumerate(zip(q, got), 1) if x != y], slug, a, a + len(q)))
            found.sort(key=lambda x: len(x[0]))
            if not found or not 1 <= len(found[0][0]) <= 2 or len(found) > 1 and len(found[1][0]) == len(found[0][0]):
                continue
            diff, slug, a, b = found[0]
            spot = SeqFeature(SimpleLocation(a, b, 1) if strand == 1 else SimpleLocation(n - b, n - a, 1))
            over = [f for f in rec.features if "_border" in slug_of(f) and _overlap(f, spot)]
            if all(piece_range(str(f.qualifiers["label"][0])) and len(change_tokens(str(f.qualifiers["label"][0]))[1]) >= 1 for f in over):
                rec.features = [f for f in rec.features if not any(f is g for g in over)]
                draw(slug, f"{cards[slug].get('name', slug)} ({', '.join(diff)})", a, b, strand, "repeat_region")
    # a scrap of a promoter with changes is an operator or a spacer that others have too
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("feature_type") == "promoter" and piece_range(str(f.qualifiers["label"][0])) \
                and _size(f) < min(60, 0.9 * cards[slug_of(f)].get("bp", 0)) \
                and any(change_tokens(str(f.qualifiers["label"][0]))[1:]):
            raw = str(f.qualifiers["label"][0])
            rec.features = [g for g in rec.features if g is not f and raw not in map(str, g.qualifiers.get("parent", []))]
    # the engine does not count a change of the very last residue
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        m = re.fullmatch(r"(.+) \[([A-Z]\d+[A-Z](?:, [A-Z]\d+[A-Z])*)\]", raw)
        if not m or len(q) < 60 or _size(f) not in (3 * len(q), 3 * len(q) + 3):
            continue
        got = str(f.extract(rec.seq).translate()).rstrip("*")
        if len(got) == len(q) and got[-1] != q[-1] and f"{q[-1]}{len(q)}{got[-1]}" not in m[2]:
            new = f"{m[1]} [{m[2]}, {q[-1]}{len(q)}{got[-1]}]"
            for g in rec.features:
                if raw in map(str, g.qualifiers.get("parent", [])):
                    g.qualifiers["parent"] = [new]
            f.qualifiers["label"] = [new]

    def codons(strand, at):
        text = texts[strand] + (texts[strand] if circular else "")
        return next((i // 3 for i in range(0, len(text) - at - 2, 3) if text[at + i:at + i + 3] in ("TAA", "TAG", "TGA")), (len(text) - at) // 3)
    for f in [f for f in rec.features if "kozak" in slug_of(f).lower()]:
        s, e = bounds(f, n)
        if s > e:
            continue
        st = f.location.strand
        a = s - 1 if st == 1 else n - e                 # its first base, read along its strand
        mine = [a + i for i in range(0, e - s + 6) if texts[st][a + i:a + i + 3] == "ATG"]
        o = n - e if st == 1 else s - 1                 # the same place on the other strand
        other = [max(0, o - 6) + i for i in range(0, e - s + 12) if texts[-st][max(0, o - 6) + i:max(0, o - 6) + i + 3] == "ATG"]
        if other and max(codons(-st, x) for x in other) >= 100 and max((codons(st, x) for x in mine), default=0) < 30:
            rec.features.remove(f)


def halves_of_b0015(rec, cards: dict, seqs: dict) -> None:
    """B0015 is made of two older terminators, rrnB T1 and T7Te. A piece that is mostly one of
    them is that terminator: most vectors have it from elsewhere."""
    whole = (seqs.get("B0015_terminator") or ("",))[0].partition("|")[0].upper()
    n = len(rec.seq)
    for f in top_parts(rec) if whole else ():
        raw = str(f.qualifiers["label"][0])
        span = piece_range(raw)
        if slug_of(f) != "B0015_terminator" or not span or _size(f) != span[1] - span[0] + 1 or len(f.location.parts) > 1:
            continue
        for slug in ("rrnBT1", "T7Te"):
            s = (seqs.get(slug) or ("",))[0].partition("|")[0].upper()
            at = whole.find(s) if s and slug in cards else -1
            lo, hi = max(span[0], at + 1), min(span[1], at + len(s))
            if at < 0 or hi - lo + 1 < 0.8 * _size(f) or hi - lo + 1 < 20:
                continue
            a, b = lo - span[0], span[1] - hi
            start = bounds(f, n)[0] - 1 + (a if f.location.strand == 1 else b)
            _set_span(f, start, start + hi - lo + 1, n)
            x, y = lo - at, hi - at
            name = cards[slug].get("name", slug)
            f.qualifiers["db_xref"] = [PART_IRI + slug]
            rename(rec, f, name if (x, y) == (1, len(s)) else f"{name} ({x}-{y})")
            break


def trc_not_tac(rec, cards: dict, seqs: dict) -> None:
    """trc is tac with one more base between its two boxes. Read as tac with an insertion it
    would have the wrong name: it is trc, and the operator behind it stands on its own."""
    trc = (seqs.get("Ptrc") or ("",))[0].partition("|")[0].upper()
    n = len(rec.seq)
    for f in top_parts(rec) if trc else ():
        # and the other way round: trc without one base of its spacer is tac
        seq = str(f.extract(rec.seq)).upper()
        if slug_of(f) == "Ptrc" and "TTGACAATTAATCATCGGCTCGTATAATG" in seq and (tac := (seqs.get("Ptac") or ("",))[0].partition("|")[0].upper()):
            raw = str(f.qualifiers["label"][0])
            a = tac.find("TTGACAATTAATCATCGGCTCGTATAATG")
            b = a + 29
            while a >= 0 and b < len(tac) and tac[a:b + 1] in seq:
                b += 1
            if a >= 0:
                _free_children(rec, raw)
                f.qualifiers["db_xref"] = [PART_IRI + "Ptac"]
                f.qualifiers.pop("note", None)
                f.qualifiers.pop("synonym", None)
                rename(rec, f, f"{cards['Ptac'].get('name', 'Ptac')} ({a + 1}-{b})" if b - a < len(tac) else cards["Ptac"].get("name", "Ptac"))
            continue
        if slug_of(f) != "Ptac" or not str(f.extract(rec.seq)).upper().startswith(trc):
            continue
        raw = str(f.qualifiers["label"][0])
        if any(slug_of(g) == "Ptrc" and _overlap(f, g) >= 0.9 * len(trc) for g in top_parts(rec)):
            _free_children(rec, raw)
            rec.features = [g for g in rec.features if g is not f]
            continue
        _free_children(rec, raw)
        s, e = bounds(f, n)
        start = s - 1 if f.location.strand == 1 else (e - len(trc)) % n
        _set_span(f, start, start + len(trc), n)
        f.qualifiers["db_xref"] = [PART_IRI + "Ptrc"]
        f.qualifiers.pop("note", None)
        f.qualifiers["synonym"] = ["trc promoter"]
        rename(rec, f, cards["Ptrc"].get("name", "Ptrc"))


def one_name_per_gene(rec, cards: dict, seqs: dict) -> None:
    """Of two proteins drawn on the same bases, the one with fewer changed residues stays."""
    parts = [f for f in top_parts(rec) if cards.get(slug_of(f), {}).get("coding") and _size(f) >= 300 and len((seqs.get(slug_of(f)) or ("", ""))[1]) >= 100]

    def off(f):
        q, got = seqs[slug_of(f)][1].rstrip("*"), str(f.extract(rec.seq)[:_size(f) // 3 * 3].translate()).rstrip("*")
        return min(sum(x != y for x, y in zip(got[max(0, -d):], q[max(0, d):])) + abs(len(q) - d - len(got)) for d in range(-3, 6))
    gone = []
    for i, f in enumerate(parts):
        for g in parts[i + 1:]:
            if f.location.strand == g.location.strand and not any(x is f or x is g for x in gone) and _overlap(f, g) >= 0.9 * max(_size(f), _size(g)):
                gone.append(f if off(f) > off(g) else g)
    names = {str(f.qualifiers["label"][0]) for f in gone}
    rec.features = [f for f in rec.features if not any(f is g for g in gone) and not names & set(map(str, f.qualifiers.get("parent", [])))]


def whole_relatives(rec, cards: dict, seqs: dict) -> None:
    """A piece of a part that has published relatives may be the end of one of them (CLIP-tag,
    found as the end of SNAP-tag): read over the part's whole length it is that protein."""
    n = len(rec.seq)
    for f in top_parts(rec):
        slug, raw = slug_of(f), str(f.qualifiers["label"][0])
        c, q, span = cards.get(slug, {}), (seqs.get(slug) or ("", ""))[1].rstrip("*"), piece_range(raw)
        if not span or not c.get("relatives") or len(q) < 100 or span[0] % 3 != 1:
            continue
        s, e = bounds(f, n)
        before, after = span[0] - 1, 3 * len(q) - span[1]
        lo, hi = (s - 1 - before, e + after) if f.location.strand == 1 else (s - 1 - after, e + before)
        if s > e or lo < 0 or hi > n or after < 0:
            continue
        read = rec.seq[lo:hi]
        got = str((read if f.location.strand == 1 else read.reverse_complement()).translate())
        for _, diff, *_ in c["relatives"]:
            want = list(q)
            for t in diff.split():
                want[int(t[1:-1]) - 1] = t[-1]
            if got[3:] == "".join(want)[3:]:
                _set_span(f, lo, hi, n)
                _is_whole(f)
                rename(rec, f, f"{c.get('name', slug)} [{len(diff.split())} changes]")
                break


def clean_joints(rec, cards: dict, seqs: dict) -> None:
    """Where a protein is joined to another, its first or last residues are often the partner's or
    a linker's. They are no changes of it: it is drawn as far as it is that protein."""
    n = len(rec.seq)
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        if len(q) < 60 or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\](_\d+)?$", raw) or len(f.location.parts) > 1 or f.location.strand not in (1, -1) or _size(f) % 3:
            continue
        got = str(f.extract(rec.seq).translate())
        if "*" in got or not 0 <= len(q) - len(got) <= 4:
            continue
        d = max(range(len(q) - len(got) + 1), key=lambda d: sum(x == y for x, y in zip(got, q[d:])))
        part = q[d:d + len(got)]                # drawn from residue d + 1 on
        s, e = bounds(f, n)
        plus = f.location.strand == 1
        ring = rec.seq + rec.seq + rec.seq
        before = ring[n + s - 1 - 9:n + s - 1] if plus else ring[n + e:n + e + 9].reverse_complement()
        after = ring[n + e:n + e + 9] if plus else ring[n + s - 1 - 9:n + s - 1].reverse_complement()
        size, a, b = len(got), 0, len(got)
        if got[0] != "M" and "*" not in str(before.translate()):
            k = next((k for k in range(0, 9) if got[k:k + 6] == part[k:k + 6]), 0)
            a = k if sum(x != y for x, y in zip(got[1:k], part[1:k])) >= 2 or d and k else 0
        if "*" not in str(after.translate()):
            k = next((k for k in range(size, size - 14, -1) if got[k - 6:k] == part[k - 6:k]), size)
            b = k if sum(x != y for x, y in zip(got[k:], part[k:])) >= 3 else size
        if not a and b == size:
            continue
        rest = [f"{part[i]}{i + d + 1}{got[i]}" for i in range(max(a, 1), b) if part[i] != got[i]]
        x, y = (s - 1 + 3 * a, s - 1 + 3 * b) if plus else (e - 3 * b, e - 3 * a)
        _set_span(f, x % n, x % n + 3 * (b - a), n)
        plain = re.sub(r"_\d+$", "", raw).rpartition(" [")[0]
        _drop_changes(rec, raw)
        rename(rec, f, plain + (f" [{', '.join(rest)}]" if 0 < len(rest) <= 5 else f" [{len(rest)} changes]" if rest else ""))


def exact_sibling(rec, cards: dict, seqs: dict) -> None:
    """A protein drawn as one part with changes that is another part to the last residue is
    that other part: human ubiquitin is not a yeast one with three changes."""
    n = len(rec.seq)
    exact = {}
    for s, (_, q) in seqs.items():
        q = (q or "").rstrip("*")
        if len(q) >= 60 and cards.get(s, {}).get("coding"):
            exact.setdefault(q, s)
            exact.setdefault(q.removeprefix("M"), s)
    for f in list(rec.features):
        c, slug = cards.get(slug_of(f), {}), slug_of(f)
        raw = str((f.qualifiers.get("label") or [""])[0])
        if not c.get("coding") or not re.search(r" \[[^\]]+\](_\d+)?$", raw) or f.location is None or f.location.strand not in (1, -1) or _size(f) % 3 or is_piece_of_part(f, cards):
            continue
        read = str(f.extract(rec.seq).translate()).rstrip("*")
        other = exact.get(read) or exact.get(read[1:])      # inside a fusion the first Met is often another residue
        if not other or other == slug:
            continue
        rec.features = [g for g in rec.features if g is f or slug_of(g) or raw not in map(str, g.qualifiers.get("parent", []))]
        name = cards[other].get("name", other)
        f.qualifiers["db_xref"] = [PART_IRI + other]
        for k in ("note", "synonym", "citation"):
            f.qualifiers.pop(k, None)
        _is_whole(f)
        _rename_in_fusion(rec, f, raw, name)
        _rename_in_fusion(rec, f, c.get("name", slug), name)
        rename(rec, f, name)


def _free_children(rec, raw: str) -> None:
    """Sub-features that are parts themselves stay on the map without their parent; the rest go with it."""
    kids = [g for g in rec.features if raw in map(str, g.qualifiers.get("parent", []))]
    rec.features = [g for g in rec.features if not any(g is k for k in kids) or slug_of(g)]
    for g in kids:
        g.qualifiers.pop("parent", None)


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


def drop_inner_relatives(rec, cards: dict) -> None:
    """A protein with changes inside a larger catalog protein that is here unchanged is that
    protein's own domain: the calmodulin of GCaMP is told by GCaMP."""
    parts = top_parts(rec)
    for f in parts:
        raw = str(f.qualifiers["label"][0])
        if not cards.get(slug_of(f), {}).get("coding") or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\]", raw) or _size(f) < 150:
            continue
        if any(g is not f and g.location.strand == f.location.strand and slug_of(g) != slug_of(f) and cards.get(slug_of(g), {}).get("coding")
               and str(g.qualifiers["label"][0]) == cards[slug_of(g)].get("name") and _size(g) > 1.2 * _size(f) and _overlap(f, g) >= 0.98 * _size(f) for g in parts):
            rec.features = [x for x in rec.features if x is not f and raw not in map(str, x.qualifiers.get("parent", []))]


def cut_tails(rec, seqs: dict) -> None:
    """A changed protein is drawn as far as it is that protein."""
    from Bio.SeqFeature import SimpleLocation
    n = len(rec.seq)
    # a protein that lost its last residues in a fusion: what follows is the partner, no change
    for f in top_parts(rec):
        raw, q = str(f.qualifiers["label"][0]), (seqs.get(slug_of(f)) or ("", ""))[1].rstrip("*")
        if len(q) < 100 or not re.search(r"\[(\d+ changes|[A-Z]\d+[A-Z].*)\]$", raw) or _size(f) != 3 * len(q) or len(f.location.parts) > 1:
            continue
        got = str(f.extract(rec.seq).translate())
        diff = [i for i, (x, y) in enumerate(zip(q, got)) if x != y]
        tail = [i for i in diff if i >= len(q) - 8]
        if len(got) != len(q) or len(tail) < 4 or "*" in got:
            continue
        cut = tail[0]
        rest = [f"{q[i]}{i + 1}{got[i]}" for i in diff if 0 < i < cut]
        if not rest:                    # ``differences`` tells how it ends
            continue
        s, e = bounds(f, n)
        gone = 3 * (len(q) - cut)
        f.location = SimpleLocation(s - 1, e - gone, 1) if f.location.strand == 1 else SimpleLocation(s - 1 + gone, e, -1)
        plain = raw.rpartition(" [")[0]
        _drop_changes(rec, raw)
        rename(rec, f, plain + (f" [{', '.join(rest)}]" if 0 < len(rest) <= 5 else f" [{len(rest)} changes]" if rest else ""))


def insights(rec, own: list, cards: dict, stories: dict, seqs: dict | None = None) -> dict:
    import check
    import design as D
    near_elements(rec, cards, seqs or {})
    # a Kozak sequence starts proteins: inside a gene of the other strand it is chance
    # and inside one of its own strand too, unless it is where a protein of a fusion starts
    genes = [g for g in [*own, *top_parts(rec)] if g.location is not None and _size(g) >= 300 and (g.type == "CDS" or cards.get(slug_of(g), {}).get("coding"))]
    n = len(rec.seq)
    first = lambda g: bounds(g, n)[0] if g.location.strand != -1 else bounds(g, n)[1]
    rec.features = [f for f in rec.features if not ("kozak" in slug_of(f).lower() and any(
        _overlap(f, g) == _size(f) and (g.location.strand == -f.location.strand or slug_of(g) and abs(first(f) - first(g)) > 12) for g in genes))]
    # and one that no protein starts at is chance as well
    def opens(f):
        s, e = bounds(f, n)
        ring = rec.seq + rec.seq + rec.seq
        text = ring[n + s - 1:n + s + 3000] if f.location.strand != -1 else ring[n + e - 3000:n + e].reverse_complement()
        read = str(text)
        at = [i for i in range(_size(f) + 4) if read[i:i + 3].upper() == "ATG"]
        return any(len(str(text[i:i + (len(text) - i) // 3 * 3].translate()).partition("*")[0]) >= 60 for i in at) \
            or any(g.location.strand == f.location.strand and min((first(g) - first(f)) % n, (first(f) - first(g)) % n) <= 16 for g in genes)
    rec.features = [f for f in rec.features if "kozak" not in slug_of(f).lower() or opens(f)]
    proven = check.before_naming(rec, own, cards, seqs or {})
    waiting_tags(rec, cards, seqs or {})
    drop_outmatched(rec, cards)
    defined_variants(rec, cards, seqs or {})
    split = proven + exon_chains(rec, cards, seqs or {})
    whole = whole_genes(rec, cards, seqs or {})
    split += spliced_genes(rec, cards, seqs or {})
    whole += trim_pieces(rec, cards, seqs or {})
    turned = permuted(rec, cards, seqs or {})
    whole = [x for x in whole if x["kind"] != "split" or x["slug"] not in {t["slug"] for t in turned}] + turned[:1]
    natural_histidines(rec, cards)
    complete_domains(rec, cards, seqs or {})
    right_gateway_sites(rec, cards)
    name_changes(rec, cards, seqs or {})
    only_ends(rec, cards, seqs or {})
    without_introns(rec, cards)
    gone = nearest_part(rec, cards, seqs or {})
    whole = [x for x in whole if not (x["title"].startswith("Another form of") and x["slug"] in gone)]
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
    check.after_naming(rec, own, cards, seqs or {})
    whole = [x for x in whole if not x["title"].startswith("Another form of") or any(slug_of(f) == x["slug"] and "[another form]" in _label(f) for f in top_parts(rec))]
    full_names(rec, cards)
    true_starts(rec, cards, own)
    fill_fusions(rec, cards)
    plain_children(rec, cards, seqs or {})
    eight_histidines(rec)
    for f in rec.features:              # "...(4 dropped)..." reads as if something were lost
        for k in ("label", "parent"):
            if f.qualifiers.get(k):
                f.qualifiers[k] = [re.sub(r"-?\.{3}\(\d+ dropped\)\.{3}-?", "-…-", str(x)) for x in f.qualifiers[k]]
    lead_with_the_protein(rec, cards)
    guides = D.guides(rec, cards)
    drop_scraps(rec, cards)
    other_origins(rec, cards)
    one_row_of_uas(rec)
    for f in top_parts(rec):            # the file's gene starts further up, in the same frame: ours is not its beginning
        s, e = bounds(f, len(rec.seq))
        key = (slug_of(f), e if f.location.strand == 1 else s)
        if key in rec.annotations.get("starts", {}) and any(
                g.type == "CDS" and g.location is not None and g.location.strand == f.location.strand and _size(g) > _size(f) + 8 and _overlap(f, g) >= 0.95 * _size(f)
                and ((s - bounds(g, len(rec.seq))[0]) if f.location.strand == 1 else (bounds(g, len(rec.seq))[1] - e)) % 3 == 0 for g in own):
            del rec.annotations["starts"][key]
    left = unexplained(rec, own, cards, guides)
    trim_pieces(rec, cards, seqs or {}, halves=False)       # those that got their name on the way
    broken = broken_markers(rec, cards)
    broken += [x for x in unread_markers(rec, cards) if x["slug"] not in {b["slug"] for b in broken}]
    taken = {f["slug"] for f in broken}
    finds = unfused_tags(rec, cards) + split + broken + whole + named + D.empty_sites(rec, guides) + D.needs(rec, cards) + (D.switches(rec, cards) or D.floxed(rec, cards)) + D.unequal_itrs(rec, cards) + held_in_the_er(rec, cards) + D.tet_promoters(rec, cards) \
        + (hairpin(rec, cards) or repeats(rec, cards)) + differences(rec, cards, seqs) + other_replicon(rec, own, cards) \
        + [p for p in pieces(rec, cards, seqs or {}) if p["slug"] not in taken]
    # genes of conjugation, left over in many vectors that never use them: no alarm
    for f in finds:
        if f["kind"] == "broken" and f["tone"] == "check" and re.match(r"tra[A-Z]|.*[Mm]ob", f["slug"]):
            f |= {"tone": "found", "minor": True, "score": 30, "text": f["text"].replace(" Worth checking.", "")}
    for f in finds:                     # what a base change does to an origin is told only with a source
        if f["kind"] == "difference" and cards.get(f["slug"], {}).get("feature_type") == "rep_origin" and not f.get("source") and f["tone"] != "check":
            f |= {"minor": True, "score": min(f["score"], 30)}
    tidy(rec, cards)
    for f in [f for f in rec.features if f.qualifiers.pop("like", None)]:
        old = str(f.qualifiers["label"][0])
        new = f"{old.replace(' [another form]', '')} [a relative]"
        for g in rec.features:
            if old in map(str, g.qualifiers.get("parent", [])):
                g.qualifiers["parent"] = [new]
        f.qualifiers["label"] = [new]
    check, unmatched = map_check(rec, own, cards)
    for g in left:
        if g.get("opens") and not g.get("marker"):
            finds.append({"kind": "open_before", "tone": "check", "minor": True, "slug": "", "start": g["start"], "end": g["end"], "score": 36,
                          "title": f"The reading frame is open before {g['into']}",
                          "text": f"{g['into']} has its own start codon, but its reading frame is already open from a start codon at {g['opens']:,}. "
                                  "Translation that starts there would make a longer protein."})
    if rec.annotations.get("topology") == "circular" and len(rec.seq) >= 1500 and not any(
            cards.get(slug_of(f), {}).get("feature_type") == "rep_origin" for f in rec.features) and not any(f.type == "rep_origin" for f in own) \
            and not any(re.search(r"\b(ori|rep)", own_label(f), re.I) for f in own):
        finds.append({"kind": "no_origin", "tone": "found", "minor": False, "slug": "", "start": 1, "end": len(rec.seq), "score": 41,
                      "title": "No origin of replication found",
                      "text": "None of the catalog's origins is in this sequence. The sequence may be incomplete, or its origin may be one the catalog does not have."})
    finds.sort(key=lambda f: -f["score"])
    # main: warnings, then at most two of one kind, so the list stays varied.
    # Everything else is kept as minor, behind the page's "Show minor" switch.
    main, minor, counts = [], [], {}
    for f in finds:
        counts[f["kind"]] = counts.get(f["kind"], 0) + (not f["minor"])
        room = f["tone"] == "check" or (len(main) < MAX_FINDINGS and counts[f["kind"]] <= 2)
        (main if room and not f["minor"] else minor).append({**f, "minor": not (room and not f["minor"])})
    return {"findings": main + minor, "unexplained": left[:6], "short_gaps": [g for g in short_gaps(rec, own, guides) if g["start"] not in {x["start"] for x in left[:6]}],
            "profile": {**profile(rec, cards), "kind": D.kind(rec, cards, guides)}, "guides": guides, "map_check": check, "unmatched": unmatched,
            "stories": stories_for(rec, stories, cards)}
