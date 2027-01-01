"""What every other module reads from an annotated record: a feature's part, place, size and name."""
from __future__ import annotations

import os
import re

from seqmake.annotate.label_format import piece_range

PART_IRI = "https://w3id.org/seqmake/parts/part/"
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


def place_in_part(f) -> tuple[int, int] | None:
    """Which positions of its part a feature holds, from 1, when its name says so: "bom (12-141)"."""
    return piece_range(str(f.qualifiers["label"][0]))


def sequences_of(held: tuple | None) -> tuple[str, str]:
    """(bases, residues) of a part, from its entry in ``seqs``. A part kept as a protein has no bases of its own."""
    dna, protein = held or ("", "")
    return dna.partition("|")[0].upper(), (protein or "").rstrip("*")


def as_read(seq, strand: int):
    """Bases cut out of the plasmid, in the reading direction of a feature on ``strand``."""
    return seq.reverse_complement() if strand == -1 else seq


def complement(dna: str) -> str:
    """The other strand, in its own reading direction."""
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


def common_run(a: str, b: str) -> int:
    """How many letters two sequences have in common from their first one on."""
    return next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))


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
    # less than half of an element is not the element, whatever the engine calls it
    return bool(f.qualifiers.get("truncated")) or (c.get("genbank_type") == "CDS" and lost >= 15) or span[1] - span[0] + 1 < 0.5 * (c.get("bp") or 0)


def finding(kind: str, slug: str, start: int, end: int, title: str, text: str, score: float, *, minor: bool = False, tone: str = "found", **more) -> dict:
    """One thing to tell about a plasmid. ``start`` and ``end`` count from 1, and start > end runs over the origin. The findings with
    the highest ``score`` come first; a ``minor`` one is told on the card of its part only; ``tone`` is "check" for what may be a fault."""
    return {"kind": kind, "tone": tone, "minor": minor, "slug": slug, "start": start, "end": end, "title": title, "text": text, "score": score, **more}


def _pct(x: float) -> str:
    p = 100 * x
    return "less than 1%" if p < 1 else f"{p:.0f}%"


def _names(card: dict, fallback: str) -> str:
    """What a biologist calls it first, the catalog's precise name after it."""
    name = card.get("name") or fallback
    common = re.sub(r" \([^()]*\)$", "", card.get("common") or "")     # one bracket is enough
    return f"{common} ({name})" if common and not _key(name).startswith(_key(common)) else name


def _run(first: int, last: int) -> str:
    """A run of positions as a text shows it: 1,204\u20131,871."""
    return f"{first:,}\u2013{last:,}"


def _join(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def paper_numbers(residues: list, c: dict) -> list[str]:
    """The changes as papers number them, where that is known for all of them and differs
    from counting residues of the protein: EGFP's extra valine makes V163A residue 164."""
    out = []
    for t in residues:
        # the numbers before what an insertion brings: 100insGA, Δ8-10, fs@24
        head, ins, rest = re.fullmatch(r"(.*?)((?:del)?ins|$)(.*)", t).groups()
        at = [int(x) for x in re.findall(r"\d+", head)]
        off = [next((o for lo, hi, o in c.get("numbering", []) if lo <= x <= hi), None) for x in at]
        if not at or None in off:
            return []
        off = iter(off)
        out.append(re.sub(r"\d+", lambda m: str(int(m[0]) - next(off)), head) + ins + rest)
    return out if out != residues else []


def _overlap_span(f, a: int, b: int, n: int) -> int:
    """Bases of ``f`` in the stretch from ``a`` to ``b`` (0-based; ``b`` may lie past the origin)."""
    return sum(max(0, min(e + d, b) - max(s + d, a)) for s, e in spans(f) for d in (0, n))


def _cells(c: dict) -> list[str]:
    """The kinds of cell a part works in, in a reader's words."""
    return [x for x, hs in (("bacteria", {"e_coli", "bacteria"}), ("yeast", {"yeast", "s_cerevisiae"}),
                            ("mammalian cells", {"mammalian"}), ("plants", {"plants"}),
                            ("insect cells", {"insect"})) if hs & set(c.get("hosts", []))]


def _overlap(a, b) -> int:
    return sum(max(0, min(e, y) - max(s, x)) for s, e in spans(a) for x, y in spans(b))


def own_label(f) -> str:
    keys = ("label", "gene", "product", "standard_name", "note")
    # the gene of these is the one they serve or lie in, not their own name
    if f.type in ("regulatory", "promoter", "terminator", "polyA_signal", "RBS", "enhancer", "misc_feature", "misc_binding", "protein_bind", "sig_peptide", "mat_peptide", "misc_recomb") and 0 < len(str((f.qualifiers.get("note") or [""])[0])) <= 40:
        keys = ("label", "standard_name", "note", "gene", "product")
    # /gene="Nos" on a promoter that the note calls another one: the note says what it is
    note = " ".join(str((f.qualifiers.get("note") or [""])[0]).split())
    if f.type in ("regulatory", "promoter", "terminator", "intron", "misc_feature") and not f.qualifiers.get("label") and (m := re.match(r"derived from .+", note, re.I)):
        return m[0][:80]
    for k in keys:
        if f.qualifiers.get(k):
            told = " ".join(str(f.qualifiers[k][0]).split())[:80]
            kind = str((f.qualifiers.get("regulatory_class") or ["other"])[0]).replace("_", " ")
            # "EF1a" is the promoter of one and the terminator of another
            return f"{told} {kind}" if k in ("gene", "product") and f.type == "regulatory" and kind != "other" and kind not in told.lower() else told
    if f.qualifiers.get("bound_moiety"):
        return " ".join(str(f.qualifiers["bound_moiety"][0]).split())[:80]
    if f.type == "regulatory" and (kind := str((f.qualifiers.get("regulatory_class") or ["other"])[0])) != "other":
        return kind.replace("_", " ")
    return f.type


def _key(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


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


def followed(rec, f, cards: dict) -> bool:
    """Another protein or tag of the catalog, in the same frame, within twenty residues behind this one."""
    n, (s, e) = len(rec.seq), bounds(f, len(rec.seq))
    plus = f.location.strand == 1
    return any(g is not f and g.location.strand == f.location.strand and cards.get(slug_of(g), {}).get("coding")
               and 0 <= (gap := ((bounds(g, n)[0] - 1 - e) if plus else (s - 1 - bounds(g, n)[1])) % n) <= 60 and gap % 3 == 0 for g in top_parts(rec))


def same_share(a: str, b: str) -> float:
    """The share of residues two proteins have in common, aligned end to end, of the longer one."""
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    clean = lambda s: re.sub("[^ACDEFGHIKLMNPQRSTVWY]", "X", s)
    a, b = clean(a), clean(b)
    best = al.align(a, b)[0]
    return sum(x == y for (s, e), (t, _) in zip(*best.aligned) for x, y in zip(a[s:e], b[t:t + e - s])) / max(len(a), len(b))


def open_intron(dna: str, prot: str) -> tuple[int, int] | None:
    """The bases (from, to) of an intron that happens to be open in the frame of the gene: with GT...AG taken out,
    the gene reads as the protein again."""
    from Bio.Seq import Seq
    more = len(dna) - len(dna) % 3 - 3 * len(prot) - (3 if dna[-3:] in ("TAA", "TAG", "TGA") else 0)
    if more < 36:
        return None
    got = str(Seq(dna[:len(dna) - len(dna) % 3]).translate())
    same = 3 * len(os.path.commonprefix([got[1:], prot[1:]])) + 3
    for i in range(max(0, same - 12), same + 6):
        if dna[i:i + 2] == "GT" and dna[i + more - 2:i + more] == "AG" \
                and str(Seq(dna[:i] + dna[i + more:]).translate()).rstrip("*")[1:] == prot[1:]:
            return i, i + more
    return None


def count_changes(a: str, b: str, start: bool = True) -> int:
    """Residues that differ between two proteins aligned end to end; a stretch left out or put in counts once,
    and the residue of the start codon (``start``: the first one is) not at all."""
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    clean = lambda s: re.sub("[^ACDEFGHIKLMNPQRSTVWY]", "X", s)
    a, b = clean(a), clean(b)
    ta, tb = al.align(a, b)[0].aligned
    k = sum(x != y and "X" not in (x, y) and not (start and (s + i, t + i) == (0, 0)) for (s, e), (t, _) in zip(ta, tb) for i, (x, y) in enumerate(zip(a[s:e], b[t:t + e - s])))
    ends = [(0, 0), *((e, v) for (_, e), (_, v) in zip(ta, tb))], [*((s, u) for (s, _), (u, _) in zip(ta, tb)), (len(a), len(b))]
    return k + sum((s > e) + (u > v) for (e, v), (s, u) in zip(*ends))


def glows(card: dict) -> bool:
    """A fluorescent protein."""
    return card.get("part_type") == "fluorescent"


def _translate(rec, dna: str) -> str:
    return str((rec.seq[:0] + dna[:len(dna) - len(dna) % 3]).translate())


def set_label(rec, f, label: str) -> None:
    """Give a feature exactly this label, and tell its children."""
    old = str(f.qualifiers["label"][0])
    for g in rec.features:
        if old in map(str, g.qualifiers.get("parent", [])):
            g.qualifiers["parent"] = [label]
    f.qualifiers["label"] = [label]


def rename(rec, f, name: str) -> str:
    """Give a feature a plain name, numbered when the map has it already, and keep its children."""
    others = {str(g.qualifiers["label"][0]) for g in rec.features if g is not f and g.qualifiers.get("label")}
    new, k = name, 1
    while new in others:
        k += 1
        new = f"{name}_{k}"
    set_label(rec, f, new)
    if new != name:
        f.qualifiers["note"] = [*f.qualifiers.get("note", []), f"original_label: {name}"]
    return new


def _rename_in_fusion(rec, f, old: str, new: str) -> None:
    for g in rec.features:
        raw = str((g.qualifiers.get("label") or [""])[0])
        if g.type == "CDS" and not slug_of(g) and _overlap(f, g) >= 0.9 * _size(f):
            # the fusion may hold the part twice (CLIPf, SNAPf): each name in the label goes to the first copy
            # that stands behind the residues the label counts before it
            n = len(rec.seq)
            far = {id(h): ((bounds(h, n)[0] - bounds(g, n)[0]) if g.location.strand != -1 else (bounds(g, n)[1] - bounds(h, n)[1])) % n // 3
                   for h in rec.features if h is f or (h is not g and h.type != "primer_bind" and _overlap(h, g) >= 0.9 * _size(h)
                                                       and re.fullmatch(rf"{re.escape(old)}(_\d+|[ \[].*)?", str((h.qualifiers.get("label") or [""])[0])))}
            copies, told = sorted(far, key=far.get), raw
            for m in re.finditer(rf"(?<![\w(]){re.escape(old)}(?![\w(]| [A-Za-z(])", raw):
                before = sum(int(x.replace(",", "")) for x in re.findall(r"\[([\d,]+) aa\]", raw[:m.start()]))
                here = next((h for h in copies if far[h] >= before), None)
                if here == id(f):
                    told = raw[:m.start()] + new + raw[m.end():]
                    break
                if here is not None:
                    copies.remove(here)
            if told != raw:
                set_label(rec, g, told)


def _is_whole(f) -> None:
    f.type = "CDS"
    for k in ("truncated", "partial_match", "truncated_original_type", "tier"):
        f.qualifiers.pop(k, None)


def _called(f, cards: dict) -> str:
    """What a sentence calls a drawn part: a protein that turned out to be a named relative goes by that name."""
    c, plain = cards.get(slug_of(f), {}), re.sub(r"( \(with introns\))?(_\d+)?$", "", str(f.qualifiers["label"][0]))
    return next((r[0] for r in c.get("relatives") or [] if plain == r[0]), None) or _names(c, slug_of(f))


def _drop_changes(rec, raw: str, but=None) -> None:
    """Take marks off a feature that turned out to be another part, or to start elsewhere. Two kinds stand there:
    what sets the part apart from its original ("V184 (A in blaTEM-1)"), which goes only with the part, and
    where the copy differs from the part ("N863A", the engine's), all ``but`` those that still hold."""
    def gone(g):
        label = str((g.qualifiers.get("label") or [""])[0])
        if raw not in map(str, g.qualifiers.get("parent", [])) or g.type != "misc_feature":
            return False
        m = re.fullmatch(r"([A-Z]\d+[A-Z])(_\d+)?", label)
        return m[1] not in (but or ()) if m else but is None and bool(re.fullmatch(r"[A-Z]\d+ \([A-Z] in .+\)(_\d+)?", label))
    rec.features = [g for g in rec.features if not gone(g)]


def _set_span(f, lo: int, hi: int, n: int) -> None:
    """Put a feature on the 0-based stretch lo..hi, which may pass the end of a circle."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation
    st, lo, hi = f.location.strand, lo % n, (hi - 1) % n + 1
    f.location = SimpleLocation(lo, hi, st) if lo < hi else CompoundLocation(
        [SimpleLocation(lo, n, st), SimpleLocation(0, hi, st)][::1 if st == 1 else -1])


def edits(a: str, b: str) -> int:
    """The fewest single bases (or residues) changed, added or lost between two sequences."""
    from Bio.Align import PairwiseAligner
    if a == b:
        return 0
    al = PairwiseAligner(mode="global", match_score=0, mismatch_score=-1, open_gap_score=-1, extend_gap_score=-1)
    return int(-al.score(a, b))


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


PHAGE_GENE = r"f1_p|M13_|T7_lys|phiX"      # genes that no splicing reads
