"""Open reading frames: those of the plasmid, where the protein they stand for begins and ends, and which the map draws."""
from __future__ import annotations

import re
from dataclasses import dataclass

from Bio.SeqFeature import CompoundLocation, SimpleLocation
from seqmake.annotate.orf_detect import detect_orfs, unexplained_orfs

from record import MIN_ORF_AA, _called, _label, _size, _translate, bounds, slug_of, spans, top_parts

STARTS = ("ATG", "GTG", "TTG")

# the synthetic introns of C. elegans vectors (gtaagtttaaac ... ttttcag)
WORM_INTRON = re.compile(r"GTAAGTTTAAAC[ACGT]{20,45}TTTCAG")


@dataclass
class Frame:
    """A part of a reading frame that the engine found, with the fields of the engine's own (``ORFHit``)."""
    segments: list          # (start, end), 0-based and half-open; two when it runs over the origin
    strand: int
    length_bp: int
    protein_seq: str
    split: str = ""         # beside 2A peptides: "up to" one, "behind" one or "between" two

    @property
    def start(self) -> int:
        return self.segments[0][0]

    @property
    def end(self) -> int:
        return self.segments[-1][1]

    @property
    def length_aa(self) -> int:
        return len(self.protein_seq)


# ---------------------------------------------------------------- what a frame is made of

def segments_of(frame) -> list:
    return frame.segments or [(frame.start, frame.end)]


def ends_of(frame, n: int) -> list[int]:
    """Its first and its last base, from 1, in its reading direction."""
    return [frame.start % n + 1, (frame.end - 1) % n + 1][::frame.strand]


def lies_in(f, segments) -> bool:
    """A feature, or a piece of it that is nearly all of it, lies in a frame."""
    return any(sum(max(0, min(e, y) - max(s, x)) for s, e in segments) >= 0.9 * _size(f) for x, y in spans(f))


def shared_bases(frame, other) -> int:
    """The bases two reading frames have in common."""
    return sum(max(0, min(e, y) - max(s, x)) for s, e in segments_of(frame) for x, y in segments_of(other))


def residues_of(f, rec, start: int = 0) -> str:
    """The residues a feature would encode, read from its base ``start``."""
    return str(f.extract(rec.seq)[start:_size(f) // 3 * 3].translate())


def protein_of(rec, f) -> str:
    """The protein of a gene the visitor's file draws, read from its own first base: "" when a stop codon lies in it."""
    if f.type not in ("CDS", "gene", "mat_peptide", "sig_peptide") or not f.location.strand or _size(f) < 60:
        return ""
    residues = residues_of(f, rec).rstrip("*")
    return "" if "*" in residues or "X" in residues else residues


def known_in(rec, protein: str, parts) -> list:
    """Where the ``parts`` lie in the protein, so that a search for the rest leaves them out."""
    starts = [(protein.find(residues_of(f, rec).rstrip("*")), _size(f) // 3) for f in parts]
    return [[at, at + length] for at, length in starts]


# ---------------------------------------------------------------- the frames that stand for a protein

def protein_frames(rec, cards: dict) -> list:
    """The open reading frames of the plasmid, each from where its protein begins. Left out are those that an intron
    cuts, and what overlaps them."""
    found = detect_orfs(rec, min_length_aa=MIN_ORF_AA, start_codons={"ATG"}).orfs
    frames = [piece for o in found for piece in _between_2a(rec, _behind_promoters(rec, o, cards))]
    exons = [o for o in frames if _cut_by_intron(rec, o, cards)]
    return [o for o in frames if o not in exons and not any(shared_bases(o, x) > 0.4 * o.length_bp for x in exons)]


def _behind_promoters(rec, frame, cards: dict):
    """A frame drawn from an ATG inside the promoter or intron that reads into it starts at the first ATG
    behind it (and behind a T7 promoter that follows it)."""
    n, segments = len(rec.seq), segments_of(frame)
    over_origin = len(segments) == 2 and segments[0][1] == n and segments[1][0] == 0
    if len(segments) > 1 and not over_origin:
        return frame                    # exons
    size, behind = sum(e - s for s, e in segments), 0
    for start, end in sorted(_leaders(rec, frame, cards)):
        if start <= behind + (150 if behind else 0) and behind < end < size:
            behind = end
    skipped = frame.protein_seq.find("M", (behind + 2) // 3) if behind else 0
    if skipped <= 0 or frame.length_aa - skipped < 60:
        return frame
    return Frame(_without_first(segments, frame.strand, 3 * skipped), frame.strand, size - 3 * skipped, frame.protein_seq[skipped:])


def _leaders(rec, frame, cards: dict):
    """What stands before a protein and is not part of it: (start, end) of each, counted along the frame."""
    n, segments = len(rec.seq), segments_of(frame)
    first = segments[0][0] if frame.strand == 1 else segments[-1][1]
    for f in top_parts(rec):
        slug, (s, e) = slug_of(f), bounds(f, n)
        if s > e:
            continue
        if re.match("Gateway_att[LR]", slug):                   # an insert starts behind the site it was cloned with
            kept = 2                    # the ATG may begin with the last bases of the site
        elif f.location.strand != frame.strand:
            continue
        elif "IRES" in slug and _size(f) >= 300:
            kept = 12                   # it brings a start codon along in its last bases
        elif cards.get(slug, {}).get("genbank_type") in ("promoter", "intron"):
            kept = 0
        else:
            continue
        end = ((e - first) if frame.strand == 1 else (first - s + 1)) % n
        yield end - _size(f), end - kept


def _without_first(segments: list, strand: int, cut: int) -> list:
    """The segments of a frame without its first ``cut`` bases."""
    left = list(segments)[::strand]     # in reading direction
    while cut >= left[0][1] - left[0][0]:
        cut -= left[0][1] - left[0][0]
        left.pop(0)
    s, e = left[0]
    left[0] = (s + cut, e) if strand == 1 else (s, e - cut)
    return left[::strand]


def _between_2a(rec, frame) -> list:
    """A frame with 2A peptides makes several proteins: each is a frame of its own."""
    if len(segments_of(frame)) > 1:
        return [frame]
    (lo, hi), plus = segments_of(frame)[0], frame.strand == 1
    cuts = sorted(bounds(f, len(rec.seq))[1] if plus else bounds(f, len(rec.seq))[0] - 1 for f in top_parts(rec)
                  if re.match(r"[PTEF]2A", slug_of(f)) and f.location.strand == frame.strand and lies_in(f, [(lo, hi)])
                  and str(f.extract(rec.seq).translate()) in frame.protein_seq)
    if not cuts:
        return [frame]
    pieces, edges = [], [lo, *cuts, hi]
    for k, (s, e) in enumerate(zip(edges, edges[1:])):
        first, last = (k == 0, k == len(cuts))[::frame.strand]
        at = (s - lo if plus else hi - e) // 3
        protein = frame.protein_seq[at:at + (e - s) // 3].rstrip("*")
        if len(protein) >= 30:
            pieces.append(Frame([(s, e)], frame.strand, e - s, protein, "up to" if first else "behind" if last else "between"))
    return pieces


def _cut_by_intron(rec, frame, cards: dict) -> bool:
    """A frame that stops inside a known intron, or starts behind one and is open through the splice, is an exon:
    neither its end nor its start is that of the protein."""
    n, strand, seq = len(rec.seq), frame.strand, rec.seq
    if len(segments_of(frame)) > 1:
        return False
    first, last = (frame.start, frame.end - 1) if strand == 1 else (frame.end - 1, frame.start)      # its first and last base, 0-based
    for f in top_parts(rec):
        if cards.get(slug_of(f), {}).get("genbank_type") != "intron" or f.location.strand != strand:
            continue
        s, e = bounds(f, n)
        if s > e:
            continue
        before = (s - 1 - first) if strand == 1 else (first - e + 1)        # bases of the frame ahead of the intron
        if s - 1 <= last < e and not s - 1 <= first < e and before >= 90:
            return True
        behind = (first - e) if strand == 1 else (s - 2 - first)            # bases between the intron and the frame
        if 0 <= behind <= 1500 and s > 300 and e + 300 < n:
            # with the intron out, the frame goes on 100 codons further up
            if strand == 1:
                joined = seq[s - 301:s - 1] + seq[e:first]
            else:
                joined = seq[e:e + 300].reverse_complement() + seq[first + 1:s - 1].reverse_complement()
            if "*" not in _translate(rec, str(joined[len(joined) % 3:])):
                return True
    return False


# ---------------------------------------------------------------- the frames that the map draws

def open_frames(rec, cards: dict, least: int = MIN_ORF_AA, starts=("ATG",), theirs=()) -> list[dict]:
    """The open reading frames (start codon to stop) with ``least`` codons or more that lie in nothing already drawn,
    as the engine picks them (``unexplained_orfs``), each as a row for the page, with its ``location``. A frame the engine
    drew already, as a fusion of known parts and unnamed residues, keeps that feature (``location`` None) and its name.
    ``theirs``: the genes only the visitor's file has. A frame that goes on beyond them is listed too, with them in it (``yours``)."""
    drawn = [f for f in rec.features if f.location is not None and f.type != "source" and "minor" not in f.qualifiers.get("tier", [])]
    fusions = [f for f in drawn if "fusion" in f.qualifiers.get("source", [])]
    explained = [f for f in drawn if f not in fusions]
    found = [(o, _genes_inside(rec, o, theirs, cards)) for o in unexplained_orfs(rec, least, set(starts), explained)]
    if theirs:
        found += _frames_of_their_genes(rec, cards, least, starts, theirs, explained, [o for o, _ in found])
    parts = [f for f in top_parts(rec) if f in drawn and cards.get(slug_of(f), {}).get("coding")]
    return [_row(rec, frame, held, parts, fusions, cards) for frame, held in found]


def _frames_of_their_genes(rec, cards: dict, least: int, starts, theirs, explained: list, found: list) -> list[tuple]:
    """Frames that the engine did not pick and that hold a gene of the visitor's file: the file says which reading frame
    is the gene's, so a longer one on the other strand does not push it out."""
    seen, own = {(o.start, o.end, o.strand) for o in found}, set(map(id, theirs))
    known = [span for f in explained if id(f) not in own for span in spans(f)]
    longest: dict = {}                  # of the frames that end at one stop codon
    for o in detect_orfs(rec, least, set(starts), dedup_alt_starts=False).orfs:       # longest first
        longest.setdefault((o.strand, o.end if o.strand == 1 else o.start), o)
    more = []
    for o in longest.values():
        if (o.start, o.end, o.strand) in seen:
            continue
        covered = {i for s, e in segments_of(o) for x, y in known for i in range(max(s, x), min(e, y))}
        if o.length_aa - len(covered) // 3 >= least and (held := _genes_inside(rec, o, theirs, cards)):
            more.append((o, held))
    return more


def _genes_inside(rec, frame, theirs, cards: dict) -> list:
    """The genes of the visitor's file that lie in the frame, in its reading frame, when none of them is the gene
    of that frame: one with its stop (drawn with or without it) and its start, or a start codon of its own with no known
    protein or tag before it. What the file draws says nothing of the rest of a longer frame. [] when one is its gene."""
    n, segments, inside = len(rec.seq), segments_of(frame), []
    size = sum(e - s for s, e in segments)

    def before(f) -> int:
        """Bases of the frame ahead of a feature."""
        s, e = bounds(f, n)
        return (s - 1 - frame.start) % n if frame.strand == 1 else (frame.end - e) % n

    def has_protein_before(lead: int) -> bool:
        return any(f.location.strand == frame.strand and before(f) % 3 == 0 and before(f) + _size(f) <= lead + 3
                   and lies_in(f, segments) and cards.get(slug_of(f), {}).get("coding") for f in top_parts(rec))

    for f in theirs:
        s, e = bounds(f, n)
        if f.location.strand != frame.strand or (e - s) % n + 1 != _size(f):
            continue                    # another strand, or a gene in pieces
        lead = before(f)
        tail = size - lead - _size(f)
        if lead % 3 or tail < 0:
            continue
        own_start = str(f.extract(rec.seq)[:3]).upper() in STARTS
        if tail in (0, 3) and (lead == 0 or own_start and not has_protein_before(lead)):
            return []
        inside.append(f)
    return inside


def _row(rec, frame, held: list, parts: list, fusions: list, cards: dict) -> dict:
    """A frame as the page lists it. ``held``: the visitor's genes in it; ``parts``: the coding parts on the map."""
    n, strand, segments = len(rec.seq), frame.strand, segments_of(frame)
    places = [SimpleLocation(s, e, strand) for s, e in segments]
    location = places[0] if len(places) == 1 else CompoundLocation(places)
    inside = sorted((f for f in parts if f.location.strand == strand and lies_in(f, segments)
                     and residues_of(f, rec).rstrip("*") in frame.protein_seq),
                    key=lambda f: (bounds(f, n)[0] - frame.start) % n)
    row = {"label": f"ORF ({frame.length_aa:,} codons)", "start": frame.start % n + 1, "end": (frame.end - 1) % n + 1,
           "strand": "-" if strand == -1 else "+", "codons": frame.length_aa, "protein": frame.protein_seq,
           "at": ends_of(frame, n), "location": location, "seq": str(location.extract(rec.seq)), "yours": held,
           "holds": list(dict.fromkeys(_called(f, cards) for f in inside[::strand])),
           "known": known_in(rec, frame.protein_seq, inside)}
    for f in fusions:
        common = sum(max(0, min(e, y) - max(s, x)) for s, e in segments for x, y in spans(f))
        if f.location.strand == strand and common >= 0.8 * sum(e - s for s, e in segments):
            start, end = bounds(f, n)
            row |= {"location": None, "label": _label(f), "start": start, "end": end}
    return row
