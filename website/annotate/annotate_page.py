"""The annotation page's Python side: runs in the visitor's browser (Pyodide,
in a Web Worker) and natively in the tests.

It reads a sequence the visitor pasted or dropped (GenBank, FASTA, SnapGene
.dna or bare bases), annotates it against the catalog with seqmake-annotate,
and returns what
the page shows: the part-view widget's MoleculeInfo, a table of the catalog
parts found, and the annotated record as GenBank text.

Nothing leaves the browser: the catalog and the engine are loaded from the
site, and the sequence is only ever in the worker's memory.
"""
from __future__ import annotations

import copy
import gzip
import io
import json
import pickle
import re

from Bio.Seq import Seq, UndefinedSequenceError
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from seqmake.annotate import annotate_from_library, load_catalog
from seqmake.annotate.anchor import feature_span
from seqmake.annotate.label_format import MAX_INLINE_CHANGES, piece_range
from seqmake.annotate.qualifiers import feature_label, is_minor
from seqmake.annotate.resolve import one_kind, same_element

import insights as I
import stretches
from frames import known_in, open_frames, protein_of
from record import _set_span, bounds, edits, is_piece_of_part, own_label, spans, top_parts, whole_circle

PART_IRI = "https://w3id.org/seqmake/parts/part/"
IUPAC_DNA = set("ACGTURYSWKMBDHVN")
MAX_BP = 200_000

_catalog = None
_seqs: dict = {}
_synonyms: dict[str, list[str]] = {}    # part slug -> its common names
_cards: dict[str, dict] = {}            # part slug -> its facts (annotate.part_card, in plasmidpedia/website)
_stories: dict[str, dict] = {}          # part slug -> its sourced story

FROM_FILE = "from your file"            # the note on a visitor's own feature
ORF_NOTE = "open reading frame found by Plasmidpedia in the sequence, from start codon to stop codon"


def init(parts, cards_json: str = "", stories_json: str = "") -> str:
    """Load the catalog once: ``parts`` is the prepared catalog (its bytes,
    plasmidpedia/website/prepare_catalog.py), or a folder of GenBank files; ``cards_json`` is the bundle's per-part cards
    (names, synonyms), used for the downloaded GenBank. Returns JSON
    {n_parts, engine}."""
    global _catalog, _synonyms, _cards, _stories, _seqs
    if hasattr(parts, "to_py"):         # a JS Uint8Array from the worker
        parts = parts.to_py()
    _catalog = load_catalog(parts) if isinstance(parts, str) else pickle.loads(gzip.decompress(parts))
    # each part's sequence, to say which other parts share a piece
    _seqs = {str(p.permanent_id).rstrip("/").rsplit("/", 1)[-1]:
             (f"{p.dna_seq}|{Seq(p.dna_seq).reverse_complement()}".upper() if p.dna_seq else "",
              p.protein_seq or "") for p in _catalog}
    cards = json.loads(cards_json) if cards_json else {}
    _synonyms = {slug: c.get("synonyms", []) for slug, c in cards.items()}
    _cards = cards
    _stories = {slug: s for s in (json.loads(stories_json) if stories_json else [])
                for slug in s["applies_to"]}
    from importlib.metadata import version
    return json.dumps({"n_parts": len(_catalog), "engine": version("seqmake-annotate")})


def warm_up() -> None:
    """Fill the engine's indexes with a short made-up sequence, so the visitor's
    first annotation is as fast as the next ones."""
    annotate(b"ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTT" * 8, "", True)
    rest()


class InputError(ValueError):
    """The visitor's input cannot be read as one DNA sequence."""


def read_input(data: bytes, filename: str = "") -> tuple[SeqRecord, list[str], bool]:
    """(record, notes, topology_known) from the visitor's bytes.

    GenBank and SnapGene keep their name and topology; FASTA and bare bases get
    the file name (or "sequence") and an unknown topology. The record carries no
    features, so the catalog's annotation is made from the sequence alone; the
    file's own are set aside in ``annotations["own_features"]`` and compared after.
    """
    notes: list[str] = []
    stem = re.sub(r"\.[A-Za-z0-9]+$", "", filename.rsplit("/", 1)[-1])
    name = stem or "sequence"
    if filename.lower().endswith(".dna") or data[:1] == b"\x09":
        from Bio import SeqIO  # only now: it brings every format with it, and most visitors paste bases
        try:
            rec = SeqIO.read(io.BytesIO(data), "snapgene")
        except Exception as e:  # noqa: BLE001 - reported to the visitor
            raise InputError("This does not look like a complete SnapGene file. In SnapGene, "
                             "File > Export as GenBank gives one this page can read.") from e
        return _fresh(rec, name), notes, True
    if data[:2] in (b"\xff\xfe", b"\xfe\xff"):
        try:
            text = data.decode("utf-16")
        except UnicodeDecodeError as e:
            raise InputError("This is not a sequence file this page can read. It takes GenBank, FASTA, "
                             "SnapGene (.dna) and plain text.") from e
        if "\x00" in text[:4000]:
            raise InputError("This is not a sequence file this page can read. It takes GenBank, FASTA, "
                             "SnapGene (.dna) and plain text.")
    else:
        if data[:4] in (b"PK\x03\x04", b"%PDF") or data[:3] == b"ABI" or b"\x00" in data[:4000]:
            raise InputError("This is not a sequence file this page can read. It takes GenBank, FASTA, "
                             "SnapGene (.dna) and plain text.")
        text = data.decode("utf-8", errors="replace").lstrip("﻿")
    stripped = text.lstrip()
    if stripped.startswith("LOCUS"):
        from Bio import SeqIO
        try:
            recs = list(SeqIO.parse(io.StringIO(stripped), "genbank"))
        except Exception as e:  # noqa: BLE001 - reported to the visitor
            why = str(e).split("\n")[0][:90]
            raise InputError(f"This GenBank file could not be read ({why}). Is it cut short?") from e
        if not recs:
            raise InputError("No GenBank record found.")
        if len(recs) > 1:
            notes.append(f"The file holds {len(recs)} records; the first one is annotated.")
        return _fresh(recs[0], stem or recs[0].name or name), notes, True
    if stripped.startswith(">"):
        recs = []
        for entry in re.split(r"(?m)^>", stripped)[1:]:
            title, _, body = entry.partition("\n")
            title = title.strip()
            recs.append(SeqRecord(Seq(re.sub(r"\s", "", body)), id=(title.split() or [""])[0], description=title))
        if len(recs) > 1:
            notes.append(f"The file holds {len(recs)} sequences; the first one is annotated.")
        return _fresh(recs[0], stem or recs[0].id or name), notes, False
    bases = re.sub(r"[\s\d/]", "", text).upper()
    rec = SeqRecord(Seq(bases), id=name, name=name)
    return _fresh(rec, name), notes, False


def _fresh(rec: SeqRecord, name: str) -> SeqRecord:
    try:
        seq = str(rec.seq).upper().replace("U", "T")
    except UndefinedSequenceError as e:
        raise InputError("This GenBank file has no sequence in it (it may be cut short, or "
                         "saved without its bases).") from e
    if not seq:
        raise InputError("The sequence is empty.")
    bad = sorted(set(seq) - IUPAC_DNA)
    if bad:
        if set(seq) <= set("ACDEFGHIKLMNPQRSTVWXY*"):
            raise InputError("This looks like a protein sequence. The page annotates DNA.")
        raise InputError("Not a DNA sequence: unexpected characters "
                         + ", ".join(repr(c) for c in bad[:8]) + ".")
    if len(seq) > MAX_BP:
        raise InputError(f"The sequence is {len(seq):,} bp; this page annotates up to "
                         f"{MAX_BP:,} bp.")
    topo = (rec.annotations.get("topology") or "").lower()
    clean = re.sub(r"[^A-Za-z0-9_.-]", "_", name)[:16] or "sequence"
    out = SeqRecord(Seq(seq), id=clean, name=clean, description=name)
    out.annotations["molecule_type"] = "DNA"
    if topo in ("circular", "linear"):
        out.annotations["topology"] = topo
    out.annotations["said"] = " ".join([str(rec.description), str(rec.annotations.get("comment", "")),
                                        *(str(x.title) for x in rec.annotations.get("references", []))])
    out.annotations["own_features"] = [f for f in rec.features
                                       if f.type != "source" and f.location is not None]
    return out


def is_primer(f) -> bool:
    """A primer drawn in the visitor's file: by its type, or by its name when it was drawn as something else.
    The primer binding site of a retrovirus is a piece of the virus."""
    name = own_label(f)
    if re.search(r"primer[ -]binding|\bPBS\b", name, re.I):
        return False
    return f.type.startswith("primer") or bool(re.search(r"(?<![a-z])primers?(?![a-z])", name, re.I)) and len(f.location) <= 120


def fill_gaps(rec: SeqRecord, unmatched: list) -> list:
    """The visitor's features that say something where the catalog has nothing: those with a name, of 10 bases
    or more, that lie on no known part (up to 5 shared bases, as neighbours often have, do not count). A gene may
    hold one, as a fusion does, if it covers less than half of the gene.
    Two that the engine calls the same element are drawn once. Copies, marked as theirs, to draw on the map."""
    known = bytearray(len(rec.seq))
    for g in rec.features:
        if g.location is not None and _part_slug(g) and not is_minor(g):
            for p in g.location.parts:
                known[int(p.start):int(p.end)] = b"\x01" * (int(p.end) - int(p.start))
    out, n = [], len(rec.seq)
    # many files write a gene twice, as gene and as CDS: the CDS says more
    for f in sorted(unmatched, key=lambda f: f.type == "gene"):
        size = len(f.location)
        if own_label(f) == f.type or size < 10:
            continue
        on_parts = sum(sum(known[int(p.start):int(p.end)]) for p in f.location.parts)
        if 2 * on_parts >= size or (on_parts > 5 and f.type not in ("CDS", "gene")):
            continue
        if any(same_element(spans(f), spans(g), n, one_kind(f.type, g.type)) for g in out):
            continue
        g = copy.deepcopy(f)
        g.qualifiers = {k: [str(x) for x in (v if isinstance(v, list) else [v])]
                        for k, v in f.qualifiers.items()
                        if k not in ("source", "parent", "tier", "translation")}
        g.qualifiers["label"] = [own_label(f)]
        g.qualifiers["note"] = [FROM_FILE, *g.qualifiers.get("note", [])]
        out.append(g)
    return out


def add_open_frames(rec: SeqRecord, asked: dict) -> list[dict]:
    """The open reading frames nothing else explains join the record as CDS; returns their rows for the list.
    ``asked`` is what the visitor chose: ``shown``, ``least`` (codons), ``alt`` (GTG and TTG start one too).
    A frame the engine drew itself, as a fusion, is listed whatever was chosen: it stays on the map."""
    theirs = [f for f in rec.features if _is_own(f) and f.type in ("CDS", "gene")]
    rows = open_frames(rec, _cards, asked["least"], ("ATG", "GTG", "TTG") if asked["alt"] else ("ATG",), theirs) if asked["shown"] else []
    listed = {(r["start"], r["end"], r["strand"]) for r in rows if r["location"] is None}
    rows += [r for r in open_frames(rec, _cards) if r["location"] is None and (r["start"], r["end"], r["strand"]) not in listed]
    for row in rows:
        row["hit"] = hit = _named.get(row["protein"])
        where, within, held = row.pop("location"), None, row.pop("yours")
        row["yours"] = [f.qualifiers["label"][0] for f in held]
        if hit:
            before, behind = hit["start"] - 1, len(row["protein"].rstrip("*")) - hit["end"]
            if max(before, behind) >= 10:       # only a part of the frame is this protein: drawn where it lies
                within = _inside(rec, row, hit)
        if where is None:
            if within:
                rec.features.append(within)
                mark_changes(rec, hit, within, hit["start"] - 1)
                row["marked"] = within.qualifiers["label"][0]
            continue                    # the frame is drawn already
        if hit:
            row["label"] = protein_label(hit)
        if within:
            row["label"] = "-".join([f"[{before} aa]"] * (before > 0) + [row["label"]] + [f"[{behind} aa]"] * (behind > 0))
            within.qualifiers["parent"] = [row["label"]]
            rec.features.append(within)
            mark_changes(rec, hit, within, hit["start"] - 1)
        for f in held:              # the file's genes in it are drawn as pieces of it; the record without frames keeps its own
            g = copy.copy(f)
            g.qualifiers = {**f.qualifiers, "parent": [row["label"]]}
            rec.features[next(i for i, x in enumerate(rec.features) if x is f)] = g
        frame = SeqFeature(where, type="CDS", qualifiers={
            "label": [row["label"]], "note": [protein_note(hit) if hit else ORF_NOTE], **({"db_xref": [f"UniProtKB/Swiss-Prot:{hit['accession']}"]} if hit else {}), "codon_start": ["1"], "translation": [row["protein"]],
            **({} if row["seq"].startswith("ATG") else {"transl_table": ["11"]})})
        rec.features.append(frame)
        if hit and not within:
            mark_changes(rec, hit, frame, 0)
        row["marked"] = within.qualifiers["label"][0] if within else row["label"]
    return rows


def _inside(rec: SeqRecord, row: dict, hit: dict) -> SeqFeature:
    """The stretch of an open reading frame that is the protein found. Counted from where the frame starts: a fusion in it
    may be drawn from further on."""
    n, forward, first = len(rec.seq), row["strand"] in ("+", 1), row["at"][0]
    lo = first - 1 + 3 * (hit["start"] - 1) if forward else first - 3 * hit["end"]
    f = SeqFeature(SimpleLocation(0, 1, 1 if forward else -1), type="CDS", qualifiers={
        "label": [protein_label(hit)], "note": [protein_note(hit)], "db_xref": [f"UniProtKB/Swiss-Prot:{hit['accession']}"], "parent": [row["label"]]})
    _set_span(f, lo, lo + 3 * (hit["end"] - hit["start"] + 1), n)
    return f


def _is_own(f) -> bool:
    return FROM_FILE in f.qualifiers.get("note", [])


def _qualifiers(f) -> dict:
    return {k: [str(x) for x in v] if isinstance(v, list) else [str(v)]
            for k, v in f.qualifiers.items()}


_ORIGINAL = re.compile(r"original_label: (.+)$")


def display_label(f) -> str:
    """The label a reader should see: the engine numbers copies of one element by
    place (loxP_1, loxP_2) and records the name it numbered in the feature's
    note; the table shows that name."""
    for note in f.qualifiers.get("note", []):
        m = _ORIGINAL.search(str(note))
        if m:
            return m.group(1).strip()
    return feature_label(f, f.type)


def _part_slug(f) -> str:
    for x in f.qualifiers.get("db_xref", []):
        if str(x).startswith(PART_IRI):
            return str(x)[len(PART_IRI):]
    return ""


def molecule_info(rec: SeqRecord) -> dict:
    """The part-view widget's MoleculeInfo for an annotated record. Every
    feature carries its full qualifiers (so /tier="minor" reaches the widget's
    "Show minor" toggle); a compound location keeps its segments, and an
    origin-wrapping one on a circular molecule gets start > end."""
    n = len(rec.seq)
    circular = rec.annotations.get("topology") == "circular"
    seq = str(rec.seq)
    feats = []
    # what lies in a hidden piece (its base changes, its sub-features) is hidden with it
    hidden = {str(f.qualifiers["label"][0]) for f in rec.features
              if is_minor(f) and f.qualifiers.get("label") and not _is_own(f)}
    hidden -= {str(f.qualifiers["label"][0]) for f in rec.features
               if not is_minor(f) and f.qualifiers.get("label") and not _is_own(f)}
    for f in rec.features:
        if f.type == "source" or f.location is None:
            continue
        quals = _qualifiers(f)
        common = [s for s in _synonyms.get(_part_slug(f), [])
                  if s not in quals.get("synonym", []) and s != display_label(f)]
        if common:      # display only: the widget's hover card lists /synonym
            quals["synonym"] = quals.get("synonym", []) + common
        feat = {"type": f.type, "strand": -1 if f.location.strand == -1 else 1,
                "label": feature_label(f, f.type), "qualifiers": quals}
        if isinstance(f.location, CompoundLocation) and whole_circle(f, n):
            feat["start"], feat["end"] = 0, n
        elif isinstance(f.location, CompoundLocation):
            feat["segments"] = [[int(p.start), int(p.end)] for p in f.location.parts]
            feat["start"], feat["end"] = feature_span(f, n, circular).clockwise_bounds()
        else:
            feat["start"], feat["end"] = int(f.location.start), int(f.location.end)
        parent = (f.qualifiers.get("parent") or [None])[0]
        if parent in hidden:
            quals["tier"] = ["minor"]
        if parent:
            feat["parent"] = parent
        feats.append(feat)
    return {
        "name": rec.name, "kind": "dna",
        "topology": "circular" if circular else "linear",
        "watson": seq, "crick": str(rec.seq.reverse_complement()), "ovhg": 0,
        "length_bp": n, "strand_state": "double", "features": feats,
    }


def unlike(f, rec, dna: str) -> str:
    """In a few words, how a DNA part drawn under its plain name differs from the catalog's: every base counts
    for somebody who orders a primer, though most such differences change nothing."""
    label = display_label(f)
    if not dna or f.location is None or f.location.strand not in (1, -1) or re.search(r"\(\d+-\d+\)|\[|\(\d+ changes\)", label):
        return ""
    here = str(f.extract(rec.seq)).upper()
    if here == dna or set(here + dna) - set("ACGT"):
        return ""
    n, k = len(dna), len(here)
    if (at := dna.find(here)) >= 0:
        return f"its bases {at + 1:,}\u2013{at + k:,} of {n:,}"
    off = [f"{a.lower()}{i}{b.lower()}" for i, (a, b) in enumerate(zip(dna, here), 1) if a != b] if k == n else []
    if 0 < len(off) <= 3 and edits(here, dna) == len(off):      # one base put in moves those behind it
        return ", ".join(off)
    size = "" if k == n else f"{k:,} bases, {n:,} in the catalog"
    if n > 3000 or abs(n - k) > 0.05 * n or (apart := edits(here, dna)) > 0.15 * n:
        return size or "not the same to the base"
    return f"{size}; {apart} differences" if size else f"{apart} differences"


def left_of_part(label: str, c: dict) -> dict | None:
    """What a shortened copy keeps of its part: the share of its length, and the first and last base, or the
    first and last whole residue of a protein. The label of the engine counts bases in both."""
    span, bp = piece_range(label), int(c.get("bp") or 0)
    if not span or not 1 <= span[0] <= span[1] <= bp:
        return None
    a, b, of, unit = *span, bp, "bases"
    size = len(_seqs.get(c.get("slug") or "", ("", ""))[1].rstrip("*")) if c.get("coding") else 0
    if size and 3 * size <= bp:
        x, y = (a + 1) // 3 + 1, min(b // 3, size)
        if x <= y:
            a, b, of, unit = x, y, size, "residues"
    # rounded down: a part that lacks one base is not all there
    return {"percent": max(1, min(99, 100 * (span[1] - span[0] + 1) // bp)), "from": a, "to": b, "of": of, "unit": unit}


def parts_table(rec: SeqRecord) -> list[dict]:
    """One row per catalog part found (features carrying a part IRI), in order
    along the sequence; 1-based inclusive coordinates as people read them."""
    rows = []
    for f in rec.features:
        slug = _part_slug(f)
        if not slug or f.location is None:
            continue
        s, e = int(f.location.start), int(f.location.end)
        if whole_circle(f, len(rec.seq)):
            s, e = 0, len(rec.seq)
        elif isinstance(f.location, CompoundLocation):
            s, e = feature_span(f, len(rec.seq),
                                rec.annotations.get("topology") == "circular").clockwise_bounds()
        rows.append({"label": display_label(f), "type": f.type, "slug": slug,
                     "start": s + 1, "end": e, "strand": "-" if f.location.strand == -1 else "+",
                     "minor": is_minor(f), "piece": is_piece_of_part(f, _cards),
                     "left": left_of_part(display_label(f), {**_cards.get(slug, {}), "slug": slug}),
                     "unlike": unlike(f, rec, _seqs.get(slug, ("", ""))[0].partition("|")[0].upper())})
    rows.sort(key=lambda r: (r["start"], -r["end"]))
    return rows


# An enzyme with more sites than this is not passed to the viewer. It could
# only ever be drawn by picking it by name, and the enzymes that cut DNA only
# when modified (AbaSI, MspJI, FspEI: one site every 2-16 bp) would make most
# of the payload, about 2 MB for a 10 kb plasmid instead of 0.5 MB.
MAX_SITES_PER_ENZYME = 100


def restriction_sites(rec: SeqRecord) -> list[dict]:
    """The NEB enzymes' sites from the engine's own scan, less the enzymes with more than
    MAX_SITES_PER_ENZYME sites. The shape is the part-view widget's
    restrictionSites option: 0-based recognition spans, the cuts, and n_cuts,
    the enzyme's number of sites (the widget opens on the enzymes with one)."""
    from dataclasses import asdict

    from seqmake.annotate.restriction_scan import get_neb_enzymes, scan_restriction_sites
    topology = "circular" if rec.annotations.get("topology") == "circular" else "linear"
    hits = scan_restriction_sites(str(rec.seq).upper(), get_neb_enzymes(), topology)
    return [asdict(h) for h in hits if h.n_cuts <= MAX_SITES_PER_ENZYME]


_BOOKKEEPING = ("source", "library_tier", "part_status", "partial_match", "truncated",
                "truncated_original_type", "tier")


def piece_note(f) -> str:
    """What the file says of a piece of a part, for a reader who has only the file."""
    slug = _part_slug(f)
    card = _cards.get(slug, {})
    whole, name = card.get("bp") or 0, card.get("name", slug)
    span = re.search(r"\((\d+)-(\d+)\)", display_label(f))
    where = f": positions {span[1]}-{span[2]}" + (f" of {whole}" if whole >= int(span[2]) else "") if span else ""
    return f"Fragment of {name}{where}. Not the whole part."


def for_download(rec: SeqRecord) -> SeqRecord:
    """The annotated record as the visitor downloads it: each catalog part
    also carries its common names (/synonym), so a file opened elsewhere says
    "T7 promoter" next to PT7. Only in the download: on the engine's own
    features /synonym means a feature's former names, which it merges on. The
    engine's own bookkeeping is left out: it means nothing outside it. A whole,
    unchanged part says in a note what it is. A piece of a part says that it is
    one, and carries none of the names of the whole."""
    import copy
    out = copy.deepcopy(rec)
    out.annotations.pop("own_features", None)
    out.annotations.pop("said", None)
    for f in out.features:
        if f.qualifiers.get("library_tier") or f.qualifiers.get("source"):
            for k in _BOOKKEEPING:
                f.qualifiers.pop(k, None)
            notes = [n for n in map(str, f.qualifiers.get("note", [])) if "by seqmake" not in n]
            f.qualifiers["note"] = [n for n in notes if not n.startswith("demoted from")]
            if not f.qualifiers["note"]:
                del f.qualifiers["note"]
        if is_piece_of_part(f, _cards):
            # the other names of the whole gene would make a leftover piece of it read as a working one
            f.qualifiers.pop("synonym", None)
            f.qualifiers["note"] = [piece_note(f), *map(str, f.qualifiers.get("note", []))]
            continue
        card = _cards.get(_part_slug(f), {})
        if card.get("about") and display_label(f) == card.get("name") and not is_minor(f):
            # what the part is, in one sentence; not on a changed part, of which it may not hold
            f.qualifiers["note"] = [card["about"], *(n for n in map(str, f.qualifiers.get("note", [])) if n != card["about"])]
        syn = _synonyms.get(_part_slug(f), [])
        if not syn:
            continue
        have = {display_label(f), *map(str, f.qualifiers.get("label", [])),
                *map(str, f.qualifiers.get("synonym", []))}
        add = [s for s in syn if s not in have]
        if add:
            f.qualifiers["synonym"] = [*map(str, f.qualifiers.get("synonym", [])), *add]
    return out


def whole_addresses(genbank: str) -> str:
    """The file with each part's address on one line. The writer cuts a word that is too
    long for its line, and a program that reads the file puts a space at the cut."""
    return re.sub(rf'(/db_xref="{re.escape(PART_IRI)}[^"\s]*)\n {{21}}([^"\s]*")', r"\1\2", genbank)


ORFS = {"shown": True, "least": 150, "alt": False}      # until the visitor chooses
_last: tuple | None = None              # the annotated record without its open frames, its unexplained stretches, and the file's features on it
_shown = None                           # that record with the open reading frames asked for


def file_genes(rec: SeqRecord) -> list[dict]:
    """The proteins of the genes drawn from the visitor's file, to look for in Swiss-Prot when asked, and what was found."""
    out = []
    for f in filter(_is_own, rec.features):
        if protein := protein_of(rec, f):
            inside = [g for g in top_parts(rec) if _cards.get(_part_slug(g), {}).get("coding") and g.location.strand == f.location.strand
                      and all(any(a <= s and e <= b for a, b in spans(f)) for s, e in spans(g))]
            a, b = bounds(f, len(rec.seq))
            out.append({"label": f.qualifiers["label"][0], "start": a, "end": b, "protein": protein,
                        "known": [k for k in known_in(rec, protein, inside) if k[0] >= 0], "hit": (hit := _named.get(protein)),
                        "marked": f.qualifiers["label"][0]})
            if hit:
                mark_changes(rec, hit, f, 0)
    return out


def with_frames(asked: dict | None = None) -> dict:
    """What depends on the open reading frames asked for, of the record annotated last. ``file`` false in ``asked``: without
    the features only the visitor's file has."""
    global _shown
    bare, left, yours = _last
    rec = copy.copy(bare)
    use = (asked or {}).get("file", True)
    rec.features = [f for f in bare.features if use or not _is_own(f)]
    yours = yours if use else []
    genes = file_genes(rec)
    frames = add_open_frames(rec, {**ORFS, **(asked or {})})
    _shown = rec
    return {"molecule": molecule_info(rec), "orfs": frames, "genes": genes, "beside": stretches.beside_frames(rec, left, frames + stretches.lying_in(yours, left, len(rec.seq)))}


def rest() -> str:
    """What the page can show a moment after the map, of the record shown last, as
    JSON: its restriction sites and its GenBank file."""
    from Bio import SeqIO
    out = io.StringIO()
    SeqIO.write(for_download(_shown), out, "genbank")
    return json.dumps({"restriction_sites": restriction_sites(_shown), "genbank": whole_addresses(out.getvalue())})


# ---------------------------------------------------------------- the protein of an open reading frame, when asked for
MAX_MARKS = 12                        # changes listed in a card and marked on the map
_named: dict[str, dict] = {}          # protein -> what it is like most ({}: nothing in the set)
_prints = None
_COMMON = {"Homo sapiens": "human", "Mus musculus": "mouse", "Rattus norvegicus": "rat"}


def protein_label(hit: dict) -> str:
    """Gene and organism, with every change as in the name of a part; how alike it is when they are many."""
    changes = [change_name(c) for c in hit["changes"]]
    told = f" [{', '.join(changes)}]" if 0 < len(changes) <= MAX_INLINE_CHANGES else ""
    alike = f", {int(hit['identity'] * 1000) / 10:g}% identical" if len(changes) > MAX_INLINE_CHANGES else ""
    return f"{hit['gene'] or hit['name']}{told} ({_COMMON.get(hit['organism'], hit['organism'].split(' (')[0])}{alike})"


def change_name(change: dict) -> str:
    """A change as the map names those of a part: A10G, 32insA, Δ5-8. Counted from the start of the protein in Swiss-Prot."""
    at = change["at"]
    if change["kind"] == "change":
        return f"{change['from']}{at}{change['to']}"
    if change["kind"] == "missing":
        return f"Δ{at}" + (f"-{change['to']}" if change["to"] > at else "")
    return f"{at}ins{change['residues'] if len(change['residues']) <= 5 else str(len(change['residues'])) + 'aa'}"


def mark_changes(rec: SeqRecord, hit: dict, feature: SeqFeature, first: int) -> None:
    """Where a protein differs from the one in Swiss-Prot, as marks inside the ``feature`` it is drawn as. ``first`` is the
    residue of the protein the feature starts with, from 0. A protein with more changes than a card lists gets none."""
    n, (start, end), strand = len(rec.seq), bounds(feature, len(rec.seq)), feature.location.strand
    if len(hit["changes"]) > MAX_MARKS or (end - start) % n + 1 != len(feature.location):       # a gene in pieces
        return
    for c in hit["changes"]:
        # what is missing is marked on the residue before the gap
        at, size = c["frame_at"] - 1 - first, len(c.get("residues", "-"))
        mark = SeqFeature(SimpleLocation(0, 1, strand), type="protein_domain" if c["kind"] == "extra" else "misc_feature", qualifiers={
            "label": [change_name(c)], "note": [f"Differs from UniProt {hit['accession']}"], "parent": [feature.qualifiers["label"][0]]})
        lo = start - 1 + 3 * at if strand == 1 else end - 3 * (at + size)
        _set_span(mark, lo, lo + 3 * size, n)
        rec.features.append(mark)


def protein_note(hit: dict) -> str:
    return (f"Closest protein in Swiss-Prot: {hit['name']}, {hit['organism']} ({hit['accession']}). {hit['same']} of {hit['aligned']} aligned residues "
            f"identical, over residues {hit['from']}-{hit['to']} of {hit['length']}.")


def load_proteins(data) -> None:
    global _prints
    import proteins
    _prints = proteins.Fingerprints(bytes(data.to_py() if hasattr(data, "to_py") else data))


def protein_bundles(protein: str, known: str) -> str:
    """The files that hold the likely matches of this protein, as JSON numbers. ``known``: the spans of parts in it."""
    return json.dumps(_prints.bundles(_prints.leads(protein, json.loads(known))))


def name_protein(protein: str, known: str, bundles, asked: str) -> str:
    """Compare the protein with those of the ``bundles`` (file contents); the frames again, with what was found."""
    import proteins
    read = [p for b in bundles for p in proteins.read_bundle(bytes(b.to_py() if hasattr(b, "to_py") else b))]
    _named[protein] = (proteins.confirm(protein, json.loads(known), read) if read else None) or {}
    return frames(asked)


def frames(asked: str) -> str:
    """The visitor changed what open reading frames to show."""
    return json.dumps(with_frames(json.loads(asked)))


def annotate(data: bytes, filename: str = "", circular: bool = True, orfs: str = "") -> str:
    """Annotate the visitor's input; returns JSON for the page. ``circular``
    applies when the input does not say (FASTA, bare bases)."""
    global _last
    if hasattr(data, "to_py"):          # a JS Uint8Array from the worker
        data = data.to_py()
    try:
        rec, notes, topo_known = read_input(bytes(data), filename)
    except InputError as e:
        return json.dumps({"error": str(e)})
    if not topo_known or "topology" not in rec.annotations:
        rec.annotations["topology"] = "circular" if circular else "linear"
    if _catalog is None:
        return json.dumps({"error": "The catalog is not loaded yet."})
    own = rec.annotations.pop("own_features", [])
    n_primers = sum(map(is_primer, own))
    own = [f for f in own if not is_primer(f)]
    annotate_from_library(rec, _catalog)
    found = I.insights(rec, own, _cards, _stories, _seqs)
    rows = parts_table(rec)
    # a part a finding tells the differences of has them in the table in the same words
    told = {(x["slug"], x["start"], x["end"]): x["title"] for x in found["findings"] if x["kind"] == "difference" and x.get("slug")}
    for row in rows:
        m = re.search(r" with (\d+ (?:difference|base change)s?(?:, without .*)?)$", told.get((row["slug"], row["start"], row["end"]), ""))
        if m and re.search(r"\d differences$", row["unlike"]):
            row["unlike"] = m[1]
    rec.features += found.pop("guides")
    theirs = fill_gaps(rec, found.pop("unmatched"))
    rec.features += theirs
    drawn = {(own_label(f), *bounds(f, len(rec.seq))) for f in theirs}
    yours = (found["map_check"] or {}).get("only_yours", [])
    for x in yours:
        x["drawn"] = (x["yours"], x["start"], x["end"]) in drawn
    _last = rec, found["unexplained"], [x for x in yours if x["drawn"]]
    return json.dumps({
        "name": rec.description or rec.name, "length": len(rec.seq),
        "topology": rec.annotations["topology"], "notes": notes,
        **with_frames(json.loads(orfs or "{}")), "parts": rows, "insights": found,
        "n_primers": n_primers,
    })
