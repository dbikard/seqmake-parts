"""The annotation page's Python side: runs in the visitor's browser (Pyodide,
in a Web Worker) and natively in the tests.

It reads a sequence the visitor pasted or dropped (GenBank, FASTA, SnapGene
.dna or bare bases), annotates it against the catalog with seqmake-annotate
(the same engine seqmake uses, so the labels are the same), and returns what
the page shows: the part-view widget's MoleculeInfo, a table of the catalog
parts found, and the annotated record as GenBank text.

Nothing leaves the browser: the catalog and the engine are loaded from the
site, and the sequence is only ever in the worker's memory.
"""
from __future__ import annotations

import copy
import io
import json
import re

from Bio import SeqIO
from Bio.Seq import Seq, UndefinedSequenceError
from Bio.SeqFeature import CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from seqmake.annotate import annotate_from_library, load_catalog
from seqmake.annotate import auto_annotate as engine
from seqmake.annotate.anchor import feature_span
from seqmake.annotate.qualifiers import feature_label, is_minor

import insights as I
import stretches
from record import _overlap, bounds, edits, is_piece_of_part, own_label, whole_circle

PART_IRI = "https://w3id.org/seqmake/parts/part/"
IUPAC_DNA = set("ACGTURYSWKMBDHVN")
MAX_BP = 200_000

_catalog = None
_seqs: dict = {}
_synonyms: dict[str, list[str]] = {}    # part slug -> its common names
_cards: dict[str, dict] = {}            # part slug -> its facts (build_site.part_card)
_stories: dict[str, dict] = {}          # part slug -> its sourced story

FROM_FILE = "from your file"            # the note on a visitor's own feature
ORF_NOTE = "open reading frame found by Plasmidpedia in the sequence, from start codon to stop codon"


def init(catalog_dir: str, cards_json: str = "", stories_json: str = "") -> str:
    """Load the catalog once; ``cards_json`` is the bundle's per-part cards
    (names, synonyms), used for the downloaded GenBank. Returns JSON
    {n_parts, engine}."""
    global _catalog, _synonyms, _cards, _stories, _seqs
    _catalog = load_catalog(catalog_dir)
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
        try:
            rec = SeqIO.read(io.BytesIO(data), "snapgene")
        except Exception as e:  # noqa: BLE001 - reported to the visitor
            raise InputError("This does not look like a complete SnapGene file. In SnapGene, "
                             "File > Export as GenBank gives one this page can read.") from e
        return _fresh(rec, name, notes), notes, True
    if data[:4] in (b"PK\x03\x04", b"%PDF") or data[:3] == b"ABI" or b"\x00" in data[:4000]:
        raise InputError("This is not a sequence file this page can read. It takes GenBank, FASTA, "
                         "SnapGene (.dna) and plain text.")
    text = data.decode("utf-8", errors="replace").lstrip("﻿")
    stripped = text.lstrip()
    if stripped.startswith("LOCUS"):
        try:
            recs = list(SeqIO.parse(io.StringIO(stripped), "genbank"))
        except Exception as e:  # noqa: BLE001 - reported to the visitor
            why = str(e).split("\n")[0][:90]
            raise InputError(f"This GenBank file could not be read ({why}). Is it cut short?") from e
        if not recs:
            raise InputError("No GenBank record found.")
        if len(recs) > 1:
            notes.append(f"The file holds {len(recs)} records; the first one is annotated.")
        return _fresh(recs[0], stem or recs[0].name or name, notes), notes, True
    if stripped.startswith(">"):
        recs = list(SeqIO.parse(io.StringIO(stripped), "fasta"))
        if not recs:
            raise InputError("No FASTA record found.")
        if len(recs) > 1:
            notes.append(f"The file holds {len(recs)} sequences; the first one is annotated.")
        return _fresh(recs[0], stem or recs[0].id or name, notes), notes, False
    bases = re.sub(r"[\s\d/]", "", text).upper()
    rec = SeqRecord(Seq(bases), id=name, name=name)
    return _fresh(rec, name, notes), notes, False


def _fresh(rec: SeqRecord, name: str, notes: list[str]) -> SeqRecord:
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


def add_own_features(rec: SeqRecord, unmatched: list) -> None:
    """Keep what the visitor's file says and the catalog does not: their features
    join the record, marked as theirs. Behind the "Show minor" switch go primers, and a
    few codons (a tag, a protease site) inside an element that is not translated, where
    such a short match turns up by chance (a Factor Xa site in WPRE)."""
    import copy
    silent = [g for g in rec.features if g.location is not None and _part_slug(g)
              and g.type not in ("CDS", "gene", "protein_domain", "sig_peptide", "source")]
    seen = set()
    # many files write a gene twice, as gene and as CDS: the CDS says more
    for f in sorted(unmatched, key=lambda f: f.type == "gene"):
        spot = (str(f.location), own_label(f))
        if spot in seen:
            continue
        seen.add(spot)
        g = copy.deepcopy(f)
        g.qualifiers = {k: [str(x) for x in (v if isinstance(v, list) else [v])]
                        for k, v in f.qualifiers.items()
                        if k not in ("source", "parent", "tier", "translation")}
        g.qualifiers["label"] = [own_label(f)]
        g.qualifiers["note"] = [FROM_FILE, *g.qualifiers.get("note", [])]
        if f.type.startswith("primer") or (
                f.type == "CDS" and len(f.location) <= 30
                and any(_overlap(f, x) == len(f.location) for x in silent)):
            g.qualifiers["tier"] = ["minor"]
        if own_label(f) == f.type or len(f.location) < 10:        # a mark without a name, or on a few bases, says nothing on a map
            g.qualifiers["tier"] = ["minor"]
        rec.features.append(g)


def add_open_frames(rec: SeqRecord, asked: dict) -> list[dict]:
    """The open reading frames nothing else explains join the record as CDS; returns their rows for the list.
    ``asked`` is what the visitor chose: ``shown``, ``least`` (codons), ``alt`` (GTG and TTG start one too).
    A frame the engine drew itself, as a fusion, is listed whatever was chosen: it stays on the map."""
    rows = stretches.open_frames(rec, _cards, asked["least"], ("ATG", "GTG", "TTG") if asked["alt"] else ("ATG",)) if asked["shown"] else []
    listed = {(r["start"], r["end"], r["strand"]) for r in rows if r["location"] is None}
    rows += [r for r in stretches.open_frames(rec, _cards) if r["location"] is None and (r["start"], r["end"], r["strand"]) not in listed]
    for row in rows:
        if (where := row.pop("location")) is None:
            continue                    # drawn already
        rec.features.append(SeqFeature(where, type="CDS", qualifiers={
            "label": [row["label"]], "note": [ORF_NOTE], "codon_start": ["1"], "translation": [row["protein"]],
            **({} if row["seq"].startswith("ATG") else {"transl_table": ["11"]})}))
    return rows


def _is_own(f) -> bool:
    return FROM_FILE in f.qualifiers.get("note", [])


def _qualifiers(f) -> dict:
    return {k: [str(x) for x in v] if isinstance(v, list) else [str(v)]
            for k, v in f.qualifiers.items()}


_ORIGINAL = re.compile(r"original_label: (.+)$")


def display_label(f) -> str:
    """The label a reader should see: seqmake numbers copies of one element by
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
                     "unlike": unlike(f, rec, _seqs.get(slug, ("", ""))[0].partition("|")[0].upper())})
    rows.sort(key=lambda r: (r["start"], -r["end"]))
    return rows


# An enzyme with more sites than this is not passed to the viewer. It could
# only ever be drawn by picking it by name, and the enzymes that cut DNA only
# when modified (AbaSI, MspJI, FspEI: one site every 2-16 bp) would make most
# of the payload, about 2 MB for a 10 kb plasmid instead of 0.5 MB.
MAX_SITES_PER_ENZYME = 100


def restriction_sites(rec: SeqRecord) -> list[dict]:
    """The NEB enzymes' sites from seqmake's own scan, so the page shows the
    sites the seqmake app shows, less the enzymes with more than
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


def for_download(rec: SeqRecord) -> SeqRecord:
    """The annotated record as the visitor downloads it: each catalog part
    also carries its common names (/synonym), so a file opened elsewhere says
    "T7 promoter" next to PT7. Only in the download: on the engine's own
    features /synonym means a feature's former names, which it merges on. The
    engine's own bookkeeping is left out: it means nothing outside it."""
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
        syn = _synonyms.get(_part_slug(f), [])
        if not syn:
            continue
        have = {display_label(f), *map(str, f.qualifiers.get("label", [])),
                *map(str, f.qualifiers.get("synonym", []))}
        add = [s for s in syn if s not in have]
        if add:
            f.qualifiers["synonym"] = [*map(str, f.qualifiers.get("synonym", [])), *add]
    return out


def _outranked(rec: SeqRecord) -> set[str]:
    """The slugs of parts drawn only as an inexact copy or piece where another catalog
    part of that size lies whole and exact: the engine can call an exact EGFP "sfGFP
    (7-714)", or PlacUV5 a Plac with changes."""
    drawn: dict[str, list] = {}
    for f in rec.features:
        if slug := _part_slug(f):
            drawn.setdefault(slug, []).append(f)

    def beaten(slug: str, f) -> bool:
        size = len(f.location)
        dna, protein = _seqs.get(slug, ("", ""))
        if protein:
            if f.type != "misc_feature" or size % 3 or size < 300:
                return False
            around = _in_frame(rec, f, 20)
            # inside a fusion a protein often lacks its start codon
            return protein not in around and any(
                len(q) * 3 >= 0.9 * size and (q[1:] if q[0] == "M" else q) in around
                for s, (_, q) in _seqs.items() if q and s != slug)
        if not dna or size < 25 or str(f.extract(rec.seq)).upper() == dna.partition("|")[0]:
            return False
        lo, around = _around(rec, f, 60)
        for s, (q, _) in _seqs.items():
            fwd, _, rev = q.partition("|")
            if s == slug or not 0.9 * size <= len(fwd) <= size + 120:
                continue
            for x in (fwd, rev):
                at = around.find(x)
                if at >= 0 and min(at + len(x), lo + size) - max(at, lo) >= 0.9 * size:
                    return True
        return False

    return {slug for slug, feats in drawn.items() if all(beaten(slug, f) for f in feats)}


def _around(rec: SeqRecord, f, margin: int) -> tuple[int, str]:
    """The bases of a feature with ``margin`` more on each side, and where it starts in them."""
    n = len(rec.seq)
    lo, hi = bounds(f, n)
    lo -= 1
    if hi <= lo:
        hi += n
    if rec.annotations.get("topology") == "circular":
        return margin, "".join(str(rec.seq[i % n]) for i in range(lo - margin, hi + margin)).upper()
    left = min(margin, lo)
    return left, str(rec.seq[lo - left:hi + margin]).upper()


def _in_frame(rec: SeqRecord, f, codons: int) -> str:
    """What a coding feature and ``codons`` more on each side of it encode, in its frame."""
    n = len(rec.seq)
    lo, hi = bounds(f, n)
    lo -= 1
    if hi <= lo:
        hi += n
    if rec.annotations.get("topology") == "circular":
        dna = Seq("".join(str(rec.seq[i % n]) for i in range(lo - 3 * codons, hi + 3 * codons)))
    else:
        dna = rec.seq[lo - 3 * min(codons, lo // 3):hi + 3 * min(codons, (n - hi) // 3)]
    return str((dna.reverse_complement() if f.location.strand == -1 else dna).translate())


def _absent_halves(rec: SeqRecord) -> set[str]:
    """The large pieces of split fluorescent proteins that are not here exactly. A whole
    protein of the same family holds each of them with a few changes, which says nothing."""
    halves = {s: _seqs[s][1].rstrip("*") for s in _seqs if s.endswith("1-10")}
    if not halves:
        return set()
    seq = rec.seq + rec.seq[:3000] if rec.annotations.get("topology") == "circular" else rec.seq
    frames = [str(q[k:len(q) - (len(q) - k) % 3].translate()) for q in (seq, seq.reverse_complement()) for k in range(3)]
    gone = {s for s, q in halves.items() if not any(q[1:] in t for t in frames)}
    # DddA cut at G1397 runs through G1333: nothing is split there
    pair = [_seqs[s][1].rstrip("*") if s in _seqs else "" for s in ("DddA_G1333_N-half", "DddA_G1333_C-half")]
    joined = lambda t: any(sum(x == y for x, y in zip(t[max(0, m.start() - 12):m.start()], pair[0][-12:])) >= 9
                           for m in re.finditer(pair[1][:7], t))
    if all(pair) and any(map(joined, frames)):
        gone |= {"DddA_G1333_N-half", "DddA_G1333_C-half"}
    return gone


def annotate_record(rec: SeqRecord) -> SeqRecord:
    """The record annotated against the catalog; where an inexact copy of one part
    hid another that is there whole, again without the first."""
    # every GFP matches two halves of the permuted one: that is drawn by insights, where the halves are joined
    blank, left_out = copy.deepcopy(rec), _absent_halves(rec) | {"cpEGFP"}
    annotate_from_library(rec, [p for p in _catalog
                                if str(p.permanent_id).rstrip("/").rsplit("/", 1)[-1] not in left_out])
    start = len(left_out)
    while (worse := _outranked(rec)) and len(left_out) < start + 8:
        left_out |= worse
        rec = copy.deepcopy(blank)
        annotate_from_library(rec, [p for p in _catalog
                                    if str(p.permanent_id).rstrip("/").rsplit("/", 1)[-1] not in left_out])
    return rec


ORFS = {"shown": True, "least": 150, "alt": False}      # until the visitor chooses
_last: tuple | None = None              # the annotated record without its open frames, and its unexplained stretches


def with_frames(asked: dict | None = None) -> dict:
    """What depends on the open reading frames asked for, of the record annotated last."""
    bare, left = _last
    rec = copy.copy(bare)
    rec.features = list(bare.features)
    frames = add_open_frames(rec, {**ORFS, **(asked or {})})
    out = io.StringIO()
    SeqIO.write(for_download(rec), out, "genbank")
    return {"molecule": molecule_info(rec), "orfs": frames, "beside": stretches.beside_frames(rec, left, frames), "genbank": out.getvalue()}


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
    rec = annotate_record(rec)
    found = I.insights(rec, own, _cards, _stories, _seqs)
    rows = parts_table(rec)
    # a part a finding tells the differences of has them in the table in the same words
    told = {(x["slug"], x["start"], x["end"]): x["title"] for x in found["findings"] if x["kind"] == "difference" and x.get("slug")}
    for row in rows:
        m = re.search(r" with (\d+ (?:difference|base change)s?(?:, without .*)?)$", told.get((row["slug"], row["start"], row["end"]), ""))
        if m and re.search(r"\d differences$", row["unlike"]):
            row["unlike"] = m[1]
    n_ours = sum(f.type != "source" for f in rec.features)
    rec.features += found.pop("guides")
    add_own_features(rec, found.pop("unmatched"))
    _last = rec, found["unexplained"]
    return json.dumps({
        "name": rec.description or rec.name, "length": len(rec.seq),
        "topology": rec.annotations["topology"], "notes": notes,
        **with_frames(json.loads(orfs or "{}")), "parts": rows, "insights": found,
        "n_features": n_ours, "n_minor": sum(is_minor(f) for f in rec.features),
        "restriction_sites": restriction_sites(rec),
    })
