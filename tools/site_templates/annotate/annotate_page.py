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

import io
import json
import re

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation
from Bio.SeqRecord import SeqRecord

from seqmake.annotate import annotate_from_library, load_catalog
from seqmake.annotate.anchor import feature_span
from seqmake.annotate.qualifiers import feature_label, is_minor

PART_IRI = "https://w3id.org/seqmake/parts/part/"
IUPAC_DNA = set("ACGTURYSWKMBDHVN")
MAX_BP = 200_000

_catalog = None
_synonyms: dict[str, list[str]] = {}    # part slug -> its common names


def init(catalog_dir: str, cards_json: str = "") -> str:
    """Load the catalog once; ``cards_json`` is the bundle's per-part cards
    (names, synonyms), used for the downloaded GenBank. Returns JSON
    {n_parts, engine}."""
    global _catalog, _synonyms
    _catalog = load_catalog(catalog_dir)
    cards = json.loads(cards_json) if cards_json else {}
    _synonyms = {slug: c.get("synonyms", []) for slug, c in cards.items()}
    from importlib.metadata import version
    return json.dumps({"n_parts": len(_catalog), "engine": version("seqmake-annotate")})


class InputError(ValueError):
    """The visitor's input cannot be read as one DNA sequence."""


def read_input(data: bytes, filename: str = "") -> tuple[SeqRecord, list[str], bool]:
    """(record, notes, topology_known) from the visitor's bytes.

    GenBank and SnapGene keep their name and topology; FASTA and bare bases get
    the file name (or "sequence") and an unknown topology. Only the sequence is
    used: features already in the file are not kept, so the result is the
    catalog's annotation alone.
    """
    notes: list[str] = []
    stem = re.sub(r"\.[A-Za-z0-9]+$", "", filename.rsplit("/", 1)[-1])
    name = stem or "sequence"
    if filename.lower().endswith(".dna") or data[:1] == b"\x09":
        try:
            rec = SeqIO.read(io.BytesIO(data), "snapgene")
        except Exception as e:  # noqa: BLE001 - reported to the visitor
            raise InputError(f"Could not read this SnapGene file: {e}") from e
        return _fresh(rec, name, notes), notes, True
    text = data.decode("utf-8", errors="replace").lstrip("﻿")
    stripped = text.lstrip()
    if stripped.startswith("LOCUS"):
        recs = list(SeqIO.parse(io.StringIO(stripped), "genbank"))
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
    seq = str(rec.seq).upper().replace("U", "T")
    if not seq:
        raise InputError("The sequence is empty.")
    bad = sorted(set(seq) - IUPAC_DNA)
    if bad:
        raise InputError("Not a DNA sequence: unexpected characters "
                         + ", ".join(repr(c) for c in bad[:8]) + ".")
    if len(seq) > MAX_BP:
        raise InputError(f"The sequence is {len(seq):,} bp; this page annotates up to "
                         f"{MAX_BP:,} bp.")
    if rec.features:
        notes.append(f"The file's own {len(rec.features)} features are not used: the "
                     "result is the catalog's annotation alone.")
    topo = (rec.annotations.get("topology") or "").lower()
    clean = re.sub(r"[^A-Za-z0-9_.-]", "_", name)[:16] or "sequence"
    out = SeqRecord(Seq(seq), id=clean, name=clean, description=name)
    out.annotations["molecule_type"] = "DNA"
    if topo in ("circular", "linear"):
        out.annotations["topology"] = topo
    return out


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
        if isinstance(f.location, CompoundLocation):
            feat["segments"] = [[int(p.start), int(p.end)] for p in f.location.parts]
            feat["start"], feat["end"] = feature_span(f, n, circular).clockwise_bounds()
        else:
            feat["start"], feat["end"] = int(f.location.start), int(f.location.end)
        parent = (f.qualifiers.get("parent") or [None])[0]
        if parent:
            feat["parent"] = parent
        feats.append(feat)
    return {
        "name": rec.name, "kind": "dna",
        "topology": "circular" if circular else "linear",
        "watson": seq, "crick": str(rec.seq.reverse_complement()), "ovhg": 0,
        "length_bp": n, "strand_state": "double", "features": feats,
    }


def parts_table(rec: SeqRecord) -> list[dict]:
    """One row per catalog part found (features carrying a part IRI), in order
    along the sequence; 1-based inclusive coordinates as people read them."""
    rows = []
    for f in rec.features:
        slug = _part_slug(f)
        if not slug or f.location is None:
            continue
        s, e = int(f.location.start), int(f.location.end)
        if isinstance(f.location, CompoundLocation):
            s, e = feature_span(f, len(rec.seq),
                                rec.annotations.get("topology") == "circular").clockwise_bounds()
        rows.append({"label": display_label(f), "type": f.type, "slug": slug,
                     "start": s + 1, "end": e, "strand": "-" if f.location.strand == -1 else "+",
                     "minor": is_minor(f)})
    rows.sort(key=lambda r: (r["start"], -r["end"]))
    return rows


_IUPAC_RE = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]",
             "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
             "V": "[ACG]", "N": "[ACGT]"}
_ENZYMES = None


def _neb_enzymes():
    """The enzymes NEB supplies (seqmake's set for the page) whose site can
    place a cut, compiled once."""
    global _ENZYMES
    if _ENZYMES is None:
        from Bio.Restriction import AllEnzymes
        _ENZYMES = []
        for e in sorted((e for e in AllEnzymes if "N" in e.suppl), key=str):
            site = str(e.site)
            # leave out sites too degenerate to place a cut: the modification-
            # dependent enzymes (MspJI CNNR, FspEI CC, AbaSI C, LpnPI CCDG) and
            # CviKI-1 (RGCY, a site every ~64 bp); a two-fold base counts half
            if sum(c in "ACGT" for c in site) + 0.5 * sum(c in "RYSWKM" for c in site) < 4:
                continue
            fwd = re.compile("(?=(" + "".join(_IUPAC_RE[c] for c in site) + "))")
            rc = str(Seq(site).reverse_complement())
            rev = None if rc == site else re.compile(
                "(?=(" + "".join(_IUPAC_RE[c] for c in rc) + "))")
            _ENZYMES.append((e, site, fwd, rev))
    return _ENZYMES


def restriction_sites(rec: SeqRecord) -> list[dict]:
    """Every site of every NEB enzyme in the record, in the shape the part-view
    widget takes (its restrictionSites option): 0-based half-open recognition
    spans (end < start across the origin), each cut as the index of the base
    just after it, and n_cuts the enzyme's number of sites in the record (the
    widget opens on the enzymes with one). On a linear record a site whose
    cut falls outside the sequence is left out."""
    seq = str(rec.seq).upper()
    n = len(seq)
    circular = rec.annotations.get("topology") == "circular"
    out = []
    for e, site, fwd, rev in _neb_enzymes():
        L = len(site)
        hay = seq + seq[:L - 1] if circular else seq
        hits = [(m.start(), 1) for m in fwd.finditer(hay) if m.start() < n]
        if rev is not None:
            hits += [(m.start(), -1) for m in rev.finditer(hay) if m.start() < n]
        sites = []
        for s, strand in hits:
            if strand == 1:
                cw, cc = s + e.fst5, s + e.fst5 - e.ovhg
            else:
                cw, cc = s + L - (e.fst5 - e.ovhg), s + L - e.fst5
            if not circular and not (0 < cw < n and 0 < cc < n):
                continue
            sites.append({
                "enzyme": str(e), "recognition_start": s,
                "recognition_end": (s + L) % n if circular else s + L,
                "recognition_seq": site, "strand": strand,
                "cut_watson": cw % n if circular else cw, "cut_crick": cc % n if circular else cc,
                "overhang_type": "5prime" if e.is_5overhang() else "3prime" if e.is_3overhang() else "blunt",
            })
        for d in sites:
            d["n_cuts"] = len(sites)
        out += sites
    out.sort(key=lambda d: (d["recognition_start"], d["enzyme"]))
    return out


def for_download(rec: SeqRecord) -> SeqRecord:
    """The annotated record as the visitor downloads it: each catalog part
    also carries its common names (/synonym), so a file opened elsewhere says
    "T7 promoter" next to PT7. Only in the download: on the engine's own
    features /synonym means a feature's former names, which it merges on."""
    import copy
    out = copy.deepcopy(rec)
    for f in out.features:
        syn = _synonyms.get(_part_slug(f), [])
        if not syn:
            continue
        have = {display_label(f), *map(str, f.qualifiers.get("label", [])),
                *map(str, f.qualifiers.get("synonym", []))}
        add = [s for s in syn if s not in have]
        if add:
            f.qualifiers["synonym"] = [*map(str, f.qualifiers.get("synonym", [])), *add]
    return out


def annotate(data: bytes, filename: str = "", circular: bool = True) -> str:
    """Annotate the visitor's input; returns JSON for the page. ``circular``
    applies when the input does not say (FASTA, bare bases)."""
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
    annotate_from_library(rec, _catalog)
    out = io.StringIO()
    SeqIO.write(for_download(rec), out, "genbank")
    rows = parts_table(rec)
    return json.dumps({
        "name": rec.description or rec.name, "length": len(rec.seq),
        "topology": rec.annotations["topology"], "notes": notes,
        "molecule": molecule_info(rec), "parts": rows,
        "n_features": sum(f.type != "source" for f in rec.features),
        "n_minor": sum(is_minor(f) for f in rec.features),
        "restriction_sites": restriction_sites(rec),
        "genbank": out.getvalue(),
    })
