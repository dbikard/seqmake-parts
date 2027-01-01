"""The public records a sequence comes from, as a part names them (``GenBank:J01749``), and how to fetch one.

``fetch`` gives the bases or residues of a record, or only those between two positions, and keeps them in ``.source-cache``.
"""
from __future__ import annotations

import json
import os
import time
from io import StringIO

from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.model.source import is_protein_record
from plasmidpedia.paths import ROOT
from plasmidpedia.sources.web import http_headers, ncbi_params

CACHE = ROOT / ".source-cache"          # git-ignored; a polite local record store
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
FETCHED = ("GenBank", "NCBI", "PDB", "UniProt", "UniParc", "Addgene", "iGEM")


def _get(url: str, params: dict | None = None) -> str:
    import requests
    for attempt in range(4):
        try:
            r = requests.get(url, params=params, headers=http_headers(), timeout=120)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r.text
        except requests.HTTPError:
            return ""
        except requests.RequestException:
            time.sleep(2 ** attempt)
    return ""


def _fasta(text: str) -> str:
    return "".join(text.splitlines()[1:]) if text.startswith(">") else ""


def _ncbi(db: str, number: str, start: int | None, end: int | None) -> str:
    span = {k: v for k, v in (("seq_start", start), ("seq_stop", end)) if v}
    return _fasta(_get(EUTILS, ncbi_params({"db": db, "id": number, "rettype": "fasta", "retmode": "text", **span})))


def _addgene(number: str) -> str:
    """Through the Developers API (plasmidpedia/sources/addgene.py); empty without an ADDGENE_TOKEN or on any error there."""
    from Bio import SeqIO

    from plasmidpedia.sources import addgene
    token = os.environ.get("ADDGENE_TOKEN", "").strip()
    try:
        return str(SeqIO.read(StringIO(addgene.fetch_genbank(int(number), token)[2]), "genbank").seq) if token else ""
    except SystemExit:
        return ""


def _igem(number: str) -> str:
    try:
        return json.loads(_get(f"https://api.registry.igem.org/v1/parts/slugs/{number.lower().replace('_', '-')}")).get("sequence") or ""
    except json.JSONDecodeError:
        return ""


def _whole_or_span(db: str, number: str, start: int | None, end: int | None) -> tuple[str, bool]:
    """(sequence, whether it is only the span asked for)."""
    if db in ("GenBank", "NCBI"):
        return _ncbi("protein" if is_protein_record(f"{db}:{number}") else "nuccore", number, start, end), True
    if db == "PDB":                     # a chain of a protein, or else of RNA or DNA
        return _ncbi("protein", number, start, end) or _ncbi("nuccore", number, start, end), True
    if db in ("UniProt", "UniParc"):
        return _fasta(_get(f"https://rest.uniprot.org/{'uniprotkb' if db == 'UniProt' else 'uniparc'}/{number}.fasta")), False
    return (_addgene(number) if db == "Addgene" else _igem(number) if db == "iGEM" else ""), False


def fetch(record: str, start: int | None = None, end: int | None = None) -> str:
    """The sequence of a record, in capitals, or its letters ``start`` to ``end`` (counted from 1, both included; from
    ``start`` on without ``end``). Empty if it cannot be fetched."""
    db, _, number = record.partition(":")
    CACHE.mkdir(exist_ok=True)
    whole = CACHE / f"{db}-{number}.txt"
    piece = CACHE / f"{db}-{number}-{start or 1}-{end or 'end'}.txt"
    for f, cut in ((whole, True), (piece, False)):
        if f.exists():
            seq = f.read_text(encoding="utf-8")
            return seq[(start or 1) - 1:end] if cut else seq
    seq, only_span = _whole_or_span(db, number, start, end)
    seq = seq.strip().upper()
    if seq:
        (piece if only_span and (start or end) else whole).write_text(seq, encoding="utf-8")
    return seq if only_span else seq[(start or 1) - 1:end]


def stretch(r: dict) -> str:
    """What a record holds at the positions a part gives, on the strand it gives; all of it without positions."""
    start, end = r.get("start"), r.get("end")
    if start and end and start > end:               # over base 1 of a circular record
        seq = fetch(r["record"], start) + fetch(r["record"], 1, end)
    else:
        seq = fetch(r["record"], start, end)
    return reverse_complement(seq) if r.get("strand") == -1 else seq
