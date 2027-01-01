"""The public records a part's sequence comes from: how they are cited in a text, and how to fetch one.

``accessions`` and ``stated_strand`` read what ``provenance.sequence_source`` says; ``fetch`` gives the sequence of one
record of GenBank, UniProt, UniParc, the iGEM registry or Addgene, and keeps it in ``.source-cache``.
"""
from __future__ import annotations

import json
import re
import time

from plasmidpedia.paths import ROOT
from plasmidpedia.sources.web import http_headers, ncbi_params

CACHE = ROOT / ".source-cache"          # git-ignored; a polite local record store
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
HEADERS = http_headers()

# Accessions as they appear in a provenance string or a db_xref.
NUC = re.compile(r"\b(?:[A-Z]{1}\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}_\d{6,9}|[A-Z]{4}\d{8}|[A-Z]{6}\d{9})(?:\.\d+)?\b")
PROT = re.compile(r"\b(?:(?:WP|NP|YP|XP|AP)_\d{6,9}|[A-Z]{3}\d{5,7})(?:\.\d+)?\b")
UNIPROT = re.compile(r"\b(?:UniProt:)?([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b")
IGEM = re.compile(r"\bBBa_[A-Za-z0-9]+\b")
# UniParc: EBI's archive of every protein sequence, including patent sequences that
# NCBI and ENA do not serve; anyone can fetch it without a login.
UNIPARC = re.compile(r"\bUPI[0-9A-F]{10}\b")
ADDGENE = re.compile(r"\bAddgene (?:plasmid )?#?(\d{4,7})\b")


def _get(url: str, params: dict | None = None) -> str:
    import requests
    for attempt in range(4):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=120)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r.text
        except requests.RequestException:
            time.sleep(2 ** attempt)
    return ""


def _addgene_seq(pid: str) -> str:
    """One Addgene plasmid's full sequence, through the Developers API
    (plasmidpedia/sources/addgene.py); empty without an ADDGENE_TOKEN or on any API error."""
    import os
    from io import StringIO

    from Bio import SeqIO

    from plasmidpedia.sources import addgene
    token = os.environ.get("ADDGENE_TOKEN", "").strip()
    if not token:
        return ""
    try:
        _, _, gb = addgene.fetch_genbank(int(pid), token)
    except SystemExit:
        return ""
    return str(SeqIO.read(StringIO(gb), "genbank").seq)


def fetch(kind: str, acc: str) -> str:
    """The sequence of one record (cached), as a bare uppercase string."""
    CACHE.mkdir(exist_ok=True)
    f = CACHE / f"{kind}-{acc}.txt"
    if f.exists():
        return f.read_text(encoding="utf-8")
    if kind == "uniprot":
        txt = _get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")
        seq = "".join(txt.splitlines()[1:])
    elif kind == "uniparc":
        txt = _get(f"https://rest.uniprot.org/uniparc/{acc}.fasta")
        seq = "".join(txt.splitlines()[1:])
    elif kind == "addgene":
        seq = _addgene_seq(acc)
    elif kind == "igem":
        txt = _get(f"https://api.registry.igem.org/v1/parts/slugs/"
                   f"{acc.lower().replace('_', '-')}")
        try:
            seq = (json.loads(txt).get("sequence") or "")
        except json.JSONDecodeError:
            seq = ""
    else:
        db = "protein" if kind == "protein" else "nuccore"
        txt = _get(EUTILS, ncbi_params({"db": db, "id": acc, "rettype": "fasta",
                                        "retmode": "text"}))
        seq = "".join(txt.splitlines()[1:])
    seq = seq.strip().upper()
    if seq:
        f.write_text(seq, encoding="utf-8")
    return seq


def accessions(data: dict) -> list[tuple[str, str]]:
    """(kind, accession) pairs cited by a part, in the order to try them."""
    src = str((data.get("provenance") or {}).get("sequence_source") or "")
    xrefs = " ".join(data["features"][0]["qualifiers"].get("db_xref", []))
    text = f"{src} {xrefs}"
    out: list[tuple[str, str]] = []
    for m in ADDGENE.findall(src):
        out.append(("addgene", m))
    for m in IGEM.findall(text):
        out.append(("igem", m))
    for m in UNIPARC.findall(text):
        out.append(("uniparc", m))
    for m in PROT.findall(text):
        out.append(("protein", m))
    for m in UNIPROT.findall(text):
        if ("UniProt:" + m) in text or "UniProt" in text:
            out.append(("uniprot", m))
    for m in NUC.findall(text):
        if not any(m == a for _, a in out):
            out.append(("nuc", m))
    seen, uniq = set(), []
    for k, a in out:
        if (k, a) not in seen:
            seen.add((k, a))
            uniq.append((k, a))
    return uniq


_SAYS_REVERSE = re.compile(r"complement\(|complement(?:ary)? strand|complement of|"
                           r"reverse(?:[- ]complement(?:ed)?)? strand|minus strand|"
                           r"bottom strand|reverse[- ]complement", re.I)
_SAYS_FORWARD = re.compile(r"forward strand|plus strand|top strand|\+ strand", re.I)


def _own_text(rest: str) -> str:
    """The text that belongs to the accession just before ``rest``: up to a
    semicolon, or to the next accession named outside parentheses."""
    depth, out = 0, []
    i = 0
    while i < len(rest):
        c = rest[i]
        if c == "(":
            depth += 1
        elif c == ")":
            depth = max(0, depth - 1)
        elif c == ";" and depth == 0:
            break
        elif depth == 0:
            m = NUC.match(rest, i) or ADDGENE.match(rest, i)
            if m and (i == 0 or not rest[i - 1].isalnum()):
                break
        out.append(c)
        i += 1
    return "".join(out)


def stated_strand(src: str, acc: str) -> str | None:
    """The strand the source text gives for ``acc`` ("forward"/"reverse"), read
    from the text that belongs to each mention of it (up to a semicolon or the
    next accession outside parentheses); None if unstated or contradictory."""
    said = set()
    for m in re.finditer(re.escape(acc), src):
        seg = _own_text(src[m.end():])
        if _SAYS_REVERSE.search(seg):
            said.add("reverse")
        elif _SAYS_FORWARD.search(seg):
            said.add("forward")
    return said.pop() if len(said) == 1 else None
