"""Where a sequence comes from: the fields ``source``, ``other_records`` and ``source_note`` of a part, in words.

``source`` is the public record the sequence was taken from, with its positions there; each of ``other_records`` holds the
same sequence, or says how it ``differs``. ``plasmidpedia check sources`` compares them with the part.
"""
from __future__ import annotations

import re

_NAMES = {"pmid": "PMID ", "doi": "doi:", "patent": "patent "}
_PAGES = {"UniProt": "https://www.uniprot.org/uniprotkb/", "UniParc": "https://www.uniprot.org/uniparc/", "Addgene": "https://www.addgene.org/",
          "iGEM": "https://parts.igem.org/Part:", "pmid": "https://pubmed.ncbi.nlm.nih.gov/", "doi": "https://doi.org/",
          "patent": "https://patents.google.com/patent/"}
_PROTEIN = re.compile(r"(?:(?:WP|NP|YP|XP|AP)_\d{6,9}|[A-Z]{3}\d{5,7})(?:\.\d+)?")


def is_protein_record(record: str) -> bool:
    db, _, number = record.partition(":")
    return db in ("UniProt", "UniParc", "FPbase") or db == "NCBI" and bool(_PROTEIN.fullmatch(number))


def name(record: str) -> str:
    """``GenBank:J01749`` as a reader knows it: GenBank J01749."""
    db, _, number = record.partition(":")
    if db == "PDB":
        entry, _, chain = number.partition("_")
        return f"PDB {entry}" + (f", chain {chain}" if chain else "")
    return _NAMES.get(db, db + " ") + number


def url(record: str) -> str:
    """The page where anyone can read the record."""
    db, _, number = record.partition(":")
    if db == "PDB":
        return "https://www.rcsb.org/structure/" + number.partition("_")[0]
    if db == "FPbase":
        return f"https://www.fpbase.org/protein/{re.sub(r'[^a-z0-9]+', '-', number.lower()).strip('-')}/"
    return _PAGES.get(db, f"https://www.ncbi.nlm.nih.gov/{'protein' if is_protein_record(record) else 'nuccore'}/") + number


def where(r: dict, protein: bool) -> str:
    """Where in the record the sequence is: "bases 5 to 90, reverse strand, protein AAA26443.1"."""
    letters = "residues" if is_protein_record(r["record"]) or protein and r["record"].startswith("PDB:") else "bases"
    return ", ".join(x for x in (r.get("place"), f"{letters} {r['start']} to {r['end']}" if "start" in r else "",
                                 "reverse strand" if r.get("strand") == -1 else "", f"protein {r['protein']}" if r.get("protein") else "") if x)


def sentence(r: dict, protein: bool) -> str:
    """"From GenBank M28829 (plasmid RSF1010), bases 866 to 1702." """
    told = f" ({r['title']})" if r.get("title") else ""
    at = where(r, protein)
    changed = f"; the part {r['differs']}" if r.get("differs") else ""
    return f"From {name(r['record'])}{told}{', ' + at if at else ''}{changed}."


def texts(part: dict) -> list[tuple[str, str]]:
    """(field, text) of everything a person wrote about where the sequence comes from."""
    out = [(f"{at}.{k}", r[k]) for at, r in (("source", part.get("source") or {}), *((f"other_records[{i}]", r) for i, r in enumerate(part.get("other_records", []))))
           for k in ("title", "place", "differs") if r.get(k)]
    return out + [(k, part[k]) for k in ("source_note", "closest_deposit") if part.get(k)]


def records(part: dict) -> list[str]:
    """Every record named in ``source`` and ``other_records``."""
    return [r["record"] for r in ((part.get("source") or {}), *part.get("other_records", [])) if r.get("record")]
