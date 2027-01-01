"""The form of a part file (``parts/<slug>.json``, format 2), and the record the program works with.

A file says each thing once, in the words of whoever writes a part: its name, its papers, its features, its statements.
The program works with a record shaped like a GenBank entry, where the part itself is the first feature and every
qualifier is a list. ``expand`` makes the record from the file, ``compact`` makes the file from the record. Only
``plasmidpedia/parts.py`` calls them. In a file,

* a link to another part is that part's slug, so a new name breaks nothing;
* a paper is ``pmid:123`` or ``doi:10...``; its title and authors are in ``data/papers.json``, once for the whole catalog;
* what has its usual value is left out: the plus strand, a linear molecule, a quote read in the paper itself.
"""
from __future__ import annotations

import json
import re
from collections.abc import Callable

VERSION = "2.0"
LINKS = ("variant_of", "sub_region_of", "component", "cognate", "related", "regulated_by")
LISTS = {"component", "cognate", "related", "regulated_by", "sub_region_of", "records", "rpt_type"}
ABOUT_THE_SEQUENCE = ("sequence_source", "closest_deposit", "derived_from", "annotation_note")
SAME_IN_BOTH = ("subtypes", "hosts", "marker", "variant_rationale", "uniprot_import", "uniprot_features")
LOCATORS = ("quote", "quote_source", "section", "figure", "table", "page", "url")
DOI = re.compile(r"10\.\d{4,9}/[^\s,]+")

# The fields of a file that are not GenBank qualifiers of the part or the feature they stand on.
OWN_FIELDS = {"format", "slug", "name", "synonyms", "description", "type", "links", "genbank_type", "role", "records", "papers", "molecule",
              "strand", "topology", "sequence", "features", "statements", "references", "start", "end", "inside", *ABOUT_THE_SEQUENCE, *SAME_IN_BOTH}


# ---------- papers

def doi_of(reference: dict) -> str | None:
    found = DOI.search(reference.get("comment") or "")      # an old Wiley DOI has a ";" in it
    return found[0].rstrip(".;").lower() if found else None


def paper_id(reference: dict) -> str | None:
    """``pmid:123``, or ``doi:10...`` when PubMed does not have the paper; None for what is no paper, such as a patent."""
    if reference.get("pubmed_id"):
        return f"pmid:{reference['pubmed_id']}"
    entry = str(reference.get("title", "")).startswith("UniProtKB")       # a database entry, which gives the DOI of the database
    return f"doi:{doi}" if (doi := doi_of(reference)) and not entry else None


def paper(reference: dict) -> dict:
    """A reference of a record as ``data/papers.json`` holds it."""
    return _filled({"authors": reference.get("authors"), "title": reference.get("title"), "journal": reference.get("journal"), "doi": doi_of(reference)})


def _reference(key: str | dict, papers: dict[str, dict]) -> dict:
    """The reference of a record: a paper by its number, or what the file itself says of it."""
    if isinstance(key, dict):
        return key
    known, (kind, _, number) = papers.get(key, {}), key.partition(":")
    return _filled({"authors": known.get("authors"), "title": known.get("title"), "journal": known.get("journal"),
                    "pubmed_id": number if kind == "pmid" else None, "comment": f"doi:{known['doi']}" if known.get("doi") else None})


# ---------- record -> file

def compact(record: dict, slug_of: Callable[[str], str]) -> dict:
    """The file of a record. ``slug_of`` gives the slug of a part from its name, and any other text back."""
    references = [paper_id(r) or r for r in record.get("references") or []]
    main = next(f for f in record["features"] if "parent" not in f["qualifiers"])
    name = main["qualifiers"]["label"][0]
    about = _fields(main["qualifiers"], references, slug_of)
    if about.get("papers") == references:       # unless it says otherwise, every reference is about the part as a whole
        del about["papers"]
    links = {k: about.pop(k) for k in LINKS if k in about}
    source, topology = record.get("provenance") or {}, (record.get("locus_annotations") or {}).get("topology")
    return _filled({
        "format": VERSION, "slug": record["slug"], "name": name, "synonyms": main["qualifiers"].get("synonym"),
        "description": record.get("description"), "type": record.get("part_type"),
        **{k: record.get(k) for k in ("subtypes", "hosts", "marker")}, "links": links,
        "genbank_type": main["type"], **about, "variant_rationale": record.get("variant_rationale"),
        "molecule": record.get("molecule_type"), "strand": _unless(main.get("strand", 1), 1), "topology": _unless(topology, "linear"),
        "sequence": record.get("sequence"), **{k: source.get(k) for k in ABOUT_THE_SEQUENCE},
        "features": [_feature(f, name, references, slug_of) for f in record["features"] if f is not main],
        "statements": [_statement(c) for c in record.get("functional_claims") or []],
        "references": references, **{k: record.get(k) for k in ("uniprot_import", "uniprot_features")}})


def _feature(f: dict, part: str, references: list, slug_of: Callable[[str], str]) -> dict:
    q = f["qualifiers"]
    return {**_filled({"name": q["label"][0], "synonyms": q.get("synonym"), "type": f["type"]}), "start": f["start"], "end": f["end"],
            **_filled({"strand": _unless(f.get("strand", 1), 1), "inside": _unless(q["parent"][0], part)}), **_fields(q, references, slug_of)}


def _fields(qualifiers: dict, references: list, slug_of: Callable[[str], str]) -> dict:
    """GenBank qualifiers as fields: one text instead of a list of one, except where there can be several."""
    out = {}
    for key, values in qualifiers.items():
        if key == "db_xref":
            out["role"] = next((v for v in values if v.startswith("SO:")), None)
            out["records"] = [v for v in values if v != out["role"]]
        elif key == "citation":
            out["papers"] = [_cited(int(v.strip("[]")) - 1, references) for v in values]
        elif key not in ("label", "synonym", "parent"):
            values = [slug_of(v) for v in values] if key in LINKS else values
            out[key] = values if key in LISTS or len(values) != 1 else values[0]
    return _filled(out)


def _cited(place: int, references: list) -> str | int:
    """A paper by its number; what has none (a patent) by its place in ``references``, counted from 1."""
    return references[place] if isinstance(references[place], str) else place + 1


def _statement(claim: dict) -> dict:
    source, by = claim.get("source") or {}, claim.get("provenance") or {}
    return _filled({
        "id": claim["id"], "type": claim["type"], "says": claim["label"], "value": claim.get("value"),
        "paper": f"pmid:{source['pmid']}" if source.get("pmid") else f"doi:{source['doi']}" if source.get("doi") else None,
        **{k: source.get(k) for k in LOCATORS}, "quote_source": _unless(source.get("quote_source"), "primary"),
        "read": claim.get("source_read"), "confidence": claim.get("confidence"), "status": claim.get("analysis_status"),
        "by": by.get("agent"), "checked": claim.get("last_checked"), "comment": claim.get("comment"), "replaced_by": claim.get("superseded_by")})


# ---------- file -> record

def expand(part: dict, name_of: Callable[[str], str], papers: dict[str, dict]) -> dict:
    """The record of a file. ``name_of`` gives the name of a part from its slug, and any other text back."""
    references, name = part.get("references") or [], part["name"]
    about = {"papers": references, **part, **(part.get("links") or {})}
    about["papers"] = [_cited(i, references) for i in range(len(references))] if "papers" not in part else part["papers"]
    return {
        "slug": part["slug"], "locus": part["slug"], "id": part["slug"],
        **{k: part[old] for k, old in (("description", "description"), ("molecule_type", "molecule"), ("part_type", "type")) if old in part},
        **{k: part[k] for k in SAME_IN_BOTH if k in part},
        "locus_annotations": {"topology": part.get("topology", "linear")}, "sequence": part.get("sequence", ""),
        "references": [_reference(r, papers) for r in references],
        "features": [{"type": part["genbank_type"], "start": 0, "end": len(part.get("sequence", "")), "strand": part.get("strand", 1),
                      "qualifiers": _qualifiers(about, references, name_of)},
                     *({"type": f["type"], "start": f["start"], "end": f["end"], "strand": f.get("strand", 1),
                        "qualifiers": _qualifiers({"inside": name, **f}, references, name_of)} for f in part.get("features", []))],
        "provenance": {k: part[k] for k in ABOUT_THE_SEQUENCE if k in part},
        "functional_claims": _claims(part.get("statements", []), papers)}


def _claims(statements: list[dict], papers: dict[str, dict]) -> list[dict]:
    replaces = {s["replaced_by"]: s["id"] for s in statements if s.get("replaced_by")}
    return [_claim(s, papers) | ({"supersedes": replaces[s["id"]]} if s["id"] in replaces else {}) for s in statements]


def _qualifiers(fields: dict, references: list, name_of: Callable[[str], str]) -> dict:
    out = {"label": [fields["name"]]}
    if fields.get("inside"):
        out["parent"] = [fields["inside"]]
    if fields.get("synonyms"):
        out["synonym"] = list(fields["synonyms"])
    for key, value in fields.items():
        if key not in OWN_FIELDS:
            values = list(value) if isinstance(value, list) else [value]
            out[key] = [name_of(v) for v in values] if key in LINKS else values
    if numbers := [*([fields["role"]] if fields.get("role") else []), *fields.get("records", [])]:
        out["db_xref"] = numbers
    if fields.get("papers"):
        out["citation"] = [f"[{p if isinstance(p, int) else references.index(p) + 1}]" for p in fields["papers"]]
    return out


def _claim(s: dict, papers: dict[str, dict]) -> dict:
    kind, _, number = s.get("paper", "").partition(":")
    doi = number if kind == "doi" else papers.get(s.get("paper"), {}).get("doi")
    return _filled({
        "id": s["id"], "type": s["type"], "label": s["says"], "value": s.get("value"),
        "source": _filled({"pmid": number if kind == "pmid" else None, "doi": doi, "quote_source": "primary", **{k: s[k] for k in LOCATORS if k in s}}),
        "source_read": s.get("read"), "provenance": _filled({"agent": s.get("by")}), "confidence": s.get("confidence"),
        "analysis_status": s.get("status"), "last_checked": s.get("checked"), "comment": s.get("comment"), "superseded_by": s.get("replaced_by")},
        keep=("value", "source", "provenance")) | {"cross_checked": s.get("status") == "verified"}


# ---------- text

def as_text(data: dict) -> str:
    """JSON as every part file is written: a short list of texts or numbers stays on one line."""
    def one_line(m: re.Match) -> str:
        line = json.dumps(json.loads(m[0]), ensure_ascii=False)
        return line if len(line) <= 120 else m[0]
    scalar = r'(?:"(?:[^"\\]|\\.)*"|-?\d+(?:\.\d+)?)'
    return re.sub(rf"(?<=: )\[\s+{scalar}(?:,\s+{scalar})*\s+\]", one_line, json.dumps(data, indent=2, ensure_ascii=False)) + "\n"


def _filled(d: dict, keep: tuple[str, ...] = ()) -> dict:
    return {k: ({} if v is None else v) if k in keep else v for k, v in d.items() if k in keep or v not in (None, "", [], {})}


def _unless(value, usual):
    return None if value == usual else value
