"""The form of a part file (``parts/<slug>.json``, format 3): what its fields are, and how it is written down.

The program works with a part as its file has it (``plasmidpedia/parts.py``); FORMAT.md says what each field means. Every
text is said once: a link to another part is that part's slug, a paper is ``pmid:123`` or ``doi:10...`` with its details in
``data/papers.json``, and what has its usual value (the plus strand, a quote read in the paper itself) is left out.
"""
from __future__ import annotations

import json
import re

VERSION = "3.0"          # of schema/format.json, without its last number
LINKS = ("variant_of", "sub_region_of", "component", "cognate", "related", "regulated_by")
ABOUT_THE_SEQUENCE = ("source", "other_records", "source_note", "closest_deposit", "derived_from", "annotation_note")
SOURCE = ("record", "title", "place", "start", "end", "strand", "protein", "differs")
LOCATORS = ("quote", "quote_source", "section", "figure", "table", "page", "url")

# The order in which a file says things. What is not named here (the GenBank qualifiers) comes at "...".
PART = ("format", "slug", "name", "synonyms", "description", "type", "subtypes", "hosts", "marker", "links", "genbank_type", "...", "role", "records",
        "papers", "variant_rationale", "molecule", "strand", "topology", "sequence", *ABOUT_THE_SEQUENCE, "features", "statements", "references",
        "uniprot_import", "uniprot_features")
FEATURE = ("name", "synonyms", "type", "start", "end", "strand", "inside", "...", "role", "records", "papers")
STATEMENT = ("id", "type", "says", "value", "paper", *LOCATORS, "read", "confidence", "status", "by", "checked", "comment", "replaced_by")


def as_list(value) -> list:
    """A field that can hold one thing or several: always as a list."""
    return [] if value is None else list(value) if isinstance(value, (list, tuple)) else [value]


def links(part: dict, kind: str) -> list[str]:
    """The slugs of the parts it is linked to in this way."""
    return as_list((part.get("links") or {}).get(kind))


def is_protein(part: dict) -> bool:
    return part["molecule"] == "protein"


def current(part: dict) -> list[dict]:
    """The statements of a part, without those that a later one replaced."""
    return [s for s in part.get("statements", []) if not s.get("replaced_by")]


def pubmed_number(key: str | None) -> str | None:
    return key[5:] if (key or "").startswith("pmid:") else None


def paper_url(key: str) -> str:
    """Where to read ``pmid:123`` or ``doi:10...``."""
    kind, _, number = key.partition(":")
    return f"https://pubmed.ncbi.nlm.nih.gov/{number}/" if kind == "pmid" else f"https://doi.org/{number}"


def tidy(part: dict) -> dict:
    """The part as its file is written: every field in its place, and nothing empty."""
    about = {"source": _in_order(part["source"], SOURCE)} if part.get("source") else {}
    return _in_order(part, PART) | about | {k: [_in_order(x, order) for x in part[k]] for k, order in (("other_records", SOURCE), ("features", FEATURE), ("statements", STATEMENT)) if part.get(k)}


def _in_order(d: dict, order: tuple[str, ...]) -> dict:
    other = [k for k in d if k not in order]
    keys = [k for o in order for k in (other if o == "..." else [o])] + ([] if "..." in order else other)
    usual = {"strand": 1, "topology": "linear", "quote_source": "primary"}
    return {k: d[k] for k in keys if k in d and d[k] not in (None, "", [], {}) and not (k in usual and d[k] == usual[k])}


def as_text(data: dict) -> str:
    """JSON as every part file is written: a short list of texts or numbers stays on one line."""
    def one_line(m: re.Match) -> str:
        line = json.dumps(json.loads(m[0]), ensure_ascii=False)
        return line if len(line) <= 120 else m[0]
    scalar = r'(?:"(?:[^"\\]|\\.)*"|-?\d+(?:\.\d+)?)'
    return re.sub(rf"(?<=: )\[\s+{scalar}(?:,\s+{scalar})*\s+\]", one_line, json.dumps(data, indent=2, ensure_ascii=False)) + "\n"
