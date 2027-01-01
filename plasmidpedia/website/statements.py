"""Statements and references as a page shows them: the source, and whether the statement was checked against it."""
from __future__ import annotations

import re

from plasmidpedia.model.part_format import current, paper_url, pubmed_number
from plasmidpedia.website.layout import E, link


def source_of(said: dict) -> tuple[str, str]:
    """(address, words) of the paper that a statement or a reference names, or of another source it links to."""
    if key := said.get("paper"):
        return paper_url(key), f"PMID {n}" if (n := pubmed_number(key)) else key
    url = said.get("url", "")
    return url, record_name(url) if url else "Source"


def source_link(s: dict) -> str:
    url, words = source_of(s)
    loc = ", ".join(s[k] for k in ("figure", "table", "page") if s.get(k))
    return (link(url, E(words)) if url else E(words)) + (f", {E(loc)}" if loc else "")


def copy_numbers(p: dict) -> list[dict]:
    """The measured copy numbers of an origin, the most representative first. Each belongs to the
    plasmid, host and condition it was measured in: another plasmid with this origin can differ."""
    out = []
    for s in current(p):
        v = s.get("value", {})
        if s["type"] != "copy_number" or not v.get("copies") or not v.get("plasmid"):
            continue
        url, words = source_of(s)
        out.append({k: v.get(k) or "" for k in ("copies", "unit", "plasmid", "host", "condition")}
                   | {"with": v.get("with_parts") or [], "without": v.get("without_parts") or [], "url": url, "source": words})
    return out


def corrected(p: dict) -> set[str]:
    """The statements that replaced another one, by id."""
    return {s["replaced_by"] for s in p.get("statements", []) if s.get("replaced_by")}


def status_badge(s: dict, corrects: bool = False) -> str:
    """Whether the statement was checked against its source (guides/STATEMENTS.md). ``corrects``: it replaced another one."""
    status, read = s["status"], s.get("read")
    what = "abstract" if read == "abstract" else "source"
    if status == "verified":
        return f'<span class="ok" title="A second agent read the cited {what} and found it supports this">Checked against the {what}</span>'
    if corrects and (status == "flagged" or read == "abstract"):
        return f'<span class="ok" title="A second agent read the cited {what} and corrected the statement to what it says">Corrected from the {what}</span>'
    if status == "flagged":
        return '<span class="warn" title="A second agent read the cited source: it supports this only in part, or has been superseded">Partly supported</span>'
    if status == "sources-pending" and read == "abstract":
        return '<span title="The abstract does not settle this, and the full text could not be read">Full text not read yet</span>'
    if status == "sources-pending" and read == "full_text":
        return '<span title="A review supports this; the original paper has not been read">Supported by a review</span>'
    if status == "sources-pending":
        return '<span title="The cited source could not be read yet">Source not read yet</span>'
    return '<span title="No second agent has checked this against the cited source yet">Not checked yet</span>'


def statement_html(s: dict, corrects: bool = False) -> str:
    # only words taken from the source go in quotation marks; a "catalog-doc" passage is ours
    q = ("" if not s.get("quote") else
         f'<p class="src">Our summary: {E(s["quote"])}</p>' if s.get("quote_source") == "catalog-doc" else
         f'<blockquote>“{E(s["quote"])}”</blockquote>')
    note = f'<p class="src warn">{E(s["comment"])}</p>' if s.get("comment") else ""
    return (f'<div class="statement"><p>{E(s["says"])}</p>{q}{note}'
            f'<p class="src">{source_link(s)}. {status_badge(s, corrects)}</p></div>')


def reference_html(r: dict) -> str:
    """A reference as catalog.json has it, with the details of the paper."""
    number, url = pubmed_number(r.get("paper")), r.get("url", "")
    title = E((r.get("title") or (f"PMID {number}" if number else "Link")).rstrip("."))
    by = ". ".join(E(r[k].rstrip(".")) for k in ("authors", "journal") if r.get(k))
    return f'<li>{link(url, title) if url else title} <span class="src">{by}</span></li>'


# Accessions and identifiers inside a free-text sequence_source, linked to their
# record. Order matters: a "UniProt <acc>" prefix wins over the GenBank pattern a
# one-letter-five-digit UniProt accession (P16455) would also match.
_ACC_RE = re.compile(
    r"(?P<uni_pre>UniProt(?:KB)?[: ]\s*)(?P<uni>[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b"
    r"|(?P<pdb_pre>PDB )(?P<pdb>[0-9][A-Za-z0-9]{3})\b"
    r"|(?P<pmid_pre>PMID:?\s*)(?P<pmid>\d{5,9})\b"
    r"|(?P<igem>\bBBa_[A-Za-z0-9_]+)"
    r"|(?P<fpbase>\bfpbase\.org/protein/[a-z0-9-]+/?)"
    r"|(?P<addgene_pre>Addgene (?:plasmid )?#?)(?P<addgene>\d{4,6})\b"
    r"|(?P<patent>\b(?:US|EP|WO)\d{6,}[A-Z]\d?\b)"
    r"|(?P<prot>\b(?:[A-Z]{3}\d{5}|(?:WP|NP|YP|XP)_\d{6,9})(?:\.\d+)?\b)"
    r"|(?P<nuc>\b(?:[A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8}|[A-Z]{4}\d{8,10}|[A-Z]{6}\d{9}|(?:NC|NZ|NG|NM|NR|NT|NW|AC)_\d{6,9})(?:\.\d+)?\b)")


def linkify_source(text: str) -> str:
    """HTML for the text of a source, with each accession linked to its record."""
    out, pos = [], 0
    for m in _ACC_RE.finditer(text):
        out.append(E(text[pos:m.start()]))
        g = m.groupdict()
        if g["uni"]:
            out.append(E(g["uni_pre"]) + link(f"https://www.uniprot.org/uniprotkb/{g['uni']}", E(g["uni"])))
        elif g["pdb"]:
            out.append(E(g["pdb_pre"]) + link(f"https://www.rcsb.org/structure/{g['pdb']}", E(g["pdb"])))
        elif g["pmid"]:
            out.append(E(g["pmid_pre"]) + link(f"https://pubmed.ncbi.nlm.nih.gov/{g['pmid']}/", g["pmid"]))
        elif g["igem"]:
            out.append(link(f"https://parts.igem.org/Part:{g['igem']}", E(g["igem"])))
        elif g["fpbase"]:
            out.append(link(f"https://www.{g['fpbase']}", E(g["fpbase"])))
        elif g["addgene"]:
            out.append(E(g["addgene_pre"]) + link(f"https://www.addgene.org/{g['addgene']}/", g["addgene"]))
        elif g["patent"]:
            out.append(link(f"https://patents.google.com/patent/{g['patent']}", E(g["patent"])))
        elif g["prot"]:
            out.append(link(f"https://www.ncbi.nlm.nih.gov/protein/{g['prot']}", E(g["prot"])))
        else:
            out.append(link(f"https://www.ncbi.nlm.nih.gov/nuccore/{g['nuc']}", E(g["nuc"])))
        pos = m.end()
    out.append(E(text[pos:]))
    return "".join(out)


def record_name(url: str) -> str:
    """What a link to a source is called: the database record, else the site."""
    for pattern, name in ((r"ncbi\.nlm\.nih\.gov/(?:nuccore|protein)/([\w.]+)", "GenBank"),
                          (r"uniprot\.org/uniprotkb/(\w+)", "UniProt"), (r"addgene\.org/(\d+)", "Addgene"),
                          (r"pmc\.ncbi\.nlm\.nih\.gov/articles/(PMC\d+)", "")):
        if m := re.search(pattern, url):
            return f"{name} {m.group(1)}".strip()
    return re.sub(r"^https?://(www\.)?([^/]+).*", r"\2", url)
