"""Statements and references as a page shows them: the source, and whether the statement was checked against it."""
from __future__ import annotations

import re

from plasmidpedia.website.layout import E, link



def source_link(s: dict) -> str:
    if not s:
        return ""
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid")
           else f"https://doi.org/{s['doi']}" if s.get("doi") else s.get("url", ""))
    lab = (f"PMID {s['pmid']}" if s.get("pmid")
           else f"doi:{s['doi']}" if s.get("doi") else record_name(url) if url else "Source")
    loc = ", ".join(x for x in (s.get("figure"), s.get("table"), s.get("page")) if x)
    a = f'<a href="{E(url)}" target="_blank" rel="noopener">{E(lab)}</a>' if url else E(lab)
    return a + (f", {E(loc)}" if loc else "")


def current_claims(p: dict) -> list[dict]:
    """The part's claims without those a check has replaced (kept in the record)."""
    return [c for c in p.get("functional_claims") or [] if not c.get("superseded_by")]


def copy_numbers(p: dict) -> list[dict]:
    """The measured copy numbers of an origin, the most representative first. Each belongs to the
    plasmid, host and condition it was measured in: another plasmid with this origin can differ."""
    out = []
    for c in current_claims(p):
        v = c.get("value") or {}
        if c.get("type") != "copy_number" or not v.get("copies") or not v.get("plasmid"):
            continue
        src = c.get("source") or {}
        url = (f"https://pubmed.ncbi.nlm.nih.gov/{src['pmid']}/" if src.get("pmid")
               else f"https://doi.org/{src['doi']}" if src.get("doi") else src.get("url", ""))
        out.append({k: v.get(k) or "" for k in ("copies", "unit", "plasmid", "host", "condition")}
                   | {"with": v.get("with_parts") or [], "without": v.get("without_parts") or [], "url": url,
                      "source": f"PMID {src['pmid']}" if src.get("pmid") else src.get("doi") or record_name(url)})
    return out


def is_confirmed(c: dict) -> bool:
    """A second agent found the claim in the cited source."""
    return bool(c.get("cross_checked")) or c.get("analysis_status") == "verified"


def is_corrected(c: dict) -> bool:
    """A second agent rewrote the claim to what the cited source, or its abstract, says."""
    return not is_confirmed(c) and bool(c.get("supersedes")) and (
        c.get("analysis_status") == "flagged" or c.get("source_read") == "abstract")


def status_badge(c: dict) -> str:
    """The verification-lifecycle marker (CLAIM-MODEL.md)."""
    st = c.get("analysis_status")
    what = "abstract" if c.get("source_read") == "abstract" else "source"
    if is_confirmed(c):
        return f'<span class="ok" title="A second agent read the cited {what} and found it supports this">Checked against the {what}</span>'
    if is_corrected(c):
        return f'<span class="ok" title="A second agent read the cited {what} and corrected the claim to what it says">Corrected from the {what}</span>'
    if st == "flagged":
        return '<span class="warn" title="A second agent read the cited source: it supports this only in part, or has been superseded">Partly supported</span>'
    if st == "sources-pending" and what == "abstract":
        return '<span title="The abstract does not settle this claim, and the full text could not be read">Full text not read yet</span>'
    if st == "sources-pending" and c.get("source_read") == "full_text":
        return '<span title="A review supports this; the original paper has not been read">Supported by a review</span>'
    if st == "sources-pending":
        return '<span title="The cited source could not be read yet">Source not read yet</span>'
    return '<span title="No second agent has checked this against the cited source yet">Not checked yet</span>'


def claim_html(c: dict) -> str:
    src = c.get("source", {})
    # only words taken from the source go in quotation marks; a "catalog-doc" passage is ours
    q = ("" if not src.get("quote") else
         f'<p class="src">Our summary: {E(src["quote"])}</p>' if src.get("quote_source") == "catalog-doc" else
         f'<blockquote>“{E(src["quote"])}”</blockquote>')
    note = f'<p class="src warn">{E(c["comment"])}</p>' if c.get("comment") else ""
    return (f'<div class="claim"><p>{E(c.get("label", ""))}</p>{q}{note}'
            f'<p class="src">{source_link(src)}. {status_badge(c)}</p></div>')


def reference_html(r: dict) -> str:
    m = re.search(r"doi:(\S+)", r.get("comment", "") or "")
    pmid = r.get("pubmed_id") or r.get("pmid")
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else f"https://doi.org/{m[1]}" if m else "")
    title = E((r.get("title") or (f"PMID {pmid}" if pmid else "Link")).rstrip("."))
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
    """HTML for a provenance sentence, with each accession linked to its record."""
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
