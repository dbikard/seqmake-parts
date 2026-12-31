#!/usr/bin/env python3
"""Static-site generator.

  ``site/index.html``             home: the box (a plasmid or a part's name) and the part types
  ``site/parts/index.html``       browse: every part by type, narrowed by assets/browse.js
  ``site/parts/<slug>/``          one page per part, at the address its permanent IRI leads to
  ``site/annotate/``              the annotation page and its engine
  ``site/collections/<id>/``      a collection, at the address its permanent IRI leads to
  ``site/assets/``                style, scripts, fonts, the type signs, search.json, the viewer shared
                                  with seqmake (vendored, never edited here)

Templates are in ``tools/site_templates/``; ``type_signs.json`` there gives each part type its color
and sign. The site's name is written once, in ``NAME``. Reads ``catalog.json`` for everything except
the viewer's sequence and features, which come from each part's ``.gb``. Run AFTER ``build_catalog.py``.

Usage:  python tools/build_site.py  [--out site]
"""
from __future__ import annotations

import argparse
import datetime
import functools
import hashlib
import html
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from urllib.parse import urlencode
from pathlib import Path

import markdown

import build_exports
import build_rdf
import contributors
import origin_table
import part_filters
import release
import residue_numbering
import source_text
import vocabulary
import worked_example
from build_catalog import BASE_IRI, build_molecule_json, load_hosts  # the real widget contract
from fetch_proteins import VERSION as PROTEINS_VERSION
from fetch_pyodide import VERSION as PYODIDE_VERSION, compile_archive
from part_types import PART_TYPES, chip_label

ROOT = Path(__file__).resolve().parent.parent
TEMPLATES = ROOT / "tools" / "site_templates"
LONGEST_CLONING_SITE = 300     # bp; a longer one is a stuffer, and what matters is outside it
WIDGET = ROOT / "docs" / "assets" / "seqmake-part-view.js"
# Self-hosted fonts (SIL OFL 1.1): no page fetches from a font CDN, so visitors'
# IPs never reach Google.
FONTS = ROOT / "docs" / "assets" / "fonts"
LOGO = ROOT / "docs" / "assets" / "logo"
FILES_SRC = ROOT / "docs" / "parts" / "files"   # build_catalog.py emits the downloads here
# The annotation page (site/annotate/): its template, script and worker, and the
# vendored engine wheel (tools/vendor_annotate_wheel.py). Pyodide itself is put
# into site/pyodide/ by tools/fetch_pyodide.py, run after this script.
ANNOTATE_SRC = ROOT / "tools" / "site_templates" / "annotate"
ANNOTATE_WHEEL = ROOT / "docs" / "assets" / "annotate"
E = html.escape


NAME = "Plasmidpedia"
REPO = "https://github.com/plasmidpedia/plasmidpedia.github.io"
SITE_URL = "https://plasmidpedia.github.io/"
BLUESKY_DID = "did:plc:csz44mbmclou4axaelidfcoe"  # the public identifier of the Plasmidpedia account


def tlabel(part: dict) -> str:
    """The short type of a part: its SO term where that says more (IRES, polyA signal, oriT)."""
    return chip_label(part.get("so_term"), part.get("part_type"))


# ---------------------------------------------------------------- the frame of every page

def type_signs() -> dict[str, dict]:
    signs = json.loads((TEMPLATES / "type_signs.json").read_text(encoding="utf-8"))
    return {t: signs[t] for t in PART_TYPES}


def signs_svg() -> str:
    """Every type's sign, as one file the pages take their drawings from."""
    return ('<svg xmlns="http://www.w3.org/2000/svg">' + "".join(
        f'<symbol id="{t}" viewBox="0 0 {n} {n}"><path d="{x["path"]}" fill="none" stroke="currentColor" '
        f'stroke-width="{2.8 if x["sbol"] else 3}" stroke-linejoin="round" stroke-linecap="round"/></symbol>'
        for t, x in type_signs().items() for n in (45 if x["sbol"] else 48,)) + "</svg>\n")


def site_css() -> str:
    return (TEMPLATES / "site.css").read_text(encoding="utf-8") + "\n/* the color of each part type */\n" + "".join(
        f".i-{t}{{--i:{x['color']}}}\n" for t, x in type_signs().items())


def sign(t: str, root: str) -> str:
    return f'<svg class="sign" aria-hidden="true"><use href="{root}assets/signs.svg#{t}"/></svg>'


@functools.lru_cache(maxsize=1)
def logo_mark() -> str:
    """The P of the logo in the color of the header's text (tools/make_logo.py draws it)."""
    svg = (LOGO / "mark.svg").read_text(encoding="utf-8").strip()
    return svg.replace(' xmlns="http://www.w3.org/2000/svg"', ' aria-hidden="true"')


def _header(root: str, band: str = "", home: bool = False, here: str = "") -> str:
    """Name, menu and the one box; ``band`` is the part type that gives it its color."""
    def item(key, href, text):
        return f'<a href="{root}{href}"{" aria-current=" + chr(34) + "page" + chr(34) if key == here else ""}>{text}</a>'
    menu = (item("annotate", "annotate/", "Annotate") + item("browse", "parts/", "Browse parts")
            + item("downloads", "downloads/", "Download")
            + item("contribute", "contribute/", "Contribute") + item("about", "about/", "About"))
    ph = "Paste a sequence, or type the name of a part"
    box = (f'<div class="box"><div class="picker"><label class="vh" for="q">{ph}</label>'
           f'<input id="q" type="search" role="combobox" aria-expanded="false" aria-controls="qlist" aria-autocomplete="list" '
           f'autocomplete="off" spellcheck="false" placeholder="{ph}"><ul id="qlist" role="listbox" aria-label="Parts" hidden></ul></div>'
           '<button class="btn" id="open">Open a file</button>'
           '<input type="file" id="file" accept=".gb,.gbk,.gbff,.genbank,.ape,.fa,.fas,.fasta,.fna,.txt,.seq,.dna" hidden></div>')
    hint = (f'<p class="hint"><span>Try <a href="{root}parts/EGFP/">EGFP</a>, <a href="{root}parts/pUC_ori/">pUC ori</a> or '
            f'<a href="{root}annotate/?example=pUC19">the plasmid pUC19</a>.</span>'
            '<span>GenBank, FASTA and SnapGene files.</span><span>Your sequence stays on your computer.</span></p>') if home else ""
    return (f'<header class="band{" i-" + band if band else ""}"><div class="w top"><a class="home" href="{root or "./"}">{logo_mark()}{NAME}</a>'
            f'<nav aria-label="Site">{menu}</nav><button type="button" class="theme" data-theme-toggle aria-label="Dark theme" title="Dark theme">'
            '<svg viewBox="0 0 24 24" aria-hidden="true"><path class="moon" d="M20 14.5A8.5 8.5 0 1 1 9.5 4a7 7 0 0 0 10.5 10.5z"/>'
            '<g class="sun"><circle cx="12" cy="12" r="4"/><path d="M12 2.5v2.5M12 19v2.5M2.5 12H5M19 12h2.5M5.3 5.3 7 7M17 17l1.7 1.7M5.3 18.7 7 17M17 7l1.7-1.7"/></g></svg></button></div>'
            f'<div class="w {"ask" if home else "slim"}">{"<h1>Annotate a plasmid, or look up a part</h1>" if home else ""}{box}{hint}</div></header>')


def whole_sentences(text: str, room: int = 200) -> str:
    """The first sentences that fit: what a search result or a shared link shows must not stop in the middle."""
    parts = re.split(r"(?<=[a-z0-9)\]%][.!?]) (?=[A-Z])", " ".join(text.split()))
    out = parts[0]
    for more in parts[1:]:
        if len(out) + 1 + len(more) > room:
            break
        out += " " + more
    return out


def page(title: str, desc: str, body: str, root: str, *, band: str = "", home: bool = False, here: str = "",
         head: str = "", scripts: str = "", card: str = "assets/logo/preview.png") -> str:
    """A whole page. `card` is the picture a shared link shows. The theme is set before anything is drawn, so a dark page never flashes white."""
    return f"""<!doctype html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{E(title)}{"" if home else " | " + NAME}</title>
<meta name="description" content="{E(whole_sentences(desc))}">
<link rel="icon" href="{root}assets/logo/icon-32.png" sizes="32x32">
<link rel="icon" href="{root}assets/logo/favicon.svg" type="image/svg+xml">
<link rel="apple-touch-icon" href="{root}assets/logo/icon-180.png">
<meta property="og:site_name" content="{NAME}">
<meta property="og:type" content="website">
<meta property="og:title" content="{E(title)}">
<meta property="og:description" content="{E(whole_sentences(desc))}">
<meta property="og:image" content="{SITE_URL}{card}">
<meta name="twitter:card" content="summary_large_image">
{head}<script>try{{document.documentElement.dataset.theme=localStorage.getItem("seqmake-parts-theme")||"light"}}catch(e){{}}</script>
<link rel="stylesheet" href="{root}assets/fonts/fonts.css">
<link rel="stylesheet" href="{root}assets/site.css">
<script src="{root}assets/site.js"></script>
</head>
<body{" data-home" if home else ""}>
{_header(root, band, home, here)}
<main>
{body}
</main>
<footer><div class="w"><span>{NAME}, CC BY 4.0</span><a href="{root}about/">About</a><a href="{root}contributors/">Contributors</a>
<a href="{root}downloads/">Download</a><a href="{REPO}">GitHub</a><a href="{root}privacy/">Privacy</a>{suggest_button("Report a mistake", suggest="mistake", part=title)}</div></footer>
<script src="{root}assets/count.js"></script>
<script src="{root}assets/suggest.js"></script>
{scripts}</body>
</html>
"""


# ---------------------------------------------------------------- part page

def _src_link(s: dict) -> str:
    if not s:
        return ""
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid")
           else f"https://doi.org/{s['doi']}" if s.get("doi") else s.get("url", ""))
    lab = (f"PMID {s['pmid']}" if s.get("pmid")
           else f"doi:{s['doi']}" if s.get("doi") else _record_name(url) if url else "Source")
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
                      "source": f"PMID {src['pmid']}" if src.get("pmid") else src.get("doi") or _record_name(url)})
    return out


def _copy_html(p: dict) -> str:
    lines = "".join(
        f'<li><b>{E(c["copies"])}</b> {E(c["unit"])}, {E(", ".join(x for x in (c["plasmid"] + (" in " + c["host"] if c["host"] else ""), c["condition"]) if x))}'
        f' ({_a(c["url"], E(c["source"]))})</li>' for c in copy_numbers(p))
    return (f'<h2>Copy number</h2><ul class="copies">{lines}</ul><p class="src">Measured on the plasmid named: another plasmid '
            'with this origin can differ.</p>') if lines else ""


def _compatibility_html(p: dict, names: dict[str, str], hosts: dict) -> str:
    """Which other origins this one is compatible with, and which not. Each pair has its own source."""
    c = p.get("compatibility")
    if not c or not (c["compatible_with"] or c["incompatible_with"] or c.get("group")):
        return ""

    def row(r):
        first = next((s for s in r["parts"] if s in names), None)
        same = r["replicon"] == c["replicon"]
        name = E(r["name"]) if not first or p["slug"] in r["parts"] else f'<a href="../{E(first)}/">{E(r["name"])}</a>'
        if same:
            name = f"another plasmid with the {name} origin"
        where = "" if r["host"] in ("e_coli", "bacteria") else f', in {E(hosts.get(r["host"], {}).get("label", r["host"]))}'
        said = "; ".join(f'{how}{where}{":" if did else ""} ' + ", ".join(_a(s["url"], E(s["name"])) for s in r["sources"] if s["tested"] is did)
                         for how, did in (("shown by experiment", True), ("according to", False)) if any(s["tested"] is did for s in r["sources"]))
        return f'<li>{name}<br><span class="src">{said}{". " + E(r["note"]) if r.get("note") else ""}</span></li>'

    def block(title, rows):
        if not rows:
            return ""
        li = [row(r) for r in rows]
        more = f'<details><summary>{len(li) - 6} more</summary><ul class="tlist">{"".join(li[6:])}</ul></details>' if len(li) > 7 else ""
        return f'<h3>{title}</h3><ul class="tlist">{"".join(li[:6] if more else li)}</ul>{more}'
    group = (f'<p>Incompatibility group: <b>{E(c["group"])}</b> ({_a(c["group_source"]["url"], E(c["group_source"]["name"]))})</p>'
             if c.get("group") else "")
    order = lambda rows: sorted(rows, key=lambda r: not r["tested"])  # noqa: E731
    return (f'<h2 id="compatibility">Compatibility</h2>{group}{f"""<p>{E(c["note"])}</p>""" if c.get("note") else ""}'
            + block("Compatible with", order(c["compatible_with"]))
            + block("Incompatible with", order(c["incompatible_with"]))
            + '<p class="src">For an origin that is not listed, we do not know. Each plasmid also needs its own resistance gene. <a href="../../origins/">Compare the origins</a></p>')


def lede(p: dict) -> str:
    """The description as it reads under the part's name: without "<name>: " in front."""
    d = (p.get("description") or "").strip()
    for name in sorted({p.get("name") or "", p.get("display_name") or "", p.get("slug") or ""}, key=len, reverse=True):
        for sep in (": ", " — "):
            if name and d.lower().startswith((name + sep).lower()) and len(d) > len(name) + 20:
                rest = d[len(name) + len(sep):]
                return rest[0].upper() + rest[1:] if re.match(r"(an?|the|one|three|two|synthetic)\b", rest) else rest
    return d


def is_confirmed(c: dict) -> bool:
    """A second agent found the claim in the cited source."""
    return bool(c.get("cross_checked")) or c.get("analysis_status") == "verified"


def is_corrected(c: dict) -> bool:
    """A second agent rewrote the claim to what the cited source, or its abstract, says."""
    return not is_confirmed(c) and bool(c.get("supersedes")) and (
        c.get("analysis_status") == "flagged" or c.get("source_read") == "abstract")


def _status_badge(c: dict) -> str:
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


def _claim_html(c: dict) -> str:
    src = c.get("source", {})
    # only words taken from the source go in quotation marks; a "catalog-doc" passage is ours
    q = ("" if not src.get("quote") else
         f'<p class="src">Our summary: {E(src["quote"])}</p>' if src.get("quote_source") == "catalog-doc" else
         f'<blockquote>“{E(src["quote"])}”</blockquote>')
    note = f'<p class="src warn">{E(c["comment"])}</p>' if c.get("comment") else ""
    return (f'<div class="claim"><p>{E(c.get("label", ""))}</p>{q}{note}'
            f'<p class="src">{_src_link(src)}. {_status_badge(c)}</p></div>')


def _ref_html(r: dict) -> str:
    m = re.search(r"doi:(\S+)", r.get("comment", "") or "")
    pmid = r.get("pubmed_id") or r.get("pmid")
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else f"https://doi.org/{m[1]}" if m else "")
    title = E((r.get("title") or (f"PMID {pmid}" if pmid else "Link")).rstrip("."))
    by = ". ".join(E(r[k].rstrip(".")) for k in ("authors", "journal") if r.get(k))
    return f'<li>{_a(url, title) if url else title} <span class="src">{by}</span></li>'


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


def _a(href: str, text: str) -> str:
    return f'<a href="{E(href)}" target="_blank" rel="noopener">{text}</a>'


def linkify_source(text: str) -> str:
    """HTML for a provenance sentence, with each accession linked to its record."""
    out, pos = [], 0
    for m in _ACC_RE.finditer(text):
        out.append(E(text[pos:m.start()]))
        g = m.groupdict()
        if g["uni"]:
            out.append(E(g["uni_pre"]) + _a(f"https://www.uniprot.org/uniprotkb/{g['uni']}", E(g["uni"])))
        elif g["pdb"]:
            out.append(E(g["pdb_pre"]) + _a(f"https://www.rcsb.org/structure/{g['pdb']}", E(g["pdb"])))
        elif g["pmid"]:
            out.append(E(g["pmid_pre"]) + _a(f"https://pubmed.ncbi.nlm.nih.gov/{g['pmid']}/", g["pmid"]))
        elif g["igem"]:
            out.append(_a(f"https://parts.igem.org/Part:{g['igem']}", E(g["igem"])))
        elif g["fpbase"]:
            out.append(_a(f"https://www.{g['fpbase']}", E(g["fpbase"])))
        elif g["addgene"]:
            out.append(E(g["addgene_pre"]) + _a(f"https://www.addgene.org/{g['addgene']}/", g["addgene"]))
        elif g["patent"]:
            out.append(_a(f"https://patents.google.com/patent/{g['patent']}", E(g["patent"])))
        elif g["prot"]:
            out.append(_a(f"https://www.ncbi.nlm.nih.gov/protein/{g['prot']}", E(g["prot"])))
        else:
            out.append(_a(f"https://www.ncbi.nlm.nih.gov/nuccore/{g['nuc']}", E(g["nuc"])))
        pos = m.end()
    out.append(E(text[pos:]))
    return "".join(out)


def suggest_button(label: str, cls: str = "", **about: str) -> str:
    """Opens the suggestion form (suggest.js) on what the button is next to."""
    data = " ".join(f'data-{k}="{E(v)}"' for k, v in about.items() if v)
    return f'<button type="button" class="{("sugbtn " + cls).strip()}" {data}>{label}</button>'


def report_url(part: dict) -> str:
    """A new-issue link that names the part, for readers without scripts."""
    return f"{REPO}/issues/new?" + urlencode({
        "title": f"[{part['slug']}] ",
        "body": f"### Part\n\n{part['slug']}\n\n### What is wrong, or missing\n\n\n\n### How do we know?\n\n",
    })


def _capital(s: str) -> str:
    return s[:1].upper() + s[1:]


def _record_link(r: source_text.Record) -> str:
    url = {"UniProt": "https://www.uniprot.org/uniprotkb/", "UniParc": "https://www.uniprot.org/uniparc/",
           "Addgene": "https://www.addgene.org/", "iGEM": "https://parts.igem.org/Part:",
           "NCBI protein": "https://www.ncbi.nlm.nih.gov/protein/"}.get(r.db, "https://www.ncbi.nlm.nih.gov/nuccore/")
    return _a(url + r.acc, E(source_text.name(r)))


def _sourced_html(part: dict) -> str:
    """One plain sentence, the other records that carry the sequence, and the full text
    under Details (tools/source_text.py reads the first two from the third)."""
    text, protein = part.get("sequence_source", ""), part.get("kind") == "protein"
    n = part.get("length") or 0
    s = source_text.read(text, n, protein)
    if s:
        say, link = E(source_text.sentence(s, n, protein)), E(source_text.name(s.main))
        out, whole = f'<p>{say.replace(link, _record_link(s.main), 1)}</p>', s.complete
    else:
        first = source_text.first_sentence(text)
        out, whole = f"<p>{linkify_source(first)}</p>", first == text
    if s and s.others:
        same = f"Same {'residues' if protein else 'bases'}"
        rows = "".join(
            '<tr><td>' + "<br>".join(x for x in (E(r.about), _record_link(r),
                                                 E(source_text.where(r, n, protein))) if x) + '</td>'
            f'<td>{E(_capital(r.differs)) if r.differs else same}</td></tr>' for r in s.others)
        out += ('<h3>Other records</h3><table class="recs"><thead><tr><th>Record</th>'
                f'<th>Compared with this part</th></tr></thead><tbody>{rows}</tbody></table>')
    return out if whole else f'{out}<details class="srcfull"><summary>Details</summary><p>{linkify_source(text)}</p></details>'


def _source_html(part: dict) -> str:
    """Where the sequence was taken from, or, for an unsourced part, what is known and an
    invitation to name the record."""
    if part.get("sourced"):
        return f'<h2>Sequence source</h2>{_sourced_html(part)}'
    closest = part.get("closest_deposit")
    near = f'<p>Closest record: {linkify_source(closest)}</p>' if closest else ""
    return ('<h2>Sequence source</h2><p>Not yet traced to a source. No public record found so far carries this exact sequence. '
            'Use it to find the element on a map, and check it against your own source before relying on it.</p>'
            f'{near}<p>Know where it comes from? <a href="{E(report_url(part))}" target="_blank" rel="noopener">Tell us</a>.</p>')


@functools.lru_cache(maxsize=1)
def _cut_sites() -> dict[str, list[dict]]:
    """The restriction sites of each short cloning site (tools/cut_sites.py), found by the vendored engine."""
    parts = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    seqs = {}
    for p in parts:
        if p.get("part_type") == "cloning_site" and p.get("length", 0) <= LONGEST_CLONING_SITE:
            seqs[p["slug"]] = json.loads(next((ROOT / "parts").glob(f"*/{p['slug']}.json")).read_text(encoding="utf-8"))["sequence"]
    with tempfile.TemporaryDirectory() as tmp:
        zipfile.ZipFile(next(ANNOTATE_WHEEL.glob("*.whl"))).extractall(tmp)
        done = subprocess.run([sys.executable, "-W", "ignore", str(ROOT / "tools" / "cut_sites.py")], input=json.dumps(seqs),
                              check=True, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": tmp})
    return json.loads(done.stdout)


def _cut_table(seq: str, cuts: list[dict]) -> str:
    """Each enzyme, where it cuts its site and the ends it leaves: EcoRI, G^AATTC, 5' AATT."""
    rows = []
    for c in cuts:
        a, b, top, low = c["recognition_start"], c["recognition_end"], c["cut_watson"], c["cut_crick"]
        cut = E(seq[a:top]) + '<span class="cutmark">^</span>' + E(seq[top:b]) if a <= top <= b else E(seq[a:b])
        end = "blunt" if top == low else f"{'5′' if top < low else '3′'} {seq[min(top, low):max(top, low)]}"
        rows.append(f"<tr><td>{E(c['enzyme'])}</td><td>{a + 1}–{b}</td><td><code>{cut}</code></td><td>{end}</td></tr>")
    return ('<table class="recs cuts"><thead><tr><th>Enzyme</th><th>Position</th><th>Cut on the top strand</th><th>Overhang</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table>')


def _viewer(part: dict, mol: dict | None) -> str:
    if not mol:
        return ""
    cuts = _cut_sites().get(part["slug"]) if part.get("part_type") == "cloning_site" else None
    j = json.dumps({**mol, "sites": cuts} if cuts else mol, separators=(",", ":")).replace("<", "\\u003c")
    told = '<p>Marked: the enzymes that cut this site once and recognize six bases or more. They may also cut elsewhere in your plasmid.</p>' if cuts else ""
    return (f'<h2>Sequence ({_length(part)})</h2>{told}<div id="viewer" data-t="{part.get("part_type")}"><div class="pmap"></div><div class="pseq"></div>'
            f'<p class="pnote" aria-live="polite"></p><script type="application/json">{j}</script></div>' + (_cut_table(mol["watson"], cuts) if cuts else ""))


def _length(part: dict) -> str:
    n = part.get("length")
    return "" if n is None else f"{n:,} {'aa' if part.get('kind') == 'protein' else 'bp'}"


def story_html(slug: str) -> str:
    """The part's history, for a part that has one (stories/*.json)."""
    out = []
    for s in map(public_story, load_stories()):
        if slug in s["applies_to"]:
            src = ", ".join(_a(x["url"], E(x["label"])) for x in s["sources"])
            orig = f'Original paper: {E(s["original"]["citation"])}. ' if s["original"] else ""
            out.append(f'<div class="story"><h2>{E(s["hook"])}</h2><p>{E(s["text"])}</p><p class="src">{orig}Sources: {src}</p>'
                       + suggest_button("Suggest an edit", suggest="text", part=slug, field="story",
                                        file=f"stories/{s['key']}.json", now=f"{s['hook']} {s['text']}") + "</div>")
    return "".join(out)


def doc_html(slug: str, desc: str = "") -> str:
    """The part's written page (parts/validated/<slug>.md): origin, properties, use.
    Its title and reference list are left out, as the page already shows both, and so
    is its opening paragraph when the page opens with the description already."""
    f = ROOT / "parts" / "validated" / f"{slug}.md"
    if not f.exists():
        return ""
    text = re.sub(r"\A# .*\n", "", f.read_text(encoding="utf-8").strip() + "\n")
    text = re.sub(r"^## References\s*\n.*?(?=^## |\Z)", "", text, flags=re.S | re.M)
    lead, sep, rest = text.partition("\n## ")
    if sep and desc and "\n\n" not in lead.strip():
        text = "## " + rest
    text = re.sub(r"\]\(([A-Za-z0-9_.-]+)\.md\)", r"](../\1/)", text)
    body = markdown.markdown(text, extensions=["tables", "sane_lists"])
    return f'<h2>In detail</h2><div class="prose">{re.sub(r"<(/?)h2>", r"<\1h3>", body)}</div>'


_KIND = {"parent": "The original form", "variant": "A variant of this part", "sibling": "Another variant of the same part",
         "longer": "A longer form", "shorter": "A shorter form", "whole": "Contains this part", "piece": "Is part of it",
         "relative": "A close natural relative"}


@functools.lru_cache(maxsize=1)
def relations() -> dict[str, dict[str, str]]:
    """slug -> {related slug: how}, both ways round, from what each record declares."""
    recs = {d["slug"]: d for d in (json.loads(f.read_text(encoding="utf-8")) for f in (ROOT / "parts").glob("*/*.json"))}
    named = {d["features"][0]["qualifiers"]["label"][0]: s for s, d in recs.items()}
    rel: dict[str, dict[str, str]] = {s: {} for s in recs}

    def add(a, b, how):
        if a != b and a in rel and b in rel:
            rel[a].setdefault(b, how)
    for slug in sorted(recs):
        q = recs[slug]["features"][0]["qualifiers"]
        for key, there, here in (("variant_of", "parent", "variant"), ("sub_region_of", "longer", "shorter"), ("component", "piece", "whole"), ("related", "relative", "relative")):
            for n in q.get(key, []):
                o = n if n in recs else named.get(n, "")
                # a region inside something of another kind is a piece of it, not a shorter form
                other = key == "sub_region_of" and o in recs and recs[o].get("part_type") != recs[slug].get("part_type")
                add(slug, o, "whole" if other else there)
                add(o, slug, "piece" if other else here)
    for slug in rel:
        for parent in [o for o, how in rel[slug].items() if how == "parent"]:
            for o in [o for o, how in rel[parent].items() if how == "variant"]:
                add(slug, o, "sibling")
    return rel


def _related_html(slug: str, names: dict[str, str]) -> str:
    order = list(_KIND)
    rows = sorted(((order.index(how), names[o].lower(), o) for o, how in relations().get(slug, {}).items() if o in names))
    li = [f'<li><a href="../{E(o)}/">{E(names[o])}</a><br><span class="src">{_KIND[order[k]]}</span></li>' for k, _, o in rows]
    if not li:
        return ""
    more = f'<details><summary>{len(li) - 8} more</summary><ul class="tlist">{"".join(li[8:])}</ul></details>' if len(li) > 9 else "".join(li[8:])
    return f'<h2>Variants and related parts</h2><ul class="tlist">{"".join(li[:8])}{"" if len(li) > 9 else more}</ul>{more if len(li) > 9 else ""}'


@functools.lru_cache(maxsize=1)
def people() -> list[dict]:
    return contributors.load(Path(os.environ.get("CONTRIBUTORS") or contributors.FOLDER))


@functools.lru_cache(maxsize=1)
def _credits() -> dict:
    return contributors.by_part(people())


def credit_html(slug: str) -> str:
    rows = _credits().get(slug)
    if not rows:
        return ""
    li = "".join(f'<li><a href="../../contributors/{E(p["id"])}/">{E(p["name"])}</a><br><span class="src">{told(p, w)}</span></li>' for p, w in rows)
    return f'<h2>Contributors</h2><ul class="tlist">{li}</ul>'


def told(p: dict, w: dict) -> str:
    """One contribution: the sentence, what an agent did in it, the day and the public record."""
    day = datetime.date.fromisoformat(w["date"]) if w.get("date") else None
    return " ".join(x for x in (E(w["said"]), E(contributors.share(p, w)), f"{day.day} {day:%b %Y}." if day else "", f'<a href="{E(w["link"])}">See the {"change" if w.get("parts") else "work"}</a>') if x)


def contributor_pages(out: Path, names: dict[str, str]) -> list[str]:
    """contributors/ and a page for each person, to link from a CV. Returns their addresses."""
    def orcid(p):
        return f'<a href="https://orcid.org/{E(p["orcid"])}" rel="me">ORCID {E(p["orcid"])}</a>' if p.get("orcid") else ""
    def count(p):
        return f"{len(p['work'])} contribution{'s' * (len(p['work']) > 1)}"

    def row(p, w):
        """The parts it is about, then what was done. A long list stays folded."""
        links = [f'<a href="../../parts/{E(x)}/">{E(names.get(x, x))}</a>' for x in w.get("parts", [])]
        head = ", ".join(links[:3]) or (f'<a href="../../">The website: {E(w["about"])}</a>' if w.get("about") else '<a href="../../parts/">The whole catalog</a>')
        more = f'<details><summary>{len(links) - 3} more parts</summary>{", ".join(links[3:])}</details>' if len(links) > 3 else ""
        iri = f"<br>{BASE_IRI}/part/{E(w['parts'][0])}" if len(links) == 1 else ""
        return f'<li>{head}<br><span class="src">{told(p, w)}{iri}</span>{more}</li>'
    order, urls = contributors.alphabetical(people()), ["contributors/"]
    (out / "contributors").mkdir()
    li = "".join(f'<li><a href="{E(p["id"])}/">{E(p["name"])}</a><br><span class="src">{count(p)}</span></li>' for p in order)
    (out / "contributors" / "index.html").write_text(page("Contributors", "The people whose work is in Plasmidpedia.",
        f'<div class="w page"><h1>Contributors</h1><p>The people whose work is in {NAME}. <a href="../about/#credit">How your name gets here</a></p><p class="src">{E(contributors.TRUST)}</p>'
        + (f'<ul class="tlist">{li}</ul>' if li else '<p>Nobody is listed yet. Correct or add a part, leave your name in the form, and yours can be the first.</p>'
           f'<p class="acts">{suggest_button("Add a part", cls="btn", suggest="missing")}<a class="btn" href="../parts/">Find a part you know well</a></p>')
        + '</div>', "../"), encoding="utf-8")
    for p in order:
        d = out / "contributors" / p["id"]
        d.mkdir()
        rows = "".join(row(p, w) for w in sorted(p["work"], key=lambda w: w.get("date", ""), reverse=True))
        site = f'<a href="{E(p["url"])}" rel="me">Website</a>' if p.get("url") else ""
        who = " ".join(x for x in (orcid(p), site) if x)
        (d / "index.html").write_text(page(p["name"], f"What {p['name']} contributed to {NAME}.",
            f'<div class="w page"><h1>{E(p["name"])}</h1><p>{count(p)} in {NAME}, a free catalog of the parts found on plasmids.</p>'
            f'{f"<p>{who}</p>" if who else ""}<h2>Contributions</h2><p class="src">{E(contributors.TRUST)}</p><ul class="tlist">{rows}</ul>'
            f'<h2>For a CV</h2><p>Contributor to {NAME}, a free catalog of plasmid parts: {count(p)}. {BASE_IRI}/contributors/{E(p["id"])}/</p></div>', "../../"), encoding="utf-8")
        urls.append(f"contributors/{p['id']}/")
    return urls


@functools.lru_cache(maxsize=1)
def _released() -> tuple[str, dict[str, str]]:
    """The last release, and the parts in it with a fingerprint of their sequences (tools/release.py)."""
    rel = release.latest()
    return (rel or {}).get("version", ""), release.released_parts()


def citation(part: dict) -> str:
    """How to cite a part: the release that holds this very sequence, or the day of this page if none does yet."""
    version, held = _released()
    today = datetime.date.today()
    when = f"release {version}" if version and held.get(part["slug"]) == release.fingerprint(part) else f"{today.day} {today:%B %Y}"
    return f"{part['name']}. {NAME}, {when}. {BASE_IRI}/part/{part['slug']}"


def _cite_html(part: dict) -> str:
    text = citation(part)
    return (f'<h2>Cite this part</h2><p class="cite">{E(text)}</p><p class="acts"><button type="button" class="btn" data-copytext="{E(text)}">Copy citation</button></p>'
            f'<p class="src">This address is permanent: it will lead here even if the site moves.</p>')


def _ld(data: dict) -> str:
    """Structured data for search engines and harvesters (schema.org)."""
    text = json.dumps({"@context": "https://schema.org", **data}, ensure_ascii=False).replace("</", "<\\/")
    return f'<script type="application/ld+json">{text}</script>\n'


def dataset_ld() -> str:
    latest = json.loads((ROOT / "releases.json").read_text(encoding="utf-8"))[-1]
    licence = "https://creativecommons.org/licenses/by/4.0/"
    return _ld({"@type": "Dataset", "@id": BASE_IRI + "/", "name": NAME, "url": SITE_URL, "description": build_rdf.DESCRIPTION,
                "license": licence, "isAccessibleForFree": True, "version": latest["version"], "dateModified": latest["date"],
                "keywords": ["plasmid", "DNA parts", "synthetic biology", "molecular cloning", "SBOL", "Sequence Ontology"],
                "creator": {"@type": "Organization", "name": NAME, "url": SITE_URL},
                "distribution": [{"@type": "DataDownload", "contentUrl": SITE_URL + f, "encodingFormat": m} for f, m in build_rdf.FILES.items()]})


def part_ld(part: dict, desc: str) -> str:
    """One part as a schema.org BioChemEntity (Protein for a protein), after the Bioschemas profiles."""
    files = f"{SITE_URL}parts/files/{part['slug']}"
    data = {"@type": "Protein" if part.get("kind") == "protein" else "BioChemEntity", "@id": f"{BASE_IRI}/part/{part['slug']}",
            "identifier": part["slug"], "name": part["name"], "url": f"{SITE_URL}parts/{part['slug']}/", "description": desc,
            "alternateName": part.get("synonyms") or None,
            "additionalType": f"http://purl.obolibrary.org/obo/{part['so_term'].replace(':', '_')}" if part.get("so_term") else None,
            "subjectOf": {"@type": "Dataset", "@id": BASE_IRI + "/", "name": NAME, "description": build_rdf.DESCRIPTION,
                          "license": "https://creativecommons.org/licenses/by/4.0/"}}
    return (_ld({k: v for k, v in data.items() if v})
            + "".join(f'<link rel="alternate" type="{m}" href="{files}.{x}">\n' for x, m in (("json", "application/json"), ("ttl", "text/turtle"))))


def part_page(part: dict, mol: dict | None, names: dict[str, str] | None = None) -> str:
    """A part: what it is, its history, its sequence with the sub-features on it, what is known about it and from where."""
    slug, name, t, root = part["slug"], part["name"], part.get("part_type") or "", "../../"
    names = names or {}
    file = f"parts/{part.get('status')}/{slug}.json"
    marker = f' <small title="The resistance it gives">({E(part["marker"])})</small>' if part.get("marker") else ""
    desc, common, hosts = lede(part), common_name(part), load_hosts()
    also = [x for x in [common, *(part.get("synonyms") or [])] if x and x.replace("_", " ").lower() != name.replace("_", " ").lower() and x != part.get("marker")]

    def linked(key):
        out = []
        for r in part.get(key) or []:
            n, o = (r.get("name"), r.get("slug")) if isinstance(r, dict) else (r, None)
            if n:
                out.append(f'<a href="../{E(o)}/">{E(n)}</a>' if o in names else E(n))
        return ", ".join(out)
    kinds = ", ".join(s["label"] for s in PART_TYPES.get(t, {}).get("subtypes", ()) if s["id"] in (part.get("subtypes") or ()))
    family = ", ".join(f'<a href="../../collections/{E(c)}/">{E(COLLECTIONS.get(c, {}).get("name", c))}</a>' for c in part.get("collections") or [])
    facts = "".join(f"<div><dt>{k}</dt><dd>{v}</dd></div>" for k, v in (
        ("Length", _length(part)), ("Used for" if t == "tag" else "Kind", E(kinds)), ("Also called", E(", ".join(dict.fromkeys(also)))),
        ("Works in", E(", ".join(hosts[h]["label"] for h in part.get("hosts") or [] if h in hosts))),
        ("Regulated by", linked("regulated_by")), ("Regulates", linked("regulates")), ("Works with", linked("works_with")), ("Family", family)) if v)
    claims = [c for c in current_claims(part) if c.get("type") != "copy_number"]
    replaced = [c for c in part.get("functional_claims") or [] if c.get("superseded_by")]
    old = (f'<details><summary>{len(replaced)} earlier wording{"s" * (len(replaced) > 1)} that a check replaced</summary>'
           + "".join(_claim_html(c) for c in replaced) + "</details>") if replaced else ""
    known = f'<h2>Characterization</h2>{"".join(_claim_html(c) for c in claims)}{old}' if claims or old else ""
    refs = part.get("references") or []
    uni = part.get("uniprot_import", {}).get("accession") if isinstance(part.get("uniprot_import"), dict) else None
    files = ", ".join(f'<a href="../files/{slug}.{x}">{label}</a>' for x, label in (("gb", "GenBank"), ("fasta", "FASTA"), ("json", "JSON"), ("ttl", "RDF")))
    body = f"""<div class="phead band i-{t}"><div class="w">
<a class="kind" href="../?t={t}">{sign(t, root)}<span>{E(tlabel(part))}</span></a>
<h1>{E(name)}{marker}</h1>
{f'<p class="lede">{E(desc)}</p>' if desc else ""}
<p class="acts"><button type="button" class="btn" data-copy="{E(slug)}" data-name="{E(name)}">Copy sequence</button>
<a class="btn" href="../files/{slug}.gb" download>Download GenBank</a>
{suggest_button("Suggest an edit", cls="btn", suggest="text", part=slug, name=name, field="description", file=file, now=desc)}</p>
</div></div>
<div class="w pbody">
<div>{story_html(slug)}{_viewer(part, mol)}</div>
<div class="side"><dl class="facts">{facts}</dl>{_copy_html(part)}{_compatibility_html(part, names, hosts)}{_related_html(slug, names)}
<h2>Files</h2><p>{files}{", " + _a(f"https://www.uniprot.org/uniprotkb/{uni}", "UniProt") if uni else ""}</p>
{_cite_html(part)}
<h2>Something wrong, or missing?</h2>
<p>One sentence is enough. Every suggestion is checked against its source before it is merged. If yours is used, your name goes on this page if you wish.</p>
<p class="acts">{suggest_button("Suggest an edit", cls="btn", suggest="part", part=slug, name=name, file=file)}
<noscript><a class="btn" href="{E(report_url(part))}">Open an issue on GitHub</a></noscript></p>{credit_html(slug)}</div>
<div>{_source_html(part)}{doc_html(slug, part.get("description") or "")}{known}
{f'<h2>References</h2><ul class="tlist">{"".join(_ref_html(r) for r in refs)}</ul>' if refs else ""}</div>
</div>"""
    return page(part.get("display_name") or name, desc, body, root, band=t, head=part_ld(part, desc), card=f"parts/{part['slug']}/card.png",
                scripts=f'<script src="{root}assets/seqmake-part-view.js"></script>\n<script src="{root}assets/part.js"></script>\n')


# ---------------------------------------------------------------- home, browse and search

def search_index(parts: list[dict]) -> dict:
    """What the box looks parts up in (assets/search.json), see ``index`` in site.js."""
    hosts, rows = load_hosts(), []
    told = {slug for s in load_stories() for slug in s["applies_to"]}
    for p in sorted(parts, key=lambda p: p["name"].lower()):
        common = common_name(p) or (p.get("marker") or "")
        rows.append({"s": p["slug"], "n": p["name"], "c": "" if common.lower() == p["name"].lower() or "/" in common else common,
                     "y": [x for x in p.get("synonyms") or [] if x != p["name"]], "t": p.get("part_type"), "l": p.get("length"),
                     "u": "aa" if p.get("kind") == "protein" else "bp", "o": int(p["slug"] in told), "a": _first_sentence(lede(p)),
                     "x": " ".join([tlabel(p), PART_TYPES[p["part_type"]]["label"], p.get("marker") or "", *(hosts[h]["label"] for h in p.get("hosts") or []),
                                    *(r["name"] if isinstance(r, dict) else r for k in ("regulated_by", "regulates", "works_with") for r in p.get(k) or []),
                                    p.get("source_accession") or ""])})
    # forms that share an everyday name are told apart by their own: "CMV promoter (pEGFP form)"
    shared: dict[str, list[dict]] = {}
    for r in rows:
        shared.setdefault((r["c"] or r["n"]).lower(), []).append(r)
    for same in shared.values():
        for r in (sorted(same, key=lambda r: ("parent" in relations().get(r["s"], {}).values(), len(r["n"])))[1:] if len(same) > 1 else ()):
            r["c"] = ""
    return {"parts": rows}


def home_page(manifest: dict) -> str:
    parts = manifest["parts"]
    counts = {t: sum(p.get("part_type") == t for p in parts) for t in PART_TYPES}

    def wall(level):
        return "".join(f'<a class="i-{t}" data-t="{t}" href="parts/?t={t}" title="{E(x["definition"])}">{sign(t, "")}<b>{E(x["label"])}</b>'
                       f'<span>{counts[t]}</span></a>' for t, x in PART_TYPES.items() if x["level"] == level and counts[t])
    claims = [c for p in parts for c in current_claims(p)]
    body = (TEMPLATES / "index.html").read_text(encoding="utf-8")
    for k, v in {"N_PARTS": f"{len(parts):,}", "DNA_TYPES": wall("dna"), "PROTEIN_TYPES": wall("protein"), "N_CLAIMS": f"{len(claims):,}",
                 "N_CONFIRMED": f"{sum(map(is_confirmed, claims)):,}"}.items():
        body = body.replace("{{" + k + "}}", v)
    return page(f"{NAME}: know what's on your plasmid",
                "Annotate your plasmid in the browser, and learn what its parts do and where they came from.", body, "", home=True, head=dataset_ld())


def _part_rows(parts: list[dict], root: str) -> str:
    """One row per part: its sign, name, first sentence and length."""
    return "".join(
        f'<li class="i-{p["part_type"]}" data-s="{E(p["slug"])}" data-t="{p["part_type"]}" data-h="{" ".join(p.get("hosts") or [])}">'
        f'<span class="sg">{sign(p["part_type"], root)}</span><div><a href="{root}parts/{E(p["slug"])}/">{E(p.get("display_name") or p["name"])}</a>'
        f'<p>{E(_first_sentence(lede(p), 160))}</p></div><span class="ln">{_length(p)}</span>'
        f'<button type="button" class="btn" data-copy="{E(p["slug"])}" data-name="{E(p["name"])}" aria-label="Copy the sequence of {E(p["name"])}">Copy</button></li>'
        for p in parts)


def browse_page(manifest: dict) -> str:
    """Every part, by type: readable and followed without scripts, narrowed with them (browse.js)."""
    by: dict[str, list[dict]] = {}
    for p in sorted(manifest["parts"], key=lambda p: p["name"].lower()):
        by.setdefault(p["part_type"], []).append(p)
    sections = "".join(f'<section data-t="{t}"><h2>{E(x["label"])}</h2><ul class="blist">{_part_rows(by[t], "../")}</ul></section>'
                       for t, x in PART_TYPES.items() if t in by)
    data = {
        "types": [{"v": t, "label": x["label"], "about": x["definition"], "group": {"dna": "DNA", "protein": "Proteins"}.get(x["level"], x["level"])}
                  | ({"more": MORE[t]} if t in MORE else {})
                  for t, x in PART_TYPES.items() if t in by],
        "hosts": [{"v": h["id"], "label": h["label"], "broader": h["broader"]} for h in _hosts_list(manifest) if h["id"] != "any"]}
    told = part_filters.for_page(manifest["parts"])
    data |= {"filters": told["types"], "facts": told["parts"]}
    body = f"""<div class="w page"><div class="ptop"><h1 id="ptitle">All parts</h1><span class="src" id="fcount" role="status"></span></div><p id="pabout"></p>
<div class="fbar" id="filters" hidden><div class="fset"></div>
<label class="fword"><svg viewBox="0 0 16 16" aria-hidden="true"><circle cx="7" cy="7" r="4.5"/><path d="m10.5 10.5 3.5 3.5"/></svg><input id="ftext" type="search" placeholder="Name or words" aria-label="Name or words" autocomplete="off"></label>
<div class="fmenu" id="fmenu" role="dialog" hidden></div></div>
<p class="src" id="fnote" hidden><span id="nofact" role="status"></span> <button type="button" class="sugbtn" id="fclear">Clear filters</button></p>
<ul class="blist" id="found" hidden></ul>
<p id="none" hidden>No part fits. <button type="button" class="sugbtn" data-suggest="missing">Add a part</button></p>
{sections}</div>
<script type="application/json" id="filterdata">{json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")}</script>"""
    return page("All parts", f"All {len(manifest['parts'])} parts, by type.", body, "../", here="browse",
                scripts='<script src="../assets/browse.js"></script>\n')


def _hosts_list(manifest: dict) -> list[dict]:
    """The Organism facet: the host vocabulary (schema/hosts.json) in its order,
    each with its broader group and the number of parts it returns (its own and
    its narrower values'), values no part uses left out."""
    vocab = load_hosts()

    def within(h: str, top: str) -> bool:   # h is top or narrower than top
        while h:
            if h == top:
                return True
            h = (vocab.get(h) or {}).get("broader")
        return False

    out = []
    for hid, h in vocab.items():
        n = sum(any(within(x, hid) for x in (p.get("hosts") or [])) for p in manifest["parts"])
        if n:
            out.append({"id": hid, "label": h["label"], "broader": h.get("broader"), "total": n})
    return out


def renamed_slugs() -> dict[str, str]:
    """Every slug a part once had -> the one it has now (changes.json, oldest first)."""
    out: dict[str, str] = {}
    for c in json.loads((ROOT / "changes.json").read_text(encoding="utf-8")):
        if c.get("change") == "slug":
            out = {old: c["to"] if new == c["from"] else new for old, new in out.items()} | {c["from"]: c["to"]}
    return out


def vocabulary_page() -> str:
    """The terms of our own in the RDF. Each has its anchor, so a term's address (…/ns#term) lands on its definition."""
    kinds = (("class", "Kinds of things"), ("link", "Links to another resource"), ("value", "Values: a text, a number, a date"))
    rows = "".join(f"<h2>{title}</h2><dl>" + "".join(
        f'<dt id="{t}"><code>cat:{t}</code></dt><dd>{E(definition)}</dd>'
        for t, (k, _, definition) in vocabulary.TERMS.items() if k == kind) + "</dl>" for kind, title in kinds)
    return page("Vocabulary", "The terms Plasmidpedia adds to standard vocabularies in its RDF files.",
                f'''<div class="w page prose"><h1>Vocabulary</h1>
<p>The RDF files describe parts with standard vocabularies: SBOL 3, the Sequence Ontology, SBO, PROV-O and Dublin Core. Hosts are
in the NCBI Taxonomy and substances in ChEBI. These are the terms of our own, for what no standard says.
<code>cat:</code> stands for <code>{BASE_IRI}/ns#</code>.</p>
<p><a href="../vocabulary.ttl">The same as Turtle</a>, <a href="{REPO}/blob/main/guides/RDF.md">how the graph is built</a>,
<a href="{REPO}/blob/main/guides/QUERIES.md">example queries</a>.</p>{rows}</div>''', "../")


def retired_page(entry: dict, names: dict[str, str]) -> str:
    """The page served at a retired part's permanent IRI (``…/parts/<slug>/``):
    what it was, when and why it was retired, and the part that replaced it."""
    new = entry.get("replaced_by")
    repl = f'<p><b>Replaced by:</b> <a href="../{E(new)}/">{E(names.get(new, new))}</a></p>' if new else ""
    return page(f"{entry['name']} (retired)", entry["reason"], f"""<div class="w page" data-slug="{E(entry['slug'])}">
<h1>{E(entry['name'])}</h1>
<p>This part was retired on {E(entry['retired'])}. {E(entry['reason'])}</p>
{repl}
<p class="src"><code>{E(entry['iri'])}</code> stays resolvable and is not reused for another part.</p></div>""",
                "../../", head='<meta name="robots" content="noindex">\n')


# a page that belongs to one type of part, linked from the list of that type
MORE = {"origin": ["../origins/", "Compatibility of plasmid origins"], "promoter": ["../collections/anderson-promoters/", "The Anderson promoters"]}
# the families that became a filter of the parts list: their permanent addresses lead there
NOW_A_FILTER = {
    "affinity-tags": ("tag", "for", "purification"), "epitope-tags": ("tag", "for", "epitope"),
    "solubility-tags": ("tag", "for", "solubility"), "conjugation-tags": ("tag", "for", "labeling"),
    "protease-cleavage-sites": ("linker_cleavage", "kind", "protease_site"),
    "phage-att-sites": ("recombination_site", "kind", "att"), "gateway-att-sites": ("recombination_site", "kind", "gateway")}
COLLECTIONS = json.loads((ROOT / "collections.json").read_text(encoding="utf-8"))


def moved_page(to: str, name: str, told: str) -> str:
    """What stands at an old address: it leads to the new one."""
    return (f'<!doctype html><html lang="en"><meta charset="utf-8"><title>{E(name)}</title>'
            f'<meta name="robots" content="noindex"><link rel="canonical" href="{E(to)}">'
            f'<meta http-equiv="refresh" content="0; url={E(to)}">'
            f'<p>{told} <a href="{E(to)}">{E(name)}</a>.</p></html>\n')


def collection_page(col: dict, parts: list[dict], description: str) -> str:
    """The page a collection's permanent IRI (``…/collection/<id>``) redirects to."""
    links = "".join(f'<li>{_a(r["url"], E(r["title"]))}</li>' for r in col.get("resources") or [] if r.get("url"))
    refs = "".join(_ref_html(r) for r in col.get("references") or [])
    return page(col["name"], description, f"""<div class="w page"><h1>{E(col["name"])}</h1><p>{E(description)}</p>
<h2>Parts ({len(parts)})</h2><ul class="blist">{_part_rows(parts, "../../")}</ul>
{f'<h2>References</h2><ul class="tlist">{refs}</ul>' if refs else ''}{f'<h2>Links</h2><ul class="tlist">{links}</ul>' if links else ''}</div>""", "../../")


# ---------------------------------------------------------------- annotate page

def catalog_bundle(manifest: dict) -> dict:
    """The catalog the page annotates against: every part's GenBank file (stored
    ready to use, :func:`prepared`), and what the page says of each part."""
    files = {}
    for p in manifest["parts"]:
        sub = "validated" if p.get("status") == "validated" else "candidate"
        gb = ROOT / "parts" / sub / f"{p['slug']}.gb"
        if gb.exists():
            files[gb.name] = gb.read_text(encoding="utf-8")
    rel = manifest.get("release") or {}
    return {"release": rel.get("version") if isinstance(rel, dict) else rel, "files": files,
            "parts": {p["slug"]: part_card(p) for p in manifest["parts"]},
            "stories": [public_story(s) for s in load_stories()]}


def prepared(files: dict[str, str], wheel: Path) -> bytes:
    """The parts as the engine in ``wheel`` holds them (tools/prepare_catalog.py),
    made in a process of its own: the wheel is the one the page runs, whatever is installed here."""
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in files.items():
            Path(tmp, name).write_text(text, encoding="utf-8")
        done, engine = Path(tmp, "parts.gz"), Path(tmp, "engine")
        zipfile.ZipFile(wheel).extractall(engine)       # a wheel is not importable as it is: Python would quietly take an installed engine
        subprocess.run([sys.executable, "-W", "ignore", str(ROOT / "tools" / "prepare_catalog.py"), tmp, str(done)],
                       check=True, env={**os.environ, "PYTHONPATH": str(engine)})
        return done.read_bytes()


def _first_sentence(text: str, limit: int = 220) -> str:
    text = " ".join((text or "").split())
    # a full stop after an abbreviation or an initial does not end a sentence
    m = re.match(r"(.+?(?<!et al)(?<!\be\.g)(?<!\bi\.e)(?<!\bvs)(?<!\bcf)(?<!\bca)(?<!\b[A-Z])[.!?])(\s|$)", text)
    s = m.group(1) if m else text
    return s if len(s) <= limit else s[:limit - 1].rsplit(" ", 1)[0] + "…"


@functools.lru_cache(maxsize=1)
def load_stories() -> list[dict]:
    """The sourced part stories (stories/*.json), as the site shows them."""
    return [json.loads(f.read_text(encoding="utf-8")) for f in sorted((ROOT / "stories").glob("*.json"))]


def _record_name(url: str) -> str:
    """What a link to a source is called: the database record, else the site."""
    for pattern, name in ((r"ncbi\.nlm\.nih\.gov/(?:nuccore|protein)/([\w.]+)", "GenBank"),
                          (r"uniprot\.org/uniprotkb/(\w+)", "UniProt"), (r"addgene\.org/(\d+)", "Addgene"),
                          (r"pmc\.ncbi\.nlm\.nih\.gov/articles/(PMC\d+)", "")):
        if m := re.search(pattern, url):
            return f"{name} {m.group(1)}".strip()
    return re.sub(r"^https?://(www\.)?([^/]+).*", r"\2", url)


def public_story(s: dict) -> dict:
    """A story as readers get it: the text and its sources, without the quotes."""
    sources, seen = [], set()
    for f in s["facts"]:
        src = f["source"]
        url = (f"https://pubmed.ncbi.nlm.nih.gov/{src['pmid']}/" if src.get("pmid")
               else f"https://doi.org/{src['doi']}" if src.get("doi") else src.get("url", ""))
        if url and url not in seen:
            seen.add(url)
            sources.append({"url": url, "label": f"PMID {src['pmid']}" if src.get("pmid") else
                            src.get("doi") or _record_name(url)})
    return {"key": s["key"], "applies_to": s["applies_to"], "common_name": s["common_name"], "names": s["names"],
            "hook": s["hook"], "text": " ".join(s["story"]), "sources": sources,
            "original": s.get("original_reference")}


def stories_file() -> dict:
    """stories.json, for programs: every story once, with the parts it is about. The catalog does not
    repeat them, so that who wants sequences only does not load them."""
    return {"about": "Where parts of Plasmidpedia came from. applies_to: slugs of the parts a story is about.", "license": "CC-BY-4.0",
            "stories": [{k: s[k] for k in ("key", "applies_to", "hook", "text", "sources")} for s in map(public_story, load_stories())]}


_COMMON: dict[str, str] = {}


def common_name(p: dict) -> str:
    """What a bench biologist calls the part: its story's name for it, else the
    resistance its marker gives (AmpR), else nothing (the part's own name serves)."""
    if not _COMMON:
        _COMMON.update({"": ""}, **{slug: s["common_name"] for s in load_stories()
                                      for slug in s["names"] if " and " not in s["common_name"]})
    marker = p.get("marker") or ""
    # a marker's promoter carries the marker's name in the part, and is not the marker
    gene = p.get("feature_type") in ("CDS", "gene", "protein_domain")
    common = _COMMON.get(p["slug"]) or (marker if gene and "/" not in marker else "")
    # the story of a gene may cover its promoter, which is not to be called the gene
    return "" if p.get("feature_type") == "promoter" and "promoter" not in common.lower() else common


def part_file(slug: str) -> dict:
    path = next(iter((ROOT / "parts").glob(f"*/{slug}.json")), None)
    return json.loads(path.read_text(encoding="utf-8")) if path else {}


def subfeature_notes(records: list[dict]) -> dict[str, dict[str, str]]:
    """What each part says of its sub-features, for the annotate page: part -> name -> note. A name that
    stands for several copies with different notes is left out: the page could not tell them apart."""
    out: dict[str, dict[str, str]] = {}
    for part in records:
        notes: dict[str, set[str]] = {}
        for x in part["features"]:
            q = x["qualifiers"]
            if q.get("parent"):
                said = " ".join(q.get("note") or [])
                notes.setdefault(q["label"][0], set()).add(f"{said} {residue_numbering.missing(part, q['label'][0], x['start'], x['end'], said)}".strip())
        for x in part.get("uniprot_features") or []:
            notes.setdefault(x["label"], set()).add(residue_numbering.explained(part, x["label"], x["start"], x["end"]))
        if kept := {k: next(iter(v)) for k, v in notes.items() if len(v) == 1 and any(v)}:
            out[part["slug"]] = kept
    return out


def page_notes(slug: str) -> dict:
    """What page_notes.json holds on a part: its known forms."""
    if not _NOTES:
        _NOTES.update(json.loads((ROOT / "page_notes.json").read_text(encoding="utf-8")))
    found = {"forms": _NOTES["forms"].get(slug),
             "lacks": _NOTES["auxotrophs"].get(slug)}
    if not _NAMED:
        for name, p in json.loads((ROOT / "named_proteins.json").read_text(encoding="utf-8"))["proteins"].items():
            _NAMED.setdefault(p["part"], []).append([name, " ".join(p["changes"]), p["url"]])
        for name, p in _NOTES["named"].items():
            name, what = p.get("name", name), p.get("what", "")
            _NAMED.setdefault(p["part"], []).append([name, " ".join(p["changes"]), p["url"], what])
            if p["part"] == "cas9":     # the same variant as a nickase or without any cut
                for base, dead in (("nCas9_D10A", "D10A"), ("nCas9_H840A", "H840A"), ("dCas9", "D10A, H840A")):
                    _NAMED.setdefault(base, []).append([f"{name} ({dead})", " ".join(p["changes"]), p["url"], what if "PAM" in what else ""])
    found["relatives"] = _NAMED.get(slug)
    if counted := residue_numbering.ranges(part_file(slug)):
        found["numbering"], found["scheme"] = [[a, b, -o] for a, b, o in counted], residue_numbering.scheme(part_file(slug))
    found["met"] = part_file(slug).get("molecule_type") == "protein" and part_file(slug)["sequence"][0] == "M"
    return {k: v for k, v in found.items() if v}


_NOTES: dict = {}
_NAMED: dict = {}


def part_card(p: dict) -> dict:
    """What the annotate page shows when a visitor points at a part: its common
    names and the facts that say what it is."""
    syn = [s for s in (p.get("synonyms") or []) if s != p["name"]]
    length = p.get("length")
    coding = p.get("feature_type") in ("CDS", "protein_domain")
    return {"name": p["name"], "synonyms": syn[:6], "all_names": syn, "type": tlabel(p),
            "bp": (length or 0) * (3 if p.get("kind") == "protein" else 1),
            "feature_type": p.get("feature_type"), "coding": coding,
            "part_type": p.get("part_type") or "", "mcs": p.get("so_term") == "SO:0001954" or p["slug"].startswith("MCS_"),
            "marker": p.get("marker") or "", **page_notes(p["slug"]),
            "common": common_name(p), "hosts": annotate_hosts(p.get("hosts") or []),
            "copies": copy_numbers(p),
            "about": _first_sentence(p.get("description", ""))}


def annotate_hosts(hosts: list[str]) -> list[str]:
    """``hosts`` as the annotation page reasons with them: E. coli and the top groups.
    A narrower bacterial group (Pseudomonas, Bacillus...) counts as its broader one."""
    vocab = load_hosts()
    return list(dict.fromkeys(
        "bacteria" if h != "e_coli" and (vocab.get(h) or {}).get("broader") == "bacteria" else h
        for h in hosts))


def build_annotate(out: Path, manifest: dict) -> int:
    """Write site/annotate/: the page, its script and worker, the engine wheel, the
    catalog bundle and the example. Returns the number of parts in the bundle."""
    meta = json.loads((ANNOTATE_WHEEL / "seqmake-annotate.version.json").read_text(encoding="utf-8"))
    d = out / "annotate"
    d.mkdir(parents=True)
    for name in ("page.js", "worker.js", "sw.js", "example-pUC19.fasta"):
        shutil.copyfile(ANNOTATE_SRC / name, d / name)
    # The wheel's version moves only at a seqmake release, so its URL names the
    # commit it was built from, and the bundle's names its content: a new build
    # never reaches a visitor as a stale cached copy under the same URL.
    wheel_rel = f"wheels/{meta['commit'][:12]}/{meta['wheel']}"
    (d / wheel_rel).parent.mkdir(parents=True)
    # served compiled: the browser would otherwise compile the source at every visit
    (d / wheel_rel).write_bytes(compile_archive((ANNOTATE_WHEEL / meta["wheel"]).read_bytes()))
    bundle = catalog_bundle(manifest)
    files, named = bundle.pop("files"), lambda stem, body, ext: f"{stem}-{hashlib.sha256(body).hexdigest()[:12]}.{ext}"
    text = json.dumps(bundle, separators=(",", ":")).encode()
    bundle_rel = named("catalog", text, "json")
    (d / bundle_rel).write_bytes(text)
    parts = prepared(files, ANNOTATE_WHEEL / meta["wheel"])
    parts_rel = named("parts", parts, "gz")
    (d / parts_rel).write_bytes(parts)
    # the page's own Python, compiled, in one file
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for f in sorted(ANNOTATE_SRC.glob("*.py")):
            z.writestr(zipfile.ZipInfo(f.name, (1980, 1, 1, 0, 0, 0)), f.read_bytes())
    code = compile_archive(buf.getvalue())
    code_rel = named("page", code, "zip")
    (d / code_rel).write_bytes(code)
    (d / "config.json").write_text(json.dumps({
        "pyodide_dir": "../pyodide/", "wheel": wheel_rel, "bytes": 22_000_000,
        "proteins": f"../proteins/{PROTEINS_VERSION}/", "catalog": bundle_rel, "parts": parts_rel, "code": code_rel}, indent=1) + "\n", encoding="utf-8")
    # the offline cache is per build: anything that changes what it holds renames it
    own = [d / "page.js", d / "worker.js", d / "sw.js", *sorted((out / "assets").glob("*.*"))]
    build = hashlib.sha256(b"".join(f.read_bytes() for f in own) + (d / "config.json").read_bytes() + (ROOT / "tools" / "fetch_pyodide.py").read_bytes()
                           + PYODIDE_VERSION.encode()).hexdigest()[:12]
    sw = (d / "sw.js").read_text(encoding="utf-8")
    (d / "sw.js").write_text(sw.replace("{{BUILD}}", build).replace("{{PYODIDE}}", PYODIDE_VERSION), encoding="utf-8")
    rel = bundle["release"]
    engine_version = meta["wheel"].split("-")[1]
    body = (ANNOTATE_SRC / "index.html").read_text(encoding="utf-8")
    for k, v in {
        "{{N_PARTS}}": str(len(files)),
        "{{WHEEL}}": E(wheel_rel),
        "{{ENGINE_VERSION}}": E(engine_version),
        "{{ENGINE_COMMIT}}": E(meta["commit"][:8]),
        "{{CATALOG_VERSION}}": E(f"release {rel}" if rel else "as of this build"),
        "{{PYODIDE_VERSION}}": PYODIDE_VERSION,
    }.items():
        body = body.replace(k, v)
    if "{{" in body:
        raise SystemExit("annotate/index.html: unfilled placeholder " + body[body.index("{{"):][:40])
    (d / "index.html").write_text(page(
        "Annotate a plasmid", "Annotate your own plasmid in the browser: a map of its parts, what they do and where they came from. "
        "The sequence stays on your computer.", body, "../", here="annotate"), encoding="utf-8")
    return len(files)


# ---------------------------------------------------------------- assemble

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="site")
    args = ap.parse_args()
    out = ROOT / args.out
    if out.exists():
        shutil.rmtree(out)
    (out / "assets").mkdir(parents=True)
    (out / "parts").mkdir(parents=True)

    manifest = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    assets = out / "assets"
    (assets / "site.css").write_text(site_css(), encoding="utf-8")
    (assets / "signs.svg").write_text(signs_svg(), encoding="utf-8")
    (assets / "search.json").write_text(json.dumps(search_index(manifest["parts"]), separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    records = [json.loads(f.read_text(encoding="utf-8")) for f in sorted((ROOT / "parts").glob("*/*.json"))]
    (assets / "subfeatures.json").write_text(json.dumps(subfeature_notes(records), ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    (assets / "sequences.json").write_text(json.dumps({     # what a pasted sequence is compared with, see lookup.js
        kind: [[d["slug"], d["sequence"].upper().replace("U", "T") if kind == "dna" else d["sequence"].upper()]
               for d in records if (d["molecule_type"] == "protein") == (kind == "protein")]
        for kind in ("dna", "protein")}, separators=(",", ":")), encoding="utf-8")
    for name in ("site.js", "lookup.js", "count.js", "browse.js", "part.js", "suggest.js"):
        shutil.copyfile(TEMPLATES / name, assets / name)
    if WIDGET.exists():
        shutil.copyfile(WIDGET, assets / "seqmake-part-view.js")
    shutil.copytree(FONTS, assets / "fonts")
    shutil.copytree(LOGO, assets / "logo")

    (out / "index.html").write_text(home_page(manifest), encoding="utf-8")

    # downloads (built by build_catalog.py)
    if FILES_SRC.exists():
        shutil.copytree(FILES_SRC, out / "parts" / "files")

    # one static page per part
    n, names = 0, {p["slug"]: p["name"] for p in manifest["parts"]}
    for p in manifest["parts"]:
        slug, status = p["slug"], p.get("status")
        gb = ROOT / "parts" / ("validated" if status == "validated" else "candidate") / f"{slug}.gb"
        try:
            mol = build_molecule_json(gb)
        except Exception:
            mol = None
        d = out / "parts" / slug
        d.mkdir(parents=True, exist_ok=True)
        (d / "index.html").write_text(part_page(p, mol, names), encoding="utf-8")
        n += 1

    # a retired part's permanent IRI still resolves: a page saying why it went
    retired = manifest.get("retired", [])
    for r in retired:
        d = out / "parts" / r["slug"]
        d.mkdir(parents=True, exist_ok=True)
        (d / "index.html").write_text(retired_page(r, names), encoding="utf-8")

    # a renamed part's old address leads to the new one
    for old, new in renamed_slugs().items():
        d = out / "parts" / old
        if not d.exists() and (out / "parts" / new).exists():
            d.mkdir()
            (d / "index.html").write_text(moved_page(f"../{new}/", names.get(new, new), "This part is now at"), encoding="utf-8")

    (out / "about").mkdir()
    (out / "about" / "index.html").write_text(page("Who makes Plasmidpedia", "Who makes Plasmidpedia, how contributors are named, and how to check what a page says.",
                                                   (TEMPLATES / "about.html").read_text(encoding="utf-8"), "../", here="about"), encoding="utf-8")

    (out / "contribute").mkdir()
    (out / "contribute" / "index.html").write_text(page("Contribute", "Correct a statement or add a part, yourself or with your AI agent. One sentence is enough.",
                                                        (TEMPLATES / "contribute.html").read_text(encoding="utf-8"), "../", here="contribute"), encoding="utf-8")
    (out / "contribute" / "example").mkdir()
    (out / "contribute" / "example" / "index.html").write_text(page(
        "How to write a part", "One small promoter, from its GenBank record to the finished page, step by step.",
        worked_example.page_body((TEMPLATES / "example.html").read_text(encoding="utf-8")), "../../", here="contribute"), encoding="utf-8")

    (out / "privacy").mkdir()
    (out / "privacy" / "index.html").write_text(page("Privacy", "What happens to your sequence, and what Plasmidpedia counts.",
                                                     (TEMPLATES / "privacy.html").read_text(encoding="utf-8"), "../"), encoding="utf-8")

    rules = re.sub(r"\A# .*\n", "", (ROOT / "docs" / "assets" / "annotate" / "RULES.md").read_text(encoding="utf-8"))
    (out / "annotation-rules").mkdir()
    (out / "annotation-rules" / "index.html").write_text(page(
        "Annotation rules", "How the annotation finds and names the features of a plasmid, and how to read a label.",
        (TEMPLATES / "annotation-rules.html").read_text(encoding="utf-8").replace(
            "{{RULES}}", markdown.markdown(rules, extensions=["tables", "sane_lists", "toc"])), "../"), encoding="utf-8")

    text = re.sub(r"\A# .*\n+<!--.*?-->\n", "", (ROOT / "FORMAT.md").read_text(encoding="utf-8"), flags=re.S)
    (out / "vocabulary").mkdir()
    (out / "vocabulary" / "index.html").write_text(vocabulary_page(), encoding="utf-8")

    (out / "format").mkdir()
    (out / "format" / "index.html").write_text(page(
        "The format of our files", "What each field of a part's file means, the lists of values, and how the format has changed.",
        '<div class="w page prose">\n<h1>The format of our files</h1>\n' + markdown.markdown(text, extensions=["tables", "sane_lists", "toc"]) + "\n</div>\n",
        "../"), encoding="utf-8")

    build_exports.build(out / "downloads")
    (out / "downloads" / "index.html").write_text(page(
        "Download the parts", "The parts of Plasmidpedia as feature libraries for SnapGene, Benchling, Geneious, ApE and pLannotate, and from Python.",
        (TEMPLATES / "downloads.html").read_text(encoding="utf-8").replace("{{N_PARTS}}", f"{len(manifest['parts']):,}"), "../", here="downloads"), encoding="utf-8")

    by_slug = {p["slug"]: p for p in manifest["parts"]}
    pages = ["", "about/", "contribute/", "contribute/example/", "privacy/", "downloads/", "format/", "annotation-rules/", "annotate/", "parts/", "origins/", *contributor_pages(out, names)] + [f"parts/{s}/" for s in by_slug]
    for c in manifest.get("collections", []):
        d = out / "collections" / c["id"]
        d.mkdir(parents=True, exist_ok=True)
        members = [by_slug[m] for m in c["members"] if m in by_slug]
        (d / "index.html").write_text(collection_page(c, members, COLLECTIONS[c["id"]].get("description", "")), encoding="utf-8")
        pages.append(f"collections/{c['id']}/")
    for old, (t, filter_id, kind) in NOW_A_FILTER.items():
        label = next(s["label"] for s in PART_TYPES[t]["subtypes"] if s["id"] == kind)
        d = out / "collections" / old
        d.mkdir(parents=True)
        (d / "index.html").write_text(moved_page("../../parts/?" + urlencode({"t": t, filter_id: label}), f"{PART_TYPES[t]['label']}: {label}", "These parts are now at"), encoding="utf-8")
    (out / "parts" / "index.html").write_text(browse_page(manifest), encoding="utf-8")
    (out / "origins").mkdir()
    shutil.copyfile(ROOT / "papers.json", out / "papers.json")
    (out / "stories.json").write_text(json.dumps(stories_file(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (out / "origins" / "index.html").write_text(page(
        "Compatibility of plasmid origins", "A table of plasmid origins of replication: which are compatible, their copy numbers and incompatibility groups, with sources.",
        origin_table.body(origin_table.load(), by_slug, load_hosts(), copy_numbers), "../", band="origin", here="browse"), encoding="utf-8")
    (out / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "".join(f"<url><loc>{E(SITE_URL + p)}</loc></url>\n" for p in pages) + "</urlset>\n", encoding="utf-8")

    # Bluesky reads this file to let the account use the address of the site as its name.
    (out / ".well-known").mkdir(exist_ok=True)
    (out / ".well-known" / "atproto-did").write_text(BLUESKY_DID, encoding="utf-8")

    n_bundle = build_annotate(out, manifest)

    print(f"site: index + {n} part pages + {len(retired)} retired + annotate page "
          f"({n_bundle} parts) -> {out}/")
    if not (out / "pyodide").exists():
        print("  the annotate page needs Pyodide: run python tools/fetch_pyodide.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
