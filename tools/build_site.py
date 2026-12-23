#!/usr/bin/env python3
"""Static-site generator: the index, part pages and annotate page.

The site is the redesign (proposals/site-redesign/), promoted to production:
  * ``site/index.html``            — the browse/search/filter SPA; cards LINK to the
                                     static part pages (no in-page drawer).
  * ``site/parts/<slug>/index.html`` — a static part page in the same design: header +
                                     meta, the embedded ``seqmake-part-view`` widget, the
                                     full functional claims (confidence / usefulness /
                                     verification-status badges, source quote + link),
                                     references, and downloads. Server-rendered HTML at the
                                     SAME URL the live w3id IRIs + agent-layer index.json
                                     already point to (``…/parts/<slug>/``).
  * ``site/assets/site.css``       — the shared design (extracted from the prototype).
  * ``site/assets/seqmake-part-view.js`` — the vendored viewer widget.
  * ``site/parts_index.json``      — the browse index (also used by external consumers).

Reads ``catalog.json`` (the manifest build_catalog.py emits) for everything except the
widget's sequence/features, which come from each part's ``.gb`` via ``build_molecule_json``.
Run AFTER ``build_catalog.py`` (it produces catalog.json + the parts/files/ downloads).

Usage:  python tools/build_site.py  [--out site]
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import html
import json
import re
import shutil
from urllib.parse import urlencode
from pathlib import Path

import markdown

from build_catalog import build_molecule_json, load_hosts  # the real widget contract
from fetch_pyodide import VERSION as PYODIDE_VERSION, compile_archive
from part_categories import CATEGORIES, category_for, category_label, chip_label

ROOT = Path(__file__).resolve().parent.parent
# The production SPA template (a copy of the proposals/site-redesign prototype; production
# must not depend on a proposals/ file). Its <style> is extracted to assets/site.css at build.
TEMPLATE = ROOT / "tools" / "site_templates" / "index.html"
WIDGET = ROOT / "docs" / "assets" / "seqmake-part-view.js"
# Self-hosted fonts (SIL OFL 1.1): no page fetches from a font CDN, so visitors'
# IPs never reach Google.
FONTS = ROOT / "docs" / "assets" / "fonts"
FILES_SRC = ROOT / "docs" / "parts" / "files"   # build_catalog.py emits the downloads here
# The annotation page (site/annotate/): its template, script and worker, and the
# vendored engine wheel (tools/vendor_annotate_wheel.py). Pyodide itself is put
# into site/pyodide/ by tools/fetch_pyodide.py, run after this script.
ANNOTATE_SRC = ROOT / "tools" / "site_templates" / "annotate"
ANNOTATE_WHEEL = ROOT / "docs" / "assets" / "annotate"
E = html.escape


def _category(part: dict) -> str | None:
    """The part's browse category (tools/part_categories.py): the manifest's
    ``category``, or derived from its SO term and feature key."""
    return part.get("category") or category_for(part.get("so_term"), part.get("feature_type"))


def tlabel(part: dict) -> str:
    """The short type chip of a part: specific where its SO term says more than
    its category (IRES, polyA signal, oriT), else the category's singular."""
    return chip_label(part.get("so_term"), _category(part), part.get("so_name"))


def cat_var(cat: str | None) -> str:
    """The CSS colour variable of a category (defined in the site template)."""
    return f"var(--c-cat-{cat or 'other'})"


# ---------------------------------------------------------------- part page

def _src_link(s: dict) -> str:
    if not s:
        return ""
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid")
           else f"https://doi.org/{s['doi']}" if s.get("doi") else s.get("url", ""))
    lab = (f"PMID {s['pmid']}" if s.get("pmid")
           else f"doi:{s['doi']}" if s.get("doi") else "source")
    loc = ", ".join(x for x in (s.get("figure"), s.get("table"), s.get("page")) if x)
    a = f'<a href="{E(url)}" target="_blank" rel="noopener">{E(lab)}</a>' if url else E(lab)
    return a + (f" · {E(loc)}" if loc else "")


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


def _copy_row(p: dict) -> str:
    lines = "".join(
        f'<li><b>{E(c["copies"])}</b> {E(c["unit"])} · {E(", ".join(x for x in (c["plasmid"] + (" in " + c["host"] if c["host"] else ""), c["condition"]) if x))}'
        f' ({_a(c["url"], E(c["source"]))})</li>' for c in copy_numbers(p))
    return (f'<ul class="copies">{lines}</ul><div class="cnote">Measured on the plasmid named: another plasmid '
            'with this origin can differ.</div>') if lines else ""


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
        return f'<span class="cbadge cc" title="A second agent read the cited {what} and found it supports this">✓ checked against the {what}</span>'
    if is_corrected(c):
        return f'<span class="cbadge cc" title="A second agent read the cited {what} and corrected the claim to what it says">✎ corrected from the {what}</span>'
    if st == "flagged":
        return '<span class="cbadge fl" title="A second agent read the cited source: it supports this only in part, or has been superseded">⚑ partly supported</span>'
    if st == "sources-pending" and what == "abstract":
        return '<span class="cbadge sp" title="The abstract does not settle this claim, and the full text could not be read">full text not read yet</span>'
    if st == "sources-pending" and c.get("source_read") == "full_text":
        return '<span class="cbadge sp" title="A review supports this; the original paper has not been read">supported by a review</span>'
    if st == "sources-pending":
        return '<span class="cbadge sp" title="The cited source could not be read yet">source not read yet</span>'
    return '<span class="cbadge pd" title="No second agent has checked this against the cited source yet">not checked yet</span>'


def _claim_html(c: dict) -> str:
    conf = (f'<span class="cbadge cf-{E(c["confidence"])}">{E(c["confidence"])} confidence</span>'
            if c.get("confidence") else "")
    use = (f'<span class="cbadge us">★ {E(c["usefulness"])} usefulness</span>'
           if c.get("usefulness") else "")
    src = c.get("source", {})
    # only words taken from the source go in quotation marks; a "catalog-doc" passage is ours
    q = ("" if not src.get("quote") else
         f'<div class="cl-quote own">Our summary: {E(src["quote"])}</div>'
         if src.get("quote_source") == "catalog-doc" else
         f'<div class="cl-quote">“{E(src["quote"])}”</div>')
    cm = (f'<div class="cl-quote" style="font-style:normal;border-color:var(--gold)">⚠ {E(c["comment"])}</div>'
          if c.get("comment") else "")
    ctype = E((c.get("type") or "").replace("_", " "))
    return (f'<div class="claimcard">'
            f'<div class="cl-top"><span class="typechip">{ctype}</span>'
            f'{conf}{use}{_status_badge(c)}</div>'
            f'<p class="cl-label">{E(c.get("label",""))}</p>{q}{cm}'
            f'<div class="cl-src">{_src_link(c.get("source", {}))}</div></div>')


def _ref_html(r: dict) -> str:
    doi = None
    m = re.search(r"doi:(\S+)", r.get("comment", "") or "")
    if m:
        doi = m.group(1)
    pmid = r.get("pubmed_id") or r.get("pmid")
    url = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid
           else f"https://doi.org/{doi}" if doi else "")
    link = f' <a href="{E(url)}" target="_blank" rel="noopener">{("PMID " + E(pmid)) if pmid else "link"}</a>' if url else ""
    bits = "".join(x for x in (
        f' — {E(r["authors"])}' if r.get("authors") else "",
        f' · {E(r["journal"])}' if r.get("journal") else "") )
    return f'<div class="refitem"><span class="rt">{E(r.get("title",""))}</span>{bits}{link}</div>'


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
    r"|(?P<nuc>\b(?:[A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8}|[A-Z]{4}\d{8,10}|(?:NC|NZ|NG|NM|NR|NT|NW|AC)_\d{6,9})(?:\.\d+)?\b)")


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


REPO = "https://github.com/dbikard/seqmake-parts"


def _masthead(toggle: bool = False, root: str = "../../") -> str:
    """The index page's masthead, for a page below the site root (``root`` is the
    relative path back to it: ``../../`` from parts/<slug>/)."""
    btn = ('<button class="iconbtn" id="themeToggle" aria-label="Toggle dark mode" '
           'title="Toggle theme">◑</button>') if toggle else ""
    return ('<header class="masthead"><div class="row">'
            f'<a class="wordmark" href="{root}"><b>SeqMake</b><span class="div"></span>'
            '<small>Parts&nbsp;·&nbsp;Knowledge&nbsp;Base</small></a><div class="spacer"></div>'
            f'<a class="navlink keep" href="{root}">Browse</a>'
            f'<a class="navlink keep" href="{root}annotate/">Annotate</a>'
            f'<a class="navlink" href="{root}#contribute">Contribute</a>'
            f'<a class="navlink" href="{REPO}">GitHub</a>{btn}'
            '</div><div class="ladder"></div></header>')


def suggest_button(label: str, **about: str) -> str:
    """Opens the suggestion form (suggest.js) on what the button is next to."""
    data = " ".join(f'data-{k}="{E(v)}"' for k, v in about.items() if v)
    return f'<button type="button" class="sugbtn" {data}>{label}</button>'


def report_url(part: dict) -> str:
    """A new-issue link that names the part, for readers without scripts."""
    return f"{REPO}/issues/new?" + urlencode({
        "title": f"[{part['slug']}] ",
        "body": f"### Part\n\n{part['slug']}\n\n### What is wrong, or missing\n\n\n\n### How do we know?\n\n",
    })


def _source_html(part: dict) -> str:
    """The 'Sequence source' section: the deposit the sequence was taken from, or,
    for an unsourced part, what is known and an invitation to name the deposit."""
    if part.get("sourced"):
        return ('<div class="dsec">Sequence source</div>'
                '<div class="srcbox ok"><div class="srchead">'
                '<span class="srcbadge ok">≡ Traced to its source</span></div>'
                f'<p>{linkify_source(part.get("sequence_source", ""))}</p></div>')
    closest = part.get("closest_deposit")
    near = (f'<p><span class="dk">Closest deposit</span> {linkify_source(closest)}</p>'
            if closest else "")
    return ('<div class="dsec">Sequence source</div>'
            '<div class="srcbox no"><div class="srchead">'
            '<span class="srcbadge no">○ Not yet traced to a source</span></div>'
            '<p>No public record found so far carries this exact sequence. Use it to find '
            'the element in a map, and check it against your own source before relying on it.</p>'
            f'{near}<p>Know where it comes from? '
            f'<a href="{E(report_url(part))}" target="_blank" rel="noopener">Tell us</a>.</p></div>')


def _mol_mount(mol: dict | None) -> str:
    if not mol:
        return ""
    j = json.dumps(mol, separators=(",", ":")).replace("<", "\\u003c")
    return ('<div class="partview"><div data-part-view data-height="380">'
            f'<script type="application/json">{j}</script></div></div>')


def story_html(slug: str) -> str:
    """Where the part came from, for a part that has a story (stories/*.json)."""
    out = []
    for s in map(public_story, load_stories()):
        if slug in s["applies_to"]:
            src = ", ".join(_a(x["url"], E(x["label"])) for x in s["sources"])
            orig = f'Original paper: {E(s["original"]["citation"])}. ' if s["original"] else ""
            out.append(f'<div class="dsec">Where it came from</div><div class="story"><h2>{E(s["hook"])}</h2>'
                       f'<p>{E(s["text"])}</p><p class="ssrc">{orig}Sources: {src}</p>'
                       + suggest_button("Suggest an improvement", suggest="text", part=slug, field="story",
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
    return f'<div class="dsec">In detail</div><div class="prose">{body}</div>'


def part_page(part: dict, mol: dict | None, css_href: str, asset_dir: str) -> str:
    slug, name = part["slug"], part["name"]
    kind = part.get("kind")
    length = part.get("length")
    length_lbl = (f"{length} {'aa' if kind == 'protein' else 'bp'}" if length is not None else "—")
    base = f"https://dbikard.github.io/seqmake-parts/parts/{slug}/"
    srcbadge = ('<span class="badge val" title="Sequence taken from a named public source">'
                '<span class="seal">≡</span>Sourced</span>' if part.get("sourced") else
                '<span class="badge cand" title="No public source yet known to carry this exact sequence">'
                '<span class="seal"></span>Unsourced</span>')
    mk = (f' <span class="mk" title="Resistance it confers">({E(part["marker"])})</span>'
          if part.get("marker") else "")
    hosts = load_hosts()
    host_lbl = ", ".join(hosts[h]["label"] for h in part.get("hosts") or [] if h in hosts)
    n_refs = len(part.get("references", []) or [])
    meta = "".join(f"<span>{E(x)}</span>" for x in (
        tlabel(part), part.get("so_term") or "", length_lbl,
        "protein" if kind == "protein" else "dsDNA", part.get("source_accession") or "",
        f"{n_refs} reference{'' if n_refs == 1 else 's'}") if x)

    def _names(key):
        out = []
        for r in part.get(key, []) or []:
            out.append(r.get("name") if isinstance(r, dict) else r)
        return ", ".join(E(x) for x in out if x)

    def _row(k, v):
        return f'<div class="drow2"><div class="dk">{k}</div><div>{v}</div></div>' if v else ""

    syn = ("".join(f"<span>{E(s)}</span>" for s in part.get("synonyms", []) or []))
    syn = f'<div class="drow2"><div class="dk">Synonyms</div><div class="synlist">{syn}</div></div>' if syn else ""
    claims = current_claims(part)
    replaced = [c for c in part.get("functional_claims") or [] if c.get("superseded_by")]
    old_html = (f'<details class="oldclaims"><summary>{len(replaced)} earlier wording{"s" * (len(replaced) > 1)} '
                'that a check replaced</summary>' + "".join(_claim_html(c) for c in replaced) + "</details>") if replaced else ""
    claims_html = (f'<div class="dsec">Sourced claims · {len(claims)}</div>'
                   + "".join(_claim_html(c) for c in claims) + old_html) if claims else (
        '<div class="dsec">Sourced claims</div>'
        '<p style="color:var(--ink-faint);font-style:italic">No structured functional claims yet — see the references.</p>')
    refs = part.get("references", []) or []
    refs_html = (f'<div class="dsec">References</div>' + "".join(_ref_html(r) for r in refs)) if refs else ""
    uni = part.get("uniprot_import", {}).get("accession") if isinstance(part.get("uniprot_import"), dict) else None
    desc = lede(part)
    common = common_name(part)
    cvar = cat_var(_category(part))
    collections = ", ".join(f'<a href="../../collections/{E(c)}/">{E(COLLECTIONS.get(c, {}).get("name", c))}</a>'
                            for c in part.get("collections") or [])
    return f"""<!doctype html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{E(part.get("display_name") or name)} — SeqMake Parts</title>
<meta name="description" content="{E(desc[:180])}">
<link rel="stylesheet" href="{css_href.replace('site.css', 'fonts/fonts.css')}">
<link rel="stylesheet" href="{css_href}">
</head>
<body>
{_masthead(toggle=True)}
<section class="detail" id="detail">
  <div class="dwrap" style="--type:{cvar}">
    <a class="backbtn" href="../../">← Back to catalog</a>
    <div class="dtop"><span class="typechip">{E(tlabel(part))}</span>{srcbadge}</div>
    <h1 class="dt">{E(name)}{mk}</h1>
    {f'<p class="dcommon">{E(common)}</p>' if common and common.lower() != name.lower() and common != part.get("marker") else ''}
    <div class="dmeta">{meta}</div>
    {f'<p class="dlede">{E(desc)}</p>' if desc else ''}
    {suggest_button("Suggest an improvement", suggest="text", part=slug, name=name, field="description",
                    file=f"parts/{part.get('status')}/{slug}.json", now=desc)}
    {story_html(slug)}
    {_mol_mount(mol)}
    {_row("Copy number", _copy_row(part))}{syn}{_row("Category", E(category_label(_category(part), part.get("so_name"))))}{_row("Works in", E(host_lbl))}{_row("Collection", collections)}{_row("Regulated by", _names("regulated_by"))}{_row("Regulates", _names("regulates"))}
    {doc_html(slug, part.get("description") or "")}
    {_source_html(part)}
    {claims_html}{refs_html}
    <div class="dsec">Get this part</div>
    <div class="dlbtns">
      <a class="dlbtn" href="../files/{slug}.gb">⬇ GenBank</a>
      <a class="dlbtn" href="../files/{slug}.fasta">⬇ FASTA</a>
      <a class="dlbtn" href="../files/{slug}.ttl">⬇ RDF</a>
      <a class="dlbtn" href="../files/{slug}.json">↗ JSON record</a>
      {f'<a class="dlbtn" href="https://www.uniprot.org/uniprotkb/{E(uni)}" target="_blank" rel="noopener">↗ UniProt</a>' if uni else ''}
    </div>
    <div class="dsec">Something wrong, or missing?</div>
    <p class="reportline">A wrong sequence, position, name or citation, or something useful this page should say:
      one sentence is enough. Every suggestion is checked against its source before it is merged.</p>
    <div class="dlbtns">{suggest_button("Suggest an improvement", suggest="part", part=slug, name=name,
                                        file=f"parts/{part.get('status')}/{slug}.json")}
      <noscript><a class="dlbtn" href="{E(report_url(part))}">Open an issue on GitHub</a></noscript></div>
  </div>
</section>
<script>/* a phone has no room for the details beside the sequence, and the page gives them anyway */
const narrowView=innerWidth<600?document.querySelector("[data-part-view]"):null;if(narrowView)narrowView.removeAttribute("data-part-view");</script>
<script src="{asset_dir}/seqmake-part-view.js"></script>
<script>if(narrowView)SeqmakePartView.mount(narrowView,JSON.parse(narrowView.querySelector("script").textContent),{{height:380,panels:["sequence"]}});</script>
<script src="{asset_dir}/suggest.js"></script>
<script>
(function(){{const KEY="seqmake-parts-theme";try{{const t=localStorage.getItem(KEY);if(t)document.documentElement.setAttribute("data-theme",t);}}catch(e){{}}
document.getElementById("themeToggle").onclick=function(){{const c=document.documentElement.getAttribute("data-theme");const n=c==="dark"?"light":"dark";document.documentElement.setAttribute("data-theme",n);try{{localStorage.setItem(KEY,n);}}catch(e){{}}}};}})();
</script>
</body>
</html>
"""


# ---------------------------------------------------------------- index page

def index_data(parts: list[dict]) -> dict:
    """Lightweight browse index — the fields the SPA grid/facets/search use (no
    per-claim prose / sequence; those live on the part pages)."""
    def tf(p):
        return [r.get("name") if isinstance(r, dict) else r for r in (p.get("regulated_by") or [])]
    out = []
    for p in parts:
        fcs = current_claims(p)
        out.append({
            "name": p["name"], "mk": p.get("marker") or "", "slug": p["slug"],
            "type": p.get("feature_type"), "cat": _category(p), "chip": tlabel(p), "hosts": p.get("hosts") or [],
            "so_name": p.get("so_name"), "so_term": p.get("so_term"), "kind": p.get("kind"),
            "status": p.get("status"), "documented": bool(p.get("documented")),
            "len": p.get("length"), "aa": p.get("protein_length_aa"),
            "syn": p.get("synonyms", []) or [], "desc": lede(p),
            "cols": [c.get("name") if isinstance(c, dict) else c for c in (p.get("collections") or [])],
            "acc": p.get("source_accession") or "",
            "src": bool(p.get("sourced")),
            "tf": [x for x in tf(p) if x],
            "regs": [r.get("name") if isinstance(r, dict) else r for r in (p.get("regulates") or [])],
            "nclaims": len(fcs), "claim_types": sorted({c.get("type") for c in fcs if c.get("type")}),
            "nrefs": len(p.get("references", []) or []),
            "uniprot": (p.get("uniprot_import") or {}).get("accession"),
        })
    return out


def extract_css(template_html: str) -> str:
    return re.search(r"<style>(.*?)</style>", template_html, re.S).group(1).strip() + "\n"


def build_index_html(template_html: str, manifest: dict, css_href: str) -> tuple[str, dict]:
    """Adapt the SPA template: external CSS, injected browse data, cards LINK to the
    static part pages."""
    html_src = template_html
    data = {
        "meta": {k: manifest.get(v) for k, v in {
            "n_parts": "n_parts", "n_validated": "n_validated", "n_candidate": "n_candidate",
            "n_documented": "n_documented", "n_sourced": "n_sourced",
            "n_claims": "n_functional_claims"}.items()},
        "types": _types_list(manifest),
        "hosts": _hosts_list(manifest),
        "collections": manifest.get("collections", []),
        "parts": index_data(manifest["parts"]),
    }
    payload = "window.CATALOG = " + json.dumps(data, separators=(",", ":")) + ";"

    # the search button names the live part count
    html_src = html_src.replace("Search parts, synonyms", f"Search {manifest['n_parts']} parts, synonyms")
    # external stylesheet
    html_src = re.sub(r"<style>.*?</style>",
                      f'<link rel="stylesheet" href="{css_href}">', html_src, flags=re.S)
    claims = [c for p in manifest["parts"] for c in current_claims(p)]
    html_src = html_src.replace("{{N_CLAIMS}}", str(len(claims))).replace(
        "{{N_CONFIRMED}}", str(sum(map(is_confirmed, claims)))).replace(
        "{{N_CORRECTED}}", str(sum(map(is_corrected, claims))))
    # inject the browse data in place of the data.js file
    html_src = html_src.replace('<script src="data.js"></script>', f"<script>{payload}</script>")
    return html_src, data


def _types_list(manifest: dict) -> list[dict]:
    """The browse facet: one entry per display category (tools/part_categories.py),
    in the categories' order, with part counts. ``type`` is the category id the
    SPA filters on and ``label`` its plural name."""
    order = {c: i for i, c in enumerate(CATEGORIES)}
    types: dict[str, dict] = {}
    for p in manifest["parts"]:
        c = _category(p)
        e = types.setdefault(c, {"type": c, "label": category_label(c, p.get("so_name")),
                                 "total": 0, "validated": 0})
        e["total"] += 1
        if p.get("status") == "validated":
            e["validated"] += 1
    return sorted(types.values(), key=lambda e: (order.get(e["type"], len(order)), e["label"]))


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


def retired_page(entry: dict, names: dict[str, str], css_href: str) -> str:
    """The page served at a retired part's permanent IRI (``…/parts/<slug>/``):
    what it was, when and why it was retired, and the part that replaced it."""
    slug, name = entry["slug"], entry["name"]
    new = entry.get("replaced_by")
    repl = (f'<p class="dlede"><strong>Replaced by:</strong> '
            f'<a href="../{E(new)}/">{E(names.get(new, new))}</a></p>') if new else ""
    return f"""<!doctype html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{E(name)} (retired) — SeqMake Parts</title>
<meta name="description" content="{E(entry['reason'][:180])}">
<meta name="robots" content="noindex">
<link rel="stylesheet" href="{css_href.replace('site.css', 'fonts/fonts.css')}">
<link rel="stylesheet" href="{css_href}">
</head>
<body>
{_masthead()}
<section class="detail" id="detail" data-slug="{E(slug)}">
  <div class="dwrap" style="--type:var(--c-cat-other)">
    <a class="backbtn" href="../../">← Back to catalog</a>
    <div class="dtop"><span class="badge cand"><span class="seal"></span>Retired {E(entry['retired'])}</span></div>
    <h1 class="dt">{E(name)}</h1>
    <p class="dlede">This part is no longer in the catalog. {E(entry['reason'])}</p>
    {repl}
    <div class="dsec">Permanent identifier</div>
    <p><code>{E(entry['iri'])}</code> stays resolvable and is not reused for another part.</p>
  </div>
</section>
</body>
</html>
"""


COLLECTIONS = json.loads((ROOT / "collections.json").read_text(encoding="utf-8"))
SITE_URL = "https://dbikard.github.io/seqmake-parts/"


def _plain_page(title: str, desc: str, body: str, root: str) -> str:
    """A page of text and links in the part pages' style, readable without JavaScript."""
    return f"""<!doctype html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{E(title)} — SeqMake Parts</title>
<meta name="description" content="{E(desc[:180])}">
<link rel="stylesheet" href="{root}assets/fonts/fonts.css">
<link rel="stylesheet" href="{root}assets/site.css">
</head>
<body>
{_masthead(root=root)}
<section class="detail" id="detail">
  <div class="dwrap">
    <a class="backbtn" href="{root}">← Back to catalog</a>
    <h1 class="dt">{E(title)}</h1>
{body}
  </div>
</section>
</body>
</html>
"""


def _part_lines(parts: list[dict], root: str) -> str:
    """One line per part: its name, linked, and the first sentence about it."""
    return '<ul class="partlist">' + "".join(
        f'<li><a href="{root}parts/{E(p["slug"])}/">{E(p.get("display_name") or p["name"])}</a>'
        f' <span>{E(_first_sentence(lede(p), 160))}</span></li>' for p in parts) + "</ul>"


def collection_page(col: dict, parts: list[dict], description: str) -> str:
    """The page a collection's permanent IRI (``…/collection/<id>``) redirects to."""
    links = "".join(f'<li><a href="{E(r["url"])}" target="_blank" rel="noopener">{E(r["title"])}</a></li>'
                    for r in col.get("resources") or [] if r.get("url"))
    refs = "".join(_ref_html(r) for r in col.get("references") or [])
    return _plain_page(col["name"], description, f"""    <p class="dlede">{E(description)}</p>
    <div class="dsec">Parts · {len(parts)}</div>{_part_lines(parts, "../../")}
    {f'<div class="dsec">References</div>{refs}' if refs else ''}
    {f'<div class="dsec">Links</div><ul>{links}</ul>' if links else ''}""", "../../")


def all_parts_page(parts: list[dict]) -> str:
    """Every part as a plain link, by category: the list search engines and readers
    without JavaScript can follow."""
    groups: dict[str, list[dict]] = {}
    for p in sorted(parts, key=lambda p: p["name"].lower()):
        groups.setdefault(category_label(_category(p), p.get("so_name")), []).append(p)
    body = "".join(f'<div class="dsec">{E(g)} · {len(ps)}</div>{_part_lines(ps, "../")}' for g, ps in sorted(groups.items()))
    return _plain_page("All parts", f"All {len(parts)} parts of the catalog, by category.", body, "../")


# ---------------------------------------------------------------- annotate page

def catalog_bundle(manifest: dict) -> dict:
    """The catalog the page annotates against: every part's GenBank file, in one
    JSON document the worker writes into Pyodide's file system."""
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


def page_notes(slug: str) -> dict:
    """What page_notes.json holds on a part: what its replicon needs, its known forms, its host in words."""
    if not _NOTES:
        _NOTES.update(json.loads((ROOT / "page_notes.json").read_text(encoding="utf-8")))
    found = {"needs": _NOTES["needs"].get(slug), "forms": _NOTES["forms"].get(slug), "host_name": _NOTES["host_names"].get(slug),
             "lacks": _NOTES["auxotrophs"].get(slug),
             "numbering": _NOTES.get("numbering", {}).get(slug, {}).get("offsets")}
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
    return {k: [{x: y for x, y in n.items() if x != "quote"} for n in v] if k == "needs" else v for k, v in found.items() if v}


_NOTES: dict = {}
_NAMED: dict = {}


def part_card(p: dict) -> dict:
    """What the annotate page shows when a visitor points at a part: its common
    names and the facts that say what it is."""
    syn = [s for s in (p.get("synonyms") or []) if s != p["name"]]
    length = p.get("length")
    unit = "aa" if p.get("kind") == "protein" else "bp"
    coding = p.get("feature_type") in ("CDS", "protein_domain")
    return {"name": p["name"], "synonyms": syn[:6], "all_names": syn, "type": tlabel(p),
            "length": f"{length} {unit}" if length is not None else "",
            "bp": (length or 0) * (3 if p.get("kind") == "protein" else 1),
            "feature_type": p.get("feature_type"), "coding": coding,
            "category": _category(p) or "other", "mcs": p.get("so_term") == "SO:0001954" or p["slug"].startswith("MCS_"),
            "marker": p.get("marker") or "", **page_notes(p["slug"]),
            "common": common_name(p), "hosts": annotate_hosts(p.get("hosts") or []),
            "copies": copy_numbers(p), "status": p.get("status"), "sourced": bool(p.get("sourced")),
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
    for name in ("page.js", "worker.js", "sw.js", "annotate_page.py", "record.py", "compare.py", "facts.py", "naming.py", "genes.py", "stretches.py", "findings.py", "tidying.py", "insights.py", "design.py", "check.py", "example-pUC19.fasta"):
        shutil.copyfile(ANNOTATE_SRC / name, d / name)
    # The wheel's version moves only at a seqmake release, so its URL names the
    # commit it was built from, and the bundle's names its content: a new build
    # never reaches a visitor as a stale cached copy under the same URL.
    wheel_rel = f"wheels/{meta['commit'][:12]}/{meta['wheel']}"
    (d / wheel_rel).parent.mkdir(parents=True)
    # served compiled: the browser would otherwise compile the source at every visit
    (d / wheel_rel).write_bytes(compile_archive((ANNOTATE_WHEEL / meta["wheel"]).read_bytes()))
    bundle = catalog_bundle(manifest)
    text = json.dumps(bundle, separators=(",", ":"))
    bundle_rel = f"catalog-{hashlib.sha256(text.encode()).hexdigest()[:12]}.json"
    (d / bundle_rel).write_text(text, encoding="utf-8")
    (d / "config.json").write_text(json.dumps({
        "pyodide_dir": "../pyodide/", "wheel": wheel_rel,
        "catalog": bundle_rel}, indent=1) + "\n", encoding="utf-8")
    # the offline cache is per build: anything that changes what it holds renames it
    own = [d / "page.js", d / "worker.js", d / "sw.js", *sorted((out / "assets").glob("*.*"))]
    build = hashlib.sha256(b"".join(f.read_bytes() for f in own) + (d / "config.json").read_bytes() + (ROOT / "tools" / "fetch_pyodide.py").read_bytes()
                           + PYODIDE_VERSION.encode()).hexdigest()[:12]
    sw = (d / "sw.js").read_text(encoding="utf-8")
    (d / "sw.js").write_text(sw.replace("{{BUILD}}", build).replace("{{PYODIDE}}", PYODIDE_VERSION), encoding="utf-8")
    rel = bundle["release"]
    engine_version = meta["wheel"].split("-")[1]
    page = (ANNOTATE_SRC / "index.html").read_text(encoding="utf-8")
    for k, v in {
        "{{MASTHEAD}}": _masthead(toggle=True, root="../"),
        "{{N_PARTS}}": str(len(bundle["files"])),
        "{{WHEEL}}": E(wheel_rel),
        "{{ENGINE_VERSION}}": E(engine_version),
        "{{ENGINE_COMMIT}}": E(meta["commit"][:8]),
        "{{CATALOG_VERSION}}": E(f"release {rel}" if rel else "as of this build"),
        "{{PYODIDE_VERSION}}": PYODIDE_VERSION,
        "{{REPO}}": REPO,
    }.items():
        page = page.replace(k, v)
    if "{{" in page:
        raise SystemExit("annotate/index.html: unfilled placeholder " + page[page.index("{{"):][:40])
    (d / "index.html").write_text(page, encoding="utf-8")
    return len(bundle["files"])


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
    template_html = TEMPLATE.read_text(encoding="utf-8")

    # assets — site.css is the template's <style>, extracted once (single source)
    (out / "assets" / "site.css").write_text(extract_css(template_html), encoding="utf-8")
    if WIDGET.exists():
        shutil.copyfile(WIDGET, out / "assets" / "seqmake-part-view.js")
    shutil.copyfile(ROOT / "tools" / "site_templates" / "suggest.js", out / "assets" / "suggest.js")
    shutil.copytree(FONTS, out / "assets" / "fonts")

    # index
    index_html, data = build_index_html(template_html, manifest, "assets/site.css")
    (out / "index.html").write_text(index_html, encoding="utf-8")
    (out / "parts_index.json").write_text(json.dumps(data, separators=(",", ":")) + "\n",
                                          encoding="utf-8")

    # downloads (built by build_catalog.py)
    if FILES_SRC.exists():
        shutil.copytree(FILES_SRC, out / "parts" / "files")

    # one static page per part
    n = 0
    for p in manifest["parts"]:
        slug, status = p["slug"], p.get("status")
        gb = ROOT / "parts" / ("validated" if status == "validated" else "candidate") / f"{slug}.gb"
        try:
            mol = build_molecule_json(gb)
        except Exception:
            mol = None
        page = part_page(p, mol, "../../assets/site.css", "../../assets")
        d = out / "parts" / slug
        d.mkdir(parents=True, exist_ok=True)
        (d / "index.html").write_text(page, encoding="utf-8")
        n += 1

    # a retired part's permanent IRI still resolves: a page saying why it went
    names = {p["slug"]: p["name"] for p in manifest["parts"]}
    retired = manifest.get("retired", [])
    for r in retired:
        d = out / "parts" / r["slug"]
        d.mkdir(parents=True, exist_ok=True)
        (d / "index.html").write_text(retired_page(r, names, "../../assets/site.css"),
                                      encoding="utf-8")

    # a renamed part's old address leads to the new one
    for old, new in renamed_slugs().items():
        d = out / "parts" / old
        if not d.exists() and (out / "parts" / new).exists():
            d.mkdir()
            (d / "index.html").write_text(
                f'<!doctype html><html lang="en"><meta charset="utf-8"><title>{E(names.get(new, new))}</title>'
                f'<meta name="robots" content="noindex"><link rel="canonical" href="../{E(new)}/">'
                f'<meta http-equiv="refresh" content="0; url=../{E(new)}/">'
                f'<p>This part is now at <a href="../{E(new)}/">{E(names.get(new, new))}</a>.</p></html>\n', encoding="utf-8")

    by_slug = {p["slug"]: p for p in manifest["parts"]}
    pages = ["", "annotate/", "parts/"] + [f"parts/{s}/" for s in by_slug]
    for c in manifest.get("collections", []):
        d = out / "collections" / c["id"]
        d.mkdir(parents=True, exist_ok=True)
        members = [by_slug[m] for m in c["members"] if m in by_slug]
        (d / "index.html").write_text(collection_page(c, members, COLLECTIONS[c["id"]].get("description", "")), encoding="utf-8")
        pages.append(f"collections/{c['id']}/")
    (out / "parts" / "index.html").write_text(all_parts_page(manifest["parts"]), encoding="utf-8")
    (out / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "".join(f"<url><loc>{E(SITE_URL + p)}</loc></url>\n" for p in pages) + "</urlset>\n", encoding="utf-8")

    n_bundle = build_annotate(out, manifest)

    print(f"site: index + {n} part pages + {len(retired)} retired + annotate page "
          f"({n_bundle} parts) -> {out}/")
    if not (out / "pyodide").exists():
        print("  the annotate page needs Pyodide: run python tools/fetch_pyodide.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
