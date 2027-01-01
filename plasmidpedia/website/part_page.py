"""The page of one part."""
from __future__ import annotations

import datetime
import functools
import json
import os
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from urllib.parse import urlencode

import markdown

from plasmidpedia.build import rdf
from plasmidpedia.build.catalog import BASE_IRI, load_hosts
from plasmidpedia.maintain import release
from plasmidpedia.model.part_types import PART_TYPES
from plasmidpedia.parts import part_file, part_files, read_part
from plasmidpedia.paths import DATA, ROOT
from plasmidpedia.website import source_text
from plasmidpedia.website.annotate import ENGINE
from plasmidpedia.website.claims import claim_html, copy_numbers, current_claims, linkify_source, reference_html
from plasmidpedia.website.layout import E, NAME, REPO, SITE_URL, link, page, sign, suggest_button, tlabel
from plasmidpedia.website.people import credit_html
from plasmidpedia.website.stories import common_name, story_html

COLLECTIONS = json.loads((DATA / "collections.json").read_text(encoding="utf-8"))
LONGEST_CLONING_SITE = 300     # bp; a longer one is a stuffer, and what matters is outside it


def _copy_html(p: dict) -> str:
    lines = "".join(
        f'<li><b>{E(c["copies"])}</b> {E(c["unit"])}, {E(", ".join(x for x in (c["plasmid"] + (" in " + c["host"] if c["host"] else ""), c["condition"]) if x))}'
        f' ({link(c["url"], E(c["source"]))})</li>' for c in copy_numbers(p))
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
        said = "; ".join(f'{how}{where}{":" if did else ""} ' + ", ".join(link(s["url"], E(s["name"])) for s in r["sources"] if s["tested"] is did)
                         for how, did in (("shown by experiment", True), ("according to", False)) if any(s["tested"] is did for s in r["sources"]))
        return f'<li>{name}<br><span class="src">{said}{". " + E(r["note"]) if r.get("note") else ""}</span></li>'

    def block(title, rows):
        if not rows:
            return ""
        li = [row(r) for r in rows]
        more = f'<details><summary>{len(li) - 6} more</summary><ul class="tlist">{"".join(li[6:])}</ul></details>' if len(li) > 7 else ""
        return f'<h3>{title}</h3><ul class="tlist">{"".join(li[:6] if more else li)}</ul>{more}'
    group = (f'<p>Incompatibility group: <b>{E(c["group"])}</b> ({link(c["group_source"]["url"], E(c["group_source"]["name"]))})</p>'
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
    return link(url + r.acc, E(source_text.name(r)))


def sourced_html(part: dict) -> str:
    """One plain sentence, the other records that carry the sequence, and the full text
    under Details (plasmidpedia/website/source_text.py reads the first two from the third)."""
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
        return f'<h2>Sequence source</h2>{sourced_html(part)}'
    closest = part.get("closest_deposit")
    near = f'<p>Closest record: {linkify_source(closest)}</p>' if closest else ""
    return ('<h2>Sequence source</h2><p>Not yet traced to a source. No public record found so far carries this exact sequence. '
            'Use it to find the element on a map, and check it against your own source before relying on it.</p>'
            f'{near}<p>Know where it comes from? <a href="{E(report_url(part))}" target="_blank" rel="noopener">Tell us</a>.</p>')


@functools.lru_cache(maxsize=1)
def cut_sites_of_parts() -> dict[str, list[dict]]:
    """The restriction sites of each short cloning site (plasmidpedia/website/cut_sites.py), found by the vendored engine."""
    parts = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    seqs = {}
    for p in parts:
        if p.get("part_type") == "cloning_site" and p.get("length", 0) <= LONGEST_CLONING_SITE:
            seqs[p["slug"]] = read_part(p["slug"])["sequence"]
    with tempfile.TemporaryDirectory() as tmp:
        zipfile.ZipFile(next(ENGINE.glob("*.whl"))).extractall(tmp)
        done = subprocess.run([sys.executable, "-W", "ignore", str(Path(__file__).with_name("cut_sites.py"))], input=json.dumps(seqs),
                              check=True, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": tmp})
    return json.loads(done.stdout)


def cut_table(seq: str, cuts: list[dict]) -> str:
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
    cuts = cut_sites_of_parts().get(part["slug"]) if part.get("part_type") == "cloning_site" else None
    j = json.dumps({**mol, "sites": cuts} if cuts else mol, separators=(",", ":")).replace("<", "\\u003c")
    told = '<p>Marked: the enzymes that cut this site once and recognize six bases or more. They may also cut elsewhere in your plasmid.</p>' if cuts else ""
    return (f'<h2>Sequence ({length_text(part)})</h2>{told}<div id="viewer" data-t="{part.get("part_type")}"><div class="pmap"></div><div class="pseq"></div>'
            f'<p class="pnote" aria-live="polite"></p><script type="application/json">{j}</script></div>' + (cut_table(mol["watson"], cuts) if cuts else ""))


def length_text(part: dict) -> str:
    n = part.get("length")
    return "" if n is None else f"{n:,} {'aa' if part.get('kind') == 'protein' else 'bp'}"


def doc_html(slug: str, desc: str = "") -> str:
    """The part's written page (<slug>.md): origin, properties, use.
    Its title and reference list are left out, as the page already shows both, and so
    is its opening paragraph when the page opens with the description already."""
    part = part_file(slug)
    f = part and part.with_suffix(".md")
    if not f or not f.exists():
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
    recs = {d["slug"]: d for d in (json.loads(f.read_text(encoding="utf-8")) for f in part_files())}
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
def _released() -> tuple[str, dict[str, str]]:
    """The last release, and the parts in it with a fingerprint of their sequences (plasmidpedia/maintain/release.py)."""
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


def json_ld(data: dict) -> str:
    """Structured data for search engines and harvesters (schema.org)."""
    text = json.dumps({"@context": "https://schema.org", **data}, ensure_ascii=False).replace("</", "<\\/")
    return f'<script type="application/ld+json">{text}</script>\n'


def part_json_ld(part: dict, desc: str) -> str:
    """One part as a schema.org BioChemEntity (Protein for a protein), after the Bioschemas profiles."""
    files = f"{SITE_URL}parts/files/{part['slug']}"
    data = {"@type": "Protein" if part.get("kind") == "protein" else "BioChemEntity", "@id": f"{BASE_IRI}/part/{part['slug']}",
            "identifier": part["slug"], "name": part["name"], "url": f"{SITE_URL}parts/{part['slug']}/", "description": desc,
            "alternateName": part.get("synonyms") or None,
            "additionalType": f"http://purl.obolibrary.org/obo/{part['so_term'].replace(':', '_')}" if part.get("so_term") else None,
            "subjectOf": {"@type": "Dataset", "@id": BASE_IRI + "/", "name": NAME, "description": rdf.DESCRIPTION,
                          "license": "https://creativecommons.org/licenses/by/4.0/"}}
    return (json_ld({k: v for k, v in data.items() if v})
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
        ("Length", length_text(part)), ("Used for" if t == "tag" else "Kind", E(kinds)), ("Also called", E(", ".join(dict.fromkeys(also)))),
        ("Works in", E(", ".join(hosts[h]["label"] for h in part.get("hosts") or [] if h in hosts))),
        ("Regulated by", linked("regulated_by")), ("Regulates", linked("regulates")), ("Works with", linked("works_with")), ("Family", family)) if v)
    claims = [c for c in current_claims(part) if c.get("type") != "copy_number"]
    replaced = [c for c in part.get("functional_claims") or [] if c.get("superseded_by")]
    old = (f'<details><summary>{len(replaced)} earlier wording{"s" * (len(replaced) > 1)} that a check replaced</summary>'
           + "".join(claim_html(c) for c in replaced) + "</details>") if replaced else ""
    known = f'<h2>Characterization</h2>{"".join(claim_html(c) for c in claims)}{old}' if claims or old else ""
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
<h2>Files</h2><p>{files}{", " + link(f"https://www.uniprot.org/uniprotkb/{uni}", "UniProt") if uni else ""}</p>
{_cite_html(part)}
<h2>Something wrong, or missing?</h2>
<p>One sentence is enough. Every suggestion is checked against its source before it is merged. If yours is used, your name goes on this page if you wish.</p>
<p class="acts">{suggest_button("Suggest an edit", cls="btn", suggest="part", part=slug, name=name, file=file)}
<noscript><a class="btn" href="{E(report_url(part))}">Open an issue on GitHub</a></noscript></p>{credit_html(slug)}</div>
<div>{_source_html(part)}{doc_html(slug, part.get("description") or "")}{known}
{f'<h2>References</h2><ul class="tlist">{"".join(reference_html(r) for r in refs)}</ul>' if refs else ""}</div>
</div>"""
    return page(part.get("display_name") or name, desc, body, root, band=t, head=part_json_ld(part, desc), card=f"parts/{part['slug']}/card.png",
                scripts=f'<script src="{root}assets/seqmake-part-view.js"></script>\n<script src="{root}assets/part.js"></script>\n')
