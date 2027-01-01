"""The page of one part."""
from __future__ import annotations

import datetime
import functools
import json
import re
from urllib.parse import urlencode

import markdown

from plasmidpedia.build import rdf
from plasmidpedia.model import releases, source
from plasmidpedia.model.addresses import BASE_IRI
from plasmidpedia.model.part_format import current, is_protein
from plasmidpedia.model.part_types import HOSTS, PART_TYPES
from plasmidpedia.parts import part_file
from plasmidpedia.paths import DATA
from plasmidpedia.website.layout import NAME, REPO, SITE_URL, E, link, page, sign, suggest_button, tlabel
from plasmidpedia.website.part_sequence import length_text, viewer
from plasmidpedia.website.people import credit_html
from plasmidpedia.website.related import related_html
from plasmidpedia.website.statements import copy_numbers, corrected, linkify_source, reference_html, statement_html
from plasmidpedia.website.stories import common_name, story_html

COLLECTIONS = json.loads((DATA / "collections.json").read_text(encoding="utf-8"))


def _copy_html(p: dict) -> str:
    lines = "".join(
        f'<li><b>{E(c["copies"])}</b> {E(c["unit"])}, {E(", ".join(x for x in (c["plasmid"] + (" in " + c["host"] if c["host"] else ""), c["condition"]) if x))}'
        f' ({link(c["url"], E(c["source"]))})</li>' for c in copy_numbers(p))
    return (f'<h2>Copy number</h2><ul class="copies">{lines}</ul><p class="src">Measured on the plasmid named: another plasmid '
            'with this origin can differ.</p>') if lines else ""


def _compatibility_html(p: dict, names: dict[str, str]) -> str:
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
        where = "" if r["host"] in ("e_coli", "bacteria") else f', in {E(HOSTS.get(r["host"], {}).get("label", r["host"]))}'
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
    return s[:1].upper() + s[1:] if re.match(r"[a-z]+\b(?!-)", s) else s            # a plasmid keeps its name: pMON93914


def sourced_html(part: dict) -> str:
    """One sentence on the record the sequence comes from, what else there is to say of it, and the other records that have it."""
    protein = is_protein(part)
    r, others = part["source"], part.get("other_records", [])
    named = lambda r: link(source.url(r["record"]), E(source.name(r["record"])))  # noqa: E731
    out = f"<p>{E(source.sentence(r, protein)).replace(E(source.name(r['record'])), named(r), 1)}</p>"
    if note := part.get("source_note"):
        out += f"<p>{linkify_source(note)}</p>"
    if others:
        rows = "".join(f'<tr><td>{"<br>".join(x for x in (E(_capital(o.get("title", ""))), named(o), E(source.where(o, protein))) if x)}</td>'
                       f'<td>{linkify_source(_capital(o["differs"])) if o.get("differs") else f"Same {'residues' if protein else 'bases'}"}</td></tr>' for o in others)
        out += ('<h3>Other records</h3><table class="recs"><thead><tr><th>Record</th>'
                f'<th>Compared with this part</th></tr></thead><tbody>{rows}</tbody></table>')
    return out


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


@functools.lru_cache(maxsize=1)
def _released() -> tuple[str, dict[str, str]]:
    """The last release, and the parts in it with a fingerprint of their sequences (plasmidpedia/model/releases.py)."""
    rel = releases.latest()
    return (rel or {}).get("version", ""), releases.released_parts()


def citation(part: dict) -> str:
    """How to cite a part: the release that holds this very sequence, or the day of this page if none does yet."""
    version, held = _released()
    today = datetime.date.today()
    when = f"release {version}" if version and held.get(part["slug"]) == releases.fingerprint(part) else f"{today.day} {today:%B %Y}"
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
    data = {"@type": "Protein" if is_protein(part) else "BioChemEntity", "@id": f"{BASE_IRI}/part/{part['slug']}",
            "identifier": part["slug"], "name": part["name"], "url": f"{SITE_URL}parts/{part['slug']}/", "description": desc,
            "alternateName": part.get("synonyms") or None,
            "additionalType": f"http://purl.obolibrary.org/obo/{part['role'].replace(':', '_')}" if part["role"] else None,
            "subjectOf": {"@type": "Dataset", "@id": BASE_IRI + "/", "name": NAME, "description": rdf.DESCRIPTION,
                          "license": "https://creativecommons.org/licenses/by/4.0/"}}
    return (json_ld({k: v for k, v in data.items() if v})
            + "".join(f'<link rel="alternate" type="{m}" href="{files}.{x}">\n' for x, m in (("json", "application/json"), ("ttl", "text/turtle"))))


def _facts_html(part: dict, names: dict[str, str]) -> str:
    """The table beside the sequence. A row without a value is left out."""
    def plain(x):
        return x.replace("_", " ").lower()

    def linked(others):
        return ", ".join(f'<a href="../{E(o["slug"])}/">{E(o["name"])}</a>' if o["slug"] in names else E(o["name"]) for o in others)

    t, known = part["type"], (plain(part["name"]), plain(part.get("marker") or ""))
    also = dict.fromkeys(x for x in (common_name(part), *part.get("synonyms", [])) if x and plain(x) not in known)
    kinds = [s["label"] for s in PART_TYPES.get(t, {}).get("subtypes", ()) if s["id"] in part.get("subtypes", [])]
    rows = {
        "Length": length_text(part),
        "Molecular weight": f'{part["mass_kda"]} kDa, calculated' if "mass_kda" in part else "",
        "Used for" if t == "tag" else "Kind": E(", ".join(kinds)),
        "Also called": E(", ".join(also)),
        "Works in": E(", ".join(HOSTS[h]["label"] for h in part.get("hosts", []))),
        "Regulated by": linked(part.get("regulated_by", [])),
        "Regulates": linked(part.get("regulates", [])),
        "Works with": linked(part.get("works_with", [])),
        "Family": ", ".join(f'<a href="../../collections/{E(c)}/">{E(COLLECTIONS[c]["name"])}</a>' for c in part.get("collections", [])),
    }
    return '<dl class="facts">' + "".join(f"<div><dt>{k}</dt><dd>{v}</dd></div>" for k, v in rows.items() if v) + "</dl>"


def _known_html(part: dict) -> str:
    """What was measured or shown of the part, each with its source. Copy numbers have a place of their own."""
    said = [s for s in current(part) if s["type"] != "copy_number"]
    replaced, correct = [s for s in part["statements"] if s.get("replaced_by")], corrected(part)
    old = (f'<details><summary>{len(replaced)} earlier wording{"s" * (len(replaced) > 1)} that a check replaced</summary>'
           + "".join(statement_html(s, s["id"] in correct) for s in replaced) + "</details>") if replaced else ""
    return f'<h2>Characterization</h2>{"".join(statement_html(s, s["id"] in correct) for s in said)}{old}' if said or old else ""


def part_page(part: dict, mol: dict | None, names: dict[str, str] | None = None) -> str:
    """A part, given as its entry in catalog.json: what it is, its history, its sequence with the sub-features on it, what is known about it and from where."""
    slug, name, t, root = part["slug"], part["name"], part["type"], "../../"
    names = names or {}
    file = f"parts/{slug}.json"
    marker = f' <small title="The resistance it gives">({E(part["marker"])})</small>' if part.get("marker") else ""
    desc = lede(part)
    refs = part.get("references") or []
    uni = part.get("uniprot_import", {}).get("accession")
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
<div>{story_html(slug)}{viewer(part, mol)}</div>
<div class="side">{_facts_html(part, names)}{_copy_html(part)}{_compatibility_html(part, names)}{related_html(slug, names)}
<h2>Files</h2><p>{files}{", " + link(f"https://www.uniprot.org/uniprotkb/{uni}", "UniProt") if uni else ""}</p>
{_cite_html(part)}
<h2>Something wrong, or missing?</h2>
<p>One sentence is enough. Every suggestion is checked against its source before it is merged. If yours is used, your name goes on this page if you wish.</p>
<p class="acts">{suggest_button("Suggest an edit", cls="btn", suggest="part", part=slug, name=name, file=file)}
<noscript><a class="btn" href="{E(report_url(part))}">Open an issue on GitHub</a></noscript></p>{credit_html(slug)}</div>
<div>{_source_html(part)}{doc_html(slug, part.get("description") or "")}{_known_html(part)}
{f'<h2>References</h2><ul class="tlist">{"".join(reference_html(r) for r in refs)}</ul>' if refs else ""}</div>
</div>"""
    return page(part.get("display_name") or name, desc, body, root, band=t, head=part_json_ld(part, desc), card=f"parts/{part['slug']}/card.png",
                scripts=f'<script src="{root}assets/seqmake-part-view.js"></script>\n<script src="{root}assets/part.js"></script>\n')
