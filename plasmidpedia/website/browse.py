"""The home page, the list of parts with its filters, and the pages old addresses lead to."""
from __future__ import annotations

import json

from plasmidpedia.build import rdf
from plasmidpedia.model import vocabulary
from plasmidpedia.model.addresses import BASE_IRI
from plasmidpedia.model.part_format import current, is_protein
from plasmidpedia.model.part_types import HOSTS, PART_TYPES
from plasmidpedia.paths import DATA, PAGES, ROOT
from plasmidpedia.website import filters
from plasmidpedia.website.annotate import first_sentence
from plasmidpedia.website.layout import NAME, REPO, SITE_URL, E, link, page, sign, tlabel
from plasmidpedia.website.part_page import json_ld, lede
from plasmidpedia.website.part_sequence import length_text
from plasmidpedia.website.related import relations
from plasmidpedia.website.statements import reference_html
from plasmidpedia.website.stories import common_name, load_stories


def dataset_json_ld() -> str:
    latest = json.loads((ROOT / "releases.json").read_text(encoding="utf-8"))[-1]
    licence = "https://creativecommons.org/licenses/by/4.0/"
    return json_ld({"@type": "Dataset", "@id": BASE_IRI + "/", "name": NAME, "url": SITE_URL, "description": rdf.DESCRIPTION,
                "license": licence, "isAccessibleForFree": True, "version": latest["version"], "dateModified": latest["date"],
                "keywords": ["plasmid", "DNA parts", "synthetic biology", "molecular cloning", "SBOL", "Sequence Ontology"],
                "creator": {"@type": "Organization", "name": NAME, "url": SITE_URL},
                "distribution": [{"@type": "DataDownload", "contentUrl": SITE_URL + f, "encodingFormat": m} for f, m in rdf.FILES.items()]})


def search_index(parts: list[dict]) -> dict:
    """What the box looks parts up in (assets/search.json), see ``index`` in site.js."""
    rows = []
    told = {slug for s in load_stories() for slug in s["applies_to"]}
    for p in sorted(parts, key=lambda p: p["name"].lower()):
        common = common_name(p) or (p.get("marker") or "")
        rows.append({"s": p["slug"], "n": p["name"], "c": "" if common.lower() == p["name"].lower() or "/" in common else common,
                     "y": [x for x in p.get("synonyms") or [] if x != p["name"]], "t": p["type"], "l": p.get("length"),
                     "u": "aa" if is_protein(p) else "bp", "o": int(p["slug"] in told), "a": first_sentence(lede(p)),
                     "x": " ".join([tlabel(p), PART_TYPES[p["type"]]["label"], p.get("marker") or "", *(HOSTS[h]["label"] for h in p.get("hosts") or []),
                                    *(r["name"] if isinstance(r, dict) else r for k in ("regulated_by", "regulates", "works_with") for r in p.get(k) or []),
                                    *p["records"]])})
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
    counts = {t: sum(p["type"] == t for p in parts) for t in PART_TYPES}

    def wall(level):
        return "".join(f'<a class="i-{t}" data-t="{t}" href="parts/?t={t}" title="{E(x["definition"])}">{sign(t, "")}<b>{E(x["label"])}</b>'
                       f'<span>{counts[t]}</span></a>' for t, x in PART_TYPES.items() if x["level"] == level and counts[t])
    statements = [s for p in parts for s in current(p)]
    verified = [s for s in statements if s["status"] == "verified"]
    body = (PAGES / "index.html").read_text(encoding="utf-8")
    for k, v in {"N_PARTS": f"{len(parts):,}", "DNA_TYPES": wall("dna"), "PROTEIN_TYPES": wall("protein"), "N_STATEMENTS": f"{len(statements):,}",
                 "N_CONFIRMED": f"{len(verified):,}"}.items():
        body = body.replace("{{" + k + "}}", v)
    return page(f"{NAME}: know what's on your plasmid",
                "Annotate your plasmid in the browser, and learn what its parts do and where they came from.", body, "", home=True, head=dataset_json_ld())


def _part_rows(parts: list[dict], root: str) -> str:
    """One row per part: its sign, name, first sentence and length."""
    return "".join(
        f'<li class="i-{p["type"]}" data-s="{E(p["slug"])}" data-t="{p["type"]}" data-h="{" ".join(p.get("hosts") or [])}">'
        f'<span class="sg">{sign(p["type"], root)}</span><div><a href="{root}parts/{E(p["slug"])}/">{E(p.get("display_name") or p["name"])}</a>'
        f'<p>{E(first_sentence(lede(p), 160))}</p></div><span class="ln">{length_text(p)}</span>'
        f'<button type="button" class="btn" data-copy="{E(p["slug"])}" data-name="{E(p["name"])}" aria-label="Copy the sequence of {E(p["name"])}">Copy</button></li>'
        for p in parts)


def browse_page(manifest: dict) -> str:
    """Every part, by type: readable and followed without scripts, narrowed with them (browse.js)."""
    by: dict[str, list[dict]] = {}
    for p in sorted(manifest["parts"], key=lambda p: p["name"].lower()):
        by.setdefault(p["type"], []).append(p)
    sections = "".join(f'<section data-t="{t}"><h2>{E(x["label"])}</h2><ul class="blist">{_part_rows(by[t], "../")}</ul></section>'
                       for t, x in PART_TYPES.items() if t in by)
    data = {
        "types": [{"v": t, "label": x["label"], "about": x["definition"], "group": {"dna": "DNA", "protein": "Proteins"}.get(x["level"], x["level"])}
                  | ({"more": MORE[t]} if t in MORE else {})
                  for t, x in PART_TYPES.items() if t in by],
        "hosts": [{"v": h["id"], "label": h["label"], "broader": h["broader"]} for h in hosts_list(manifest) if h["id"] != "any"]}
    told = filters.for_page(manifest["parts"])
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


def hosts_list(manifest: dict) -> list[dict]:
    """The Organism facet: the host vocabulary (schema/hosts.json) in its order,
    each with its broader group and the number of parts it returns (its own and
    its narrower values'), values no part uses left out."""
    vocab = HOSTS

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
    for c in json.loads((DATA / "changes.json").read_text(encoding="utf-8")):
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


def collection_page(col: dict, parts: list[dict], description: str) -> str:
    """The page a collection's permanent IRI (``…/collection/<id>``) redirects to."""
    links = "".join(f'<li>{link(r["url"], E(r["title"]))}</li>' for r in col.get("resources") or [] if r.get("url"))
    refs = "".join(reference_html(r) for r in col.get("references") or [])
    return page(col["name"], description, f"""<div class="w page"><h1>{E(col["name"])}</h1><p>{E(description)}</p>
<h2>Parts ({len(parts)})</h2><ul class="blist">{_part_rows(parts, "../../")}</ul>
{f'<h2>References</h2><ul class="tlist">{refs}</ul>' if refs else ''}{f'<h2>Links</h2><ul class="tlist">{links}</ul>' if links else ''}</div>""", "../../")
