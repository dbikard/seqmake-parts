"""Build the website into ``site/``.

    plasmidpedia site             everything, as it is published
    plasmidpedia site --pages     the pages alone: enough to look at a part's page, in half a minute
    plasmidpedia site --serve     then show it on http://localhost:8000
    plasmidpedia site --cards     also draw the picture a shared link shows (needs playwright)

The text comes from ``parts/`` and ``built/`` (run ``plasmidpedia build`` first, and after a change to a part), the
templates, scripts and styles from ``website/``.
"""
from __future__ import annotations

import argparse
import functools
import http.server
import json
import re
import shutil
import sys
from pathlib import Path
from urllib.parse import urlencode

import markdown

from plasmidpedia.model.part_format import is_protein
from plasmidpedia.model.part_types import HOSTS, PART_TYPES
from plasmidpedia.parts import read_parts
from plasmidpedia.paths import ASSETS, BUILT, DATA, PAGES, ROOT, SCHEMA, SITE
from plasmidpedia.website import downloads, exports, fetch_proteins, fetch_pyodide, origin_table, worked_example
from plasmidpedia.website.annotate import build_annotate, subfeature_notes
from plasmidpedia.website.browse import (
    NOW_A_FILTER,
    browse_page,
    collection_page,
    home_page,
    renamed_slugs,
    retired_page,
    search_index,
    vocabulary_page,
)
from plasmidpedia.website.layout import SITE_URL, E, moved_page, page, signs_svg, site_css
from plasmidpedia.website.part_page import COLLECTIONS, part_page
from plasmidpedia.website.part_sequence import molecule
from plasmidpedia.website.people import contributor_pages
from plasmidpedia.website.statements import copy_numbers
from plasmidpedia.website.stories import stories_file

BLUESKY_DID = "did:plc:csz44mbmclou4axaelidfcoe"  # the public identifier of the Plasmidpedia account


def build(out: Path) -> None:
    """Every page of the site, and the files that go with them, in the empty folder ``out``."""
    if not (BUILT / "catalog.ttl").exists():
        sys.exit("run plasmidpedia build first")
    if out.exists():
        shutil.rmtree(out)
    (out / "assets").mkdir(parents=True)
    manifest = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))
    records = {d["slug"]: d for d in read_parts()}
    parts = {p["slug"]: p for p in manifest["parts"]}
    names = {slug: p["name"] for slug, p in parts.items()}
    addresses = []          # for the site map: the pages a search engine should find

    def put(address: str, text: str, listed: bool = True) -> None:
        (out / address).mkdir(parents=True, exist_ok=True)
        (out / address / "index.html").write_text(text, encoding="utf-8")
        if listed:
            addresses.append(address)

    _assets(out / "assets", manifest, list(records.values()))
    downloads.write(out / "parts" / "files")
    exports.build(out / "downloads")
    _data_files(out)
    (out / "stories.json").write_text(json.dumps(stories_file(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")

    put("", home_page(manifest))
    put("about/", page("Who makes Plasmidpedia", "Who makes Plasmidpedia, how contributors are named, and how to check what a page says.",
                       _template("about"), "../", here="about"))
    put("contribute/", page("Contribute", "Correct a statement or add a part, yourself or with your AI agent. One sentence is enough.",
                            _template("contribute"), "../", here="contribute"))
    put("contribute/example/", page("How to write a part", "One small promoter, from its GenBank record to the finished page, step by step.",
                                    worked_example.page_body(_template("example")), "../../", here="contribute"))
    put("privacy/", page("Privacy", "What happens to your sequence, and what Plasmidpedia counts.", _template("privacy"), "../"))
    put("downloads/", page("Download the parts", "The parts of Plasmidpedia as feature libraries for SnapGene, Benchling, Geneious, ApE and pLannotate, and from Python.",
                           _template("downloads").replace("{{N_PARTS}}", f"{len(parts):,}"), "../", here="downloads"))
    put("format/", page("The format of our files", "What each field of a part's file means, the lists of values, and how the format has changed.",
                        '<div class="w page prose">\n<h1>The format of our files</h1>\n' + _markdown(ROOT / "FORMAT.md") + "\n</div>\n", "../"))
    put("annotation-rules/", page("Annotation rules", "How the annotation finds and names the features of a plasmid, and how to read a label.",
                                  _template("annotation-rules").replace("{{RULES}}", _markdown(ASSETS / "annotate" / "RULES.md")), "../"))
    n_annotate = build_annotate(out, manifest)
    addresses.append("annotate/")
    put("parts/", browse_page(manifest))
    put("origins/", page(
        "Compatibility of plasmid origins", "A table of plasmid origins of replication: which are compatible, their copy numbers and incompatibility groups, with sources.",
        origin_table.body(origin_table.load(), parts, HOSTS, copy_numbers), "../", band="origin", here="browse"))
    addresses += contributor_pages(out, names)
    for slug, p in parts.items():
        put(f"parts/{slug}/", part_page(p, molecule(records[slug]), names))
    for c in manifest["collections"]:
        put(f"collections/{c['id']}/", collection_page(c, [parts[m] for m in c["members"]], COLLECTIONS[c["id"]].get("description", "")))
    put("vocabulary/", vocabulary_page(), listed=False)

    # An address that was given out keeps leading somewhere: a part that was retired or renamed, a collection that became a filter.
    for r in manifest["retired"]:
        put(f"parts/{r['slug']}/", retired_page(r, names), listed=False)
    for old, new in renamed_slugs().items():
        if not (out / "parts" / old).exists() and (out / "parts" / new).exists():
            put(f"parts/{old}/", moved_page(f"../{new}/", names.get(new, new), "This part is now at"), listed=False)
    for old, (t, filter_id, kind) in NOW_A_FILTER.items():
        label = next(s["label"] for s in PART_TYPES[t]["subtypes"] if s["id"] == kind)
        put(f"collections/{old}/", moved_page("../../parts/?" + urlencode({"t": t, filter_id: label}), f"{PART_TYPES[t]['label']}: {label}",
                                              "These parts are now at"), listed=False)

    # GitHub shows this page at any address that does not exist, however deep: its links start from the top of the site.
    (out / "404.html").write_text(page("Page not found", "There is no page at this address.", _template("404"), "/"), encoding="utf-8")
    (out / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "".join(f"<url><loc>{E(SITE_URL + a)}</loc></url>\n" for a in addresses) + "</urlset>\n", encoding="utf-8")
    # Bluesky reads this file to let the account use the address of the site as its name.
    (out / ".well-known").mkdir()
    (out / ".well-known" / "atproto-did").write_text(BLUESKY_DID, encoding="utf-8")
    print(f"{len(parts)} part pages, {len(manifest['retired'])} retired parts, {n_annotate} parts to annotate with -> {out}/")


def _template(name: str) -> str:
    return (PAGES / f"{name}.html").read_text(encoding="utf-8")


def _markdown(f: Path) -> str:
    """A guide of the repository as a page: without its title and the note that it is generated."""
    text = re.sub(r"\A# [^\n]*\n+(?:<!--.*?-->\n)?", "", f.read_text(encoding="utf-8"), flags=re.S)
    return markdown.markdown(text, extensions=["tables", "sane_lists", "toc"])


def _data_files(out: Path) -> None:
    """The data as files, at addresses that programs rely on: none of them moves."""
    for f in (*(BUILT / name for name in ("catalog.json", "index.json", "llms.txt", "catalog.ttl", "catalog.jsonld", "vocabulary.ttl")),
              *(DATA / name for name in ("replicons.json", "papers.json", "changes.json"))):
        shutil.copyfile(f, out / f.name)
    (out / "schema").mkdir()
    for f in SCHEMA.glob("*.json"):
        shutil.copyfile(f, out / "schema" / f.name)


def _assets(out: Path, manifest: dict, records: list[dict]) -> None:
    """Styles, scripts and the small data files the pages read."""
    def put(name: str, data) -> None:
        (out / name).write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    (out / "site.css").write_text(site_css(), encoding="utf-8")
    (out / "signs.svg").write_text(signs_svg(), encoding="utf-8")
    for name in ("site.js", "lookup.js", "count.js", "browse.js", "part.js", "suggest.js"):
        shutil.copyfile(PAGES / name, out / name)
    shutil.copyfile(ASSETS / "seqmake-part-view.js", out / "seqmake-part-view.js")
    for folder in ("fonts", "logo"):
        shutil.copytree(ASSETS / folder, out / folder)
    put("search.json", search_index(manifest["parts"]))
    put("subfeatures.json", subfeature_notes(records))
    dna = [[d["slug"], d["sequence"].upper().replace("U", "T")] for d in records if not is_protein(d)]
    put("sequences.json", {"dna": dna, "protein": [[d["slug"], d["sequence"].upper()] for d in records if is_protein(d)]})     # for lookup.js


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pages", action="store_true", help="leave out what the annotation page needs")
    ap.add_argument("--cards", action="store_true", help="draw the pictures for shared links")
    ap.add_argument("--serve", nargs="?", type=int, const=8000, metavar="PORT", help="show the site when it is built")
    args = ap.parse_args()

    build(SITE)
    if not args.pages:
        fetch_pyodide.fetch(SITE)
        fetch_proteins.fetch(SITE)
    if args.cards:
        from plasmidpedia.website import cards  # needs playwright
        cards.draw(SITE)
    if args.serve:
        handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(SITE))
        print(f"http://127.0.0.1:{args.serve}  (Ctrl+C stops it)")
        http.server.ThreadingHTTPServer(("127.0.0.1", args.serve), handler).serve_forever()
    return 0
