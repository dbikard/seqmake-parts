"""The frame of every page: name, menu, search box, footer, type signs and style.

The pages themselves are templates in ``website/pages/``; ``type_signs.json`` there gives each part type its color and
sign. The name of the site is written once, in ``NAME``.
"""
from __future__ import annotations

import functools
import html
import json
import re

from plasmidpedia.model.part_types import PART_TYPES, chip_label
from plasmidpedia.paths import ASSETS, PAGES

E = html.escape
NAME = "Plasmidpedia"
REPO = "https://github.com/plasmidpedia/plasmidpedia.github.io"
SITE_URL = "https://plasmidpedia.github.io/"


def tlabel(part: dict) -> str:
    """The short type of a part: its SO term where that says more (IRES, polyA signal, oriT)."""
    return chip_label(part.get("so_term"), part.get("part_type"))


def type_signs() -> dict[str, dict]:
    signs = json.loads((PAGES / "type_signs.json").read_text(encoding="utf-8"))
    return {t: signs[t] for t in PART_TYPES}


def signs_svg() -> str:
    """Every type's sign, as one file the pages take their drawings from."""
    return ('<svg xmlns="http://www.w3.org/2000/svg">' + "".join(
        f'<symbol id="{t}" viewBox="0 0 {n} {n}"><path d="{x["path"]}" fill="none" stroke="currentColor" '
        f'stroke-width="{2.8 if x["sbol"] else 3}" stroke-linejoin="round" stroke-linecap="round"/></symbol>'
        for t, x in type_signs().items() for n in (45 if x["sbol"] else 48,)) + "</svg>\n")


def site_css() -> str:
    return (PAGES / "site.css").read_text(encoding="utf-8") + "\n/* the color of each part type */\n" + "".join(
        f".i-{t}{{--i:{x['color']}}}\n" for t, x in type_signs().items())


def sign(t: str, root: str) -> str:
    return f'<svg class="sign" aria-hidden="true"><use href="{root}assets/signs.svg#{t}"/></svg>'


@functools.lru_cache(maxsize=1)
def logo_mark() -> str:
    """The P of the logo in the color of the header's text (plasmidpedia/website/logo.py draws it)."""
    svg = (ASSETS / "logo" / "mark.svg").read_text(encoding="utf-8").strip()
    return svg.replace(' xmlns="http://www.w3.org/2000/svg"', ' aria-hidden="true"')


def header(root: str, band: str = "", home: bool = False, here: str = "") -> str:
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
{header(root, band, home, here)}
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


def link(href: str, text: str) -> str:
    return f'<a href="{E(href)}" target="_blank" rel="noopener">{text}</a>'


def suggest_button(label: str, cls: str = "", **about: str) -> str:
    """Opens the suggestion form (suggest.js) on what the button is next to."""
    data = " ".join(f'data-{k}="{E(v)}"' for k, v in about.items() if v)
    return f'<button type="button" class="{("sugbtn " + cls).strip()}" {data}>{label}</button>'


def moved_page(to: str, name: str, told: str) -> str:
    """What stands at an old address: it leads to the new one."""
    return (f'<!doctype html><html lang="en"><meta charset="utf-8"><title>{E(name)}</title>'
            f'<meta name="robots" content="noindex"><link rel="canonical" href="{E(to)}">'
            f'<meta http-equiv="refresh" content="0; url={E(to)}">'
            f'<p>{told} <a href="{E(to)}">{E(name)}</a>.</p></html>\n')
