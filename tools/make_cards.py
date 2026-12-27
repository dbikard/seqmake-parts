#!/usr/bin/env python3
"""Draw the picture that goes with a shared link: one card for each part, with its name, its type and
the sign and color of that type. A post, a chat or a mail that links to a part shows it.

The text is sized for a phone, where a card is about a quarter of its drawn width.
Run after build_site.py; needs playwright and its chromium. Writes site/parts/<slug>/card.png.

    python tools/make_cards.py [slug ...]
"""
from __future__ import annotations

import base64
import html
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_types import PART_TYPES  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
SIZE = {"width": 1200, "height": 630}
WORKERS = 4
LABELS = {t: v["one"] for t, v in PART_TYPES.items()} | {"origin": "Origin of replication"}     # "Origin" says too little alone

# The largest size that leaves the logo free and keeps every word on the card
FIT = """() => { const h = document.querySelector("h1"), free = document.querySelector(".site").getBoundingClientRect().bottom + 36;
  for (let px = 190; px >= 70; px -= 6) { h.style.fontSize = px + "px";
    if (h.getBoundingClientRect().top >= free && [...h.children].every(w => w.getBoundingClientRect().right <= 1140)) return px; }
  return 0; }"""


def _font(name: str) -> str:
    return base64.b64encode((ROOT / "docs" / "assets" / "fonts" / f"{name}.woff2").read_bytes()).decode()


def style() -> str:
    return f"""<style>
@font-face{{font-family:Head;src:url(data:font/woff2;base64,{_font("Archivo-C700")})}}
@font-face{{font-family:Text;src:url(data:font/woff2;base64,{_font("InstrumentSans")});font-weight:400 700}}
*{{margin:0;box-sizing:border-box}}
body{{width:1200px;height:630px;color:#fff;position:relative;overflow:hidden}}
.sign{{position:absolute;right:-70px;top:-15px;width:660px;height:660px;opacity:.2;fill:none;stroke:#fff;stroke-width:3.2;stroke-linecap:round;stroke-linejoin:round}}
.site{{position:absolute;left:72px;top:54px;display:flex;gap:20px;align-items:center;font:700 64px Head}}
.site svg{{height:78px;width:auto}}
h1{{position:absolute;left:72px;right:72px;bottom:158px;font:700 1px/1 Head;letter-spacing:-.01em;text-wrap:balance}}
h1 span{{display:inline-block}}
p{{position:absolute;left:74px;right:60px;bottom:62px;font:500 62px/1.1 Text}}
</style>"""


def card(name: str, kind: str, signs: dict, mark: str) -> str:
    words = " ".join(f"<span>{w}</span>" for w in re.sub(r"(?<=\b[A-Z]\.) ", "&nbsp;", html.escape(name)).split(" "))     # a name breaks between words only
    sign = signs[kind]
    box = 45 if sign["sbol"] else 48
    return (f'<body style="background:{sign["color"]}"><svg class="sign" viewBox="0 0 {box} {box}"><path d="{sign["path"]}"/></svg>'
            f'<div class="site">{mark}Plasmidpedia</div><h1>{words}</h1><p>{html.escape(LABELS[kind])}</p>')


def draw(parts: list[tuple[str, str, str]]) -> int:
    from playwright.sync_api import sync_playwright
    signs = json.loads((ROOT / "tools" / "site_templates" / "type_signs.json").read_text(encoding="utf-8"))
    mark = (ROOT / "docs" / "assets" / "logo" / "mark.svg").read_text(encoding="utf-8")
    with sync_playwright() as p:
        browser = p.chromium.launch()
        pg = browser.new_page(viewport=SIZE)
        pg.set_content("<!doctype html><head>" + style() + "</head><body></body>")
        pg.evaluate("Promise.all([document.fonts.load('700 64px Head'), document.fonts.load('500 62px Text')])")
        for slug, name, kind in parts:
            pg.evaluate("h => { document.body.outerHTML = h }", card(name, kind, signs, mark))
            if not pg.evaluate(FIT):
                raise SystemExit(f"{slug}: the name does not fit on its card")
            pg.screenshot(path=str(SITE / "parts" / slug / "card.png"))
        browser.close()
    return len(parts)


def main() -> None:
    catalog = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    parts = [(p["slug"], p.get("display_name") or p["name"], p["part_type"]) for p in catalog if not sys.argv[1:] or p["slug"] in sys.argv[1:]]
    with ProcessPoolExecutor(WORKERS) as pool:
        print(f"{sum(pool.map(draw, [parts[i::WORKERS] for i in range(WORKERS)]))} cards drawn")


if __name__ == "__main__":
    main()
