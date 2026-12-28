#!/usr/bin/env python3
"""Draw the Plasmidpedia logo: a P that is a plasmid, its insert in a second color.

It belongs to the family of the seqmake logo (dark disc, round line ends, soft glow).
Writes docs/assets/logo/: logo.svg (the disc), mark.svg (the P alone, in the color of the
text around it), favicon.svg (heavier, for a browser tab), and with a browser at hand
(playwright) icon-32.png, icon-180.png and preview.png, the image a shared link shows.

    python tools/make_logo.py
"""
from __future__ import annotations

import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "assets" / "logo"
VIOLET, ORANGE = "#a78bfa", "#fb923c"
CX, CY, R, FOOT = 105, 84, 46, 158       # the ring, and where the stem ends, in a box of 200


def _at(deg: float) -> str:
    """The point of the ring at an angle, clockwise from the top."""
    a = math.radians(deg - 90)
    return f"{CX + R * math.cos(a):.2f} {CY + R * math.sin(a):.2f}"


def paths(w: float) -> tuple[str, str]:
    """The backbone (stem and ring) and the insert, for a line of width ``w``. The round ends
    reach half a line further, so the gaps are set by what stays open between them."""
    end = math.degrees(w / 2 / R)
    gap = 2 * end + 7                    # 7 degrees stay open
    ins = (16, 92)
    ring = f"M{CX - R} {FOOT}V{CY}A{R} {R} 0 0 1 {_at(ins[0] - gap)}M{_at(ins[1] + gap)}A{R} {R} 0 0 1 {_at(270)}"
    return ring, f"M{_at(ins[0])}A{R} {R} 0 0 1 {_at(ins[1])}"


def _lines(w: float, glow: bool) -> str:
    ring, insert = paths(w)
    return ('<g fill="none" stroke-linecap="round" stroke-linejoin="round">' + "".join(
        (f'<path d="{d}" stroke="{c}" stroke-width="{w + 9}" opacity=".1"/>' if glow else "")
        + f'<path d="{d}" stroke="{c}" stroke-width="{w}"/>' for d, c in ((ring, VIOLET), (insert, ORANGE))) + "</g>")


_GROUND = ('<defs><radialGradient id="ground" cx="58%" cy="38%" r="62%"><stop offset="0" stop-color="#1e293b"/>'
           '<stop offset="1" stop-color="#0a0f1a"/></radialGradient></defs>')
_SVG = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="{box}">{body}</svg>\n'


def logo() -> str:
    return _SVG.format(box="0 0 200 200", body=_GROUND + '<circle cx="100" cy="100" r="97" fill="none" stroke="#1e293b" stroke-width="1.5"/>'
                       '<circle cx="100" cy="100" r="95" fill="url(#ground)"/>' + _lines(20, True))


def favicon() -> str:
    return _SVG.format(box="0 0 200 200", body=_GROUND + '<circle cx="100" cy="100" r="100" fill="url(#ground)"/>' + _lines(25, False))


def square() -> str:
    """For a phone's home screen, which cuts the corners itself."""
    return _SVG.format(box="0 0 200 200", body=_GROUND + '<path fill="url(#ground)" d="M0 0h200v200H0z"/>' + _lines(21, True))


def mark() -> str:
    ring, insert = paths(22)
    return (_SVG.format(box="46 26 118 144", body=f'<path d="{ring}{insert}" fill="none" stroke="currentColor" stroke-width="22" '
                        'stroke-linecap="round" stroke-linejoin="round"/>'))


def preview_html() -> str:
    fonts = (ROOT / "docs" / "assets" / "fonts").as_uri()
    return f"""<!doctype html><link rel="stylesheet" href="{fonts}/fonts.css"><style>
body{{margin:0;width:1200px;height:630px;background:#0d1320;color:#fff;display:flex;align-items:center;gap:56px;padding:0 80px;box-sizing:border-box}}
svg{{width:330px;flex:none}}h1{{font:700 104px/1 "Archivo Condensed",sans-serif;margin:0 0 22px}}p{{font:400 33px/1.35 "Instrument Sans",sans-serif;margin:0;color:#cdd3e0}}b{{font-weight:600;font-size:46px;color:#fff}}</style>
{logo()}<div><h1>Plasmidpedia</h1><p><b>Know what's on your plasmid.</b></p><p>An open library of plasmid parts</p></div>"""


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in (("logo.svg", logo()), ("favicon.svg", favicon()), ("mark.svg", mark())):
        (OUT / name).write_text(text, encoding="utf-8")
    from playwright.sync_api import sync_playwright
    tmp = OUT / "preview.tmp.html"
    with sync_playwright() as p:
        browser = p.chromium.launch()
        for name, size, svg in (("icon-32.png", 32, favicon()), ("icon-180.png", 180, square())):
            pg = browser.new_page(viewport={"width": size, "height": size})
            pg.set_content(f"<style>body{{margin:0}}svg{{display:block;width:{size}px}}</style>{svg}")
            pg.screenshot(path=str(OUT / name), omit_background=True)
        tmp.write_text(preview_html(), encoding="utf-8")
        try:
            pg = browser.new_page(viewport={"width": 1200, "height": 630})
            pg.goto(tmp.as_uri())
            pg.evaluate("document.fonts.ready")
            pg.screenshot(path=str(OUT / "preview.png"))
        finally:
            tmp.unlink()
        browser.close()
    print("logo ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
