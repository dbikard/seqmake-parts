"""A part page in a real browser: every base can be read, and the columns stand where they should.

The pages are built here, so the site does not have to be."""
import json
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]

from plasmidpedia import paths
from plasmidpedia.parts import read_part
from plasmidpedia.paths import BUILT
from plasmidpedia.website import layout, part_page
from plasmidpedia.website.part_sequence import molecule

SLUGS = ["ADH1_terminator_pFA6a", "lacI", "ColE1", "AsCas12a", "MCS_pUC18_19"]  # a short part, a protein, a map and many sub-features, a long protein, a cloning site
WIDTHS = [390, 1024, 1300, 1440, 1920]

# A slow start: for half a second the viewer's own font is not there, and what it measures is the visitor's
# monospaced font, narrower than its own (Consolas on Windows). The viewer runs in a frame; so does this.
SLOW_FONT = """
  const late = new Promise((ok) => setTimeout(() => ok(window.fontIsIn = true), 500));
  const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth').get;
  Object.defineProperty(HTMLElement.prototype, 'offsetWidth', {get() {
    const w = width.call(this);
    return this.textContent === 'AAAAAAAAAA' && !window.fontIsIn ? Math.round(w * 0.9) : w;
  }});
  const fonts = Object.getPrototypeOf(document.fonts), load = fonts.load;
  fonts.load = function (...a) { return late.then(() => load.apply(this, a)); };
"""

ROWS = """() => {
  const region = document.querySelector('#viewer iframe')?.contentDocument?.querySelector('[aria-label=Sequence]');
  const rows = [...(region?.querySelectorAll('.items-end.font-mono') || [])].map((row) => {
    const text = row.children[1], r = document.createRange(); r.selectNodeContents(text);
    return {text: text.textContent.replace(/[^A-Z*]/gi, ''), over: r.getBoundingClientRect().right - row.getBoundingClientRect().right};
  });
  return {rows, wide: document.documentElement.scrollWidth - innerWidth};
}"""


@pytest.fixture(scope="module")
def pages(tmp_path_factory):
    out = tmp_path_factory.mktemp("site")
    assets = out / "assets"
    shutil.copytree(paths.ASSETS / "fonts", assets / "fonts")
    shutil.copyfile(paths.ASSETS / "seqmake-part-view.js", assets / "seqmake-part-view.js")
    for name in ("site.js", "part.js", "suggest.js"):
        shutil.copyfile(paths.PAGES / name, assets / name)
    (assets / "site.css").write_text(layout.site_css(), encoding="utf-8")
    parts = {p["slug"]: p for p in json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
    for slug in SLUGS:
        d = out / "parts" / slug
        d.mkdir(parents=True)
        mol = molecule(read_part(slug))
        (d / "index.html").write_text(part_page.part_page(parts[slug], mol), encoding="utf-8")
    return out


@pytest.fixture(scope="module")
def page(pages, serve, browser):
    pg = browser.new_page()
    pg.add_init_script(SLOW_FONT)
    pg.base = serve(pages) + "parts/"
    yield pg
    pg.close()


@pytest.mark.parametrize("slug", SLUGS)
@pytest.mark.parametrize("width", WIDTHS)
def test_every_base_of_every_line_is_in_view(page, slug, width):
    page.set_viewport_size({"width": width, "height": 900})
    page.goto(f"{page.base}{slug}/")
    page.wait_for_function(f"({ROWS})().rows.length > 0", timeout=60000)
    page.wait_for_timeout(900)
    seen = page.evaluate(ROWS)
    record = read_part(slug)
    assert "".join(r["text"] for r in seen["rows"]).upper() == record["sequence"].upper()
    assert max(r["over"] for r in seen["rows"]) <= 0.5
    assert seen["wide"] <= 0


@pytest.mark.parametrize("width,beside", [(1300, True), (390, False)])
def test_the_facts_stand_beside_the_sequence_and_the_reading_under_it(page, width, beside):
    page.set_viewport_size({"width": width, "height": 900})
    page.goto(f"{page.base}{SLUGS[0]}/")
    main, side, reading = page.evaluate(
        "() => [...document.querySelectorAll('.pbody>div')].map(e => (({left, top, bottom}) => ({left, top, bottom}))(e.getBoundingClientRect()))")
    assert reading["left"] == main["left"] and reading["top"] >= main["bottom"]
    if beside:
        assert side["left"] > main["left"] and side["top"] == main["top"]
        assert reading["top"] - main["bottom"] < 60          # however long the facts are
    else:
        assert main["bottom"] <= side["top"] and side["bottom"] <= reading["top"]


def test_a_long_protein_is_shown_once_and_never_as_dna(page):
    page.set_viewport_size({"width": 1440, "height": 900})
    page.goto(f"{page.base}AsCas12a/")
    page.wait_for_function(f"({ROWS})().rows.length > 0", timeout=60000)
    frames = page.evaluate("() => [...document.querySelectorAll('#viewer iframe')].map(f => f.contentDocument.body.innerText)")
    assert len(frames) == 1 and "ssDNA" not in "".join(frames)


@pytest.mark.parametrize("width", [1300, 390])
def test_the_details_of_a_cut_site_leave_its_line_in_view(page, width):
    page.set_viewport_size({"width": width, "height": 900})
    page.goto(f"{page.base}MCS_pUC18_19/")
    page.wait_for_function(f"({ROWS})().rows.length > 0", timeout=60000)
    page.wait_for_timeout(900)
    page.locator(".pseq").scroll_into_view_if_needed()
    view = page.frame_locator(".pseq iframe")

    def span(x):                                # top and bottom, from the top of the viewer
        box, top = x.bounding_box(timeout=3000), page.locator(".pseq iframe").bounding_box()["y"]
        return box["y"] - top, box["y"] + box["height"] - top
    for enzyme, where in (("EcoRI", "pos 1-6"), ("HindIII", "pos 52-57")):
        site = view.get_by_text(enzyme, exact=True).first
        before = span(site)
        site.click(timeout=3000)
        close = view.get_by_title("Close")
        close.wait_for(timeout=3000)
        page.wait_for_timeout(300)
        popup = close.locator("xpath=../..")
        assert span(site) == pytest.approx(before, abs=1)
        assert before[0] > 0 and span(popup)[1] <= page.locator(".pseq iframe").bounding_box()["height"]
        assert where in popup.inner_text(timeout=3000)
        close.click(timeout=3000)


@pytest.mark.parametrize("width", [390, 320])
def test_the_table_of_cut_sites_fits_a_phone_and_breaks_no_word(pages, serve, browser, width):
    page = browser.new_page(viewport={"width": width, "height": 800})
    page.goto(serve(pages) + "parts/MCS_pUC18_19/")
    lines = page.evaluate("""() => [...document.querySelectorAll('.cuts th, .cuts td:first-child')].map((cell) => {
      const r = document.createRange(); r.selectNodeContents(cell);
      return [cell.textContent, new Set([...r.getClientRects()].map((x) => Math.round(x.top))).size]; })""")
    assert lines and all(n <= text.count(" ") + 1 for text, n in lines)
    assert page.evaluate("document.documentElement.scrollWidth") <= width
    page.close()
