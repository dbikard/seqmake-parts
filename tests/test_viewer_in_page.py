"""The embedded viewer, used as a visitor does: a real mouse, wheel and keyboard on
the built annotation page (the viewer draws in an iframe, where it once missed every
mouse release and click outside a menu)."""
import functools
import http.server
import re
import threading
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
pytestmark = pytest.mark.skipif(
    not (SITE / "pyodide").exists() or not (SITE / "annotate").exists(),
    reason="site not built (tools/build_site.py, then tools/fetch_pyodide.py)")

SEQUENCE = """() => {
  const e = [...document.querySelectorAll('.overflow-y-auto')].filter(
    e => e.scrollHeight > e.clientHeight + 4 && /[ACGT]{10}/.test(e.innerText)).pop();
  const r = e.getBoundingClientRect();
  return {top: e.scrollTop, x: r.x, y: r.y, w: r.width, h: r.height};
}"""


class Viewer:
    def __init__(self, page):
        self.page = page
        self.frame = page.query_selector(".map iframe").content_frame()

    def at(self, x, y):
        """A point of the iframe, on the page."""
        box = self.page.query_selector(".map iframe").bounding_box()
        return box["x"] + x, box["y"] + y

    def sequence(self):
        return self.frame.evaluate(SEQUENCE)

    def base(self, n):
        """The middle of the nth run of ten bases, on the page."""
        x, y = self.frame.evaluate("""n => {
          const e = [...document.querySelectorAll('.overflow-y-auto span')]
            .filter(e => !e.children.length && /^[ACGT]+$/.test(e.textContent))[n];
          const r = e.getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; }""", n)
        return self.at(x, y)

    def selected(self):
        text = self.frame.evaluate("() => document.body.innerText")
        return [t for t in text.split("\n") if ".." in t and " bp)" in t][:1]


@pytest.fixture(scope="module")
def browser_page():
    sync_api = pytest.importorskip("playwright.sync_api")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(SITE)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        page = browser.new_page(viewport={"width": 1280, "height": 950})
        page.goto(f"http://127.0.0.1:{srv.server_port}/annotate/")
        page.wait_for_function("/^Ready/.test(document.getElementById('status').textContent)", timeout=90000)
        yield page
        browser.close()
    srv.shutdown()


@pytest.fixture
def viewer(browser_page):
    page = browser_page
    page.evaluate("document.getElementById('result').hidden = true")
    page.set_input_files("#file", str(SITE / "annotate" / "example-pUC19.fasta"))
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.wait_for_function("""() => { const f = document.querySelector('.map iframe');
      return f?.contentDocument && /Cut sites/.test(f.contentDocument.body?.innerText); }""", timeout=10000)
    page.evaluate("document.querySelector('.map iframe').scrollIntoView({block: 'center', behavior: 'instant'})")
    page.wait_for_timeout(900)              # the page scrolls to the result by itself first
    page.evaluate("document.querySelector('.map iframe').scrollIntoView({block: 'center', behavior: 'instant'})")
    return Viewer(page)


def test_the_sequence_scrolls_after_a_click_in_it(viewer):
    mouse, panel = viewer.page.mouse, viewer.sequence()
    x, y = viewer.at(panel["x"] + panel["w"] / 2, panel["y"] + panel["h"] / 2)
    mouse.move(*viewer.base(40))
    mouse.down()
    mouse.up()
    viewer.page.wait_for_timeout(300)
    assert viewer.selected()
    start = viewer.sequence()["top"]
    for k in range(3):                      # the pointer moves between turns of the wheel
        mouse.move(x + 10 * k, y + 10 * k)
        mouse.wheel(0, 80)
        viewer.page.wait_for_timeout(200)
    assert viewer.sequence()["top"] > start + 150
    before, page_y = viewer.sequence()["top"], viewer.page.evaluate("scrollY")
    viewer.page.keyboard.press("PageDown")
    viewer.page.wait_for_timeout(500)
    assert viewer.sequence()["top"] > before and viewer.page.evaluate("scrollY") == page_y


def test_bases_are_selected_by_dragging_and_the_drag_ends(viewer):
    mouse, (x, y) = viewer.page.mouse, viewer.base(0)
    mouse.move(x, y)
    mouse.down()
    mouse.move(x + 100, y, steps=6)
    mouse.up()
    viewer.page.wait_for_timeout(200)
    selected = viewer.selected()
    assert selected
    mouse.move(x + 200, y + 40, steps=4)
    viewer.page.wait_for_timeout(200)
    assert viewer.selected() == selected


def test_menus_close_on_a_click_beside_them(viewer):
    frame, count = viewer.frame, "() => document.querySelectorAll('*').length"
    closed = frame.evaluate(count)
    frame.locator('button:has-text("View")').click()
    viewer.page.wait_for_timeout(200)
    assert frame.evaluate(count) > closed
    viewer.page.mouse.click(*viewer.at(30, 330))
    viewer.page.wait_for_timeout(200)
    assert frame.evaluate(count) == closed


def test_nothing_is_cut_at_the_edge_of_the_map(viewer):
    drawn = viewer.page.query_selector(".map iframe").content_frame()
    cut = drawn.evaluate("""() => [...document.querySelectorAll('svg text')].filter(t => {
      const r = t.getBoundingClientRect();
      return r.width && (r.left < -1 || r.right > innerWidth + 1 || r.top < -1 || r.bottom > innerHeight + 1);
    }).map(t => t.textContent)""")
    assert not cut
    assert "blaTEM-116 (AmpR)" in drawn.evaluate("() => [...document.querySelectorAll('svg text')].map(t => t.textContent)")


def test_a_plasmid_with_nothing_to_report_shows_nothing_there(viewer):
    assert viewer.page.inner_text("#findings") == ""        # it once showed the count, 0


def test_map_sequence_and_list_stay_on_one_feature(viewer):
    page = viewer.page
    row = page.locator("#feats > li", has_text="Pbla").locator("button").first
    row.click()
    assert page.locator("#feats > li.open").count() == 1
    page.wait_for_timeout(900)
    assert viewer.selected() and "Pbla" in viewer.frame.evaluate("() => document.body.innerText")
    drawn = page.query_selector(".map iframe").content_frame()
    drawn.locator("svg text", has_text="pUC ori").first.click()
    page.wait_for_function("/pUC ori/.test(document.querySelector('#feats > li.open')?.innerText)", timeout=5000)
    page.keyboard.press("Escape")
    page.evaluate("document.activeElement.blur()")
    page.keyboard.press("Escape")
    assert page.locator("#feats > li.open").count() == 0


def test_the_orf_button_changes_map_list_and_download_and_keeps_the_place(viewer):
    page, frame = viewer.page, viewer.frame
    page.locator("#feats > li", has_text="Pbla").locator("button").first.click()
    listed = lambda: page.locator("#feats b", has_text="ORF (").count()
    drawn = lambda: page.query_selector(".map iframe").content_frame().locator("svg text", has_text="ORF (").count()
    before = listed()
    frame.locator("button", has_text="ORFs").click()
    frame.get_by_role("button", name="30", exact=True).click()
    page.wait_for_function("n => [...document.querySelectorAll('#feats b')].filter(b => /^ORF [(]/.test(b.textContent)).length > n", arg=before, timeout=10000)
    page.wait_for_timeout(300)
    n = listed()
    assert drawn() == n and (f"ORFs ({n} unnamed)" if n else "ORFs") in frame.evaluate("() => document.body.innerText")
    assert frame.get_by_role("dialog").count() == 1                              # still open for the next choice
    assert "Pbla" in page.locator("#feats > li.open").inner_text()
    ready = lambda: page.wait_for_function("document.getElementById('dlgb').hasAttribute('href')", timeout=10000)   # the file comes a moment after the map
    in_file = "() => fetch(document.getElementById('dlgb').href).then(r => r.text()).then(t => t.split('open reading frame found').length - 1)"
    ready()
    assert page.evaluate(in_file) == n
    frame.get_by_role("button", name="Shown", exact=True).click()
    page.wait_for_function("![...document.querySelectorAll('#feats b')].some(b => /^ORF [(]/.test(b.textContent))", timeout=10000)
    page.wait_for_timeout(300)
    ready()
    assert drawn() == 0 and page.evaluate(in_file) == 0
    frame.get_by_role("button", name="150", exact=True).click()                  # the settings stay for the next plasmid: put them back
    page.wait_for_timeout(800)


def test_a_part_goes_by_its_own_name_on_the_map_and_in_the_list(viewer):
    """Fast-FT, a timer that turns from blue to red, was shown as "mCherry", the everyday name of the closest part."""
    import json
    import random
    code = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT".split()))
    prot = list(json.loads(next((ROOT / "parts").glob("*/mCherry.json")).read_text())["sequence"].rstrip("*"))
    name = "Fast-FT"
    changes = json.loads((ROOT / "named_proteins.json").read_text(encoding="utf-8"))["proteins"][name]["changes"]
    for c in changes:
        assert prot[int(c[1:-1]) - 1] == c[0]
        prot[int(c[1:-1]) - 1] = c[-1]
    rnd = random.Random(1)
    pad = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
    page = viewer.page.context.browser.new_page()
    page.goto(viewer.page.url.split("?")[0])
    page.fill("#q", pad(400) + "".join(code[x] for x in prot) + "TAA" + pad(400))
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    row = page.locator("#feats > li", has_text=name)
    row.locator("button").first.click()
    assert "The closest part here is mCherry" in row.inner_text() and "Shaner" not in row.inner_text()
    drawn = page.query_selector(".map iframe").content_frame().evaluate("() => [...document.querySelectorAll('svg text')].map(t => t.textContent)")
    assert name in drawn and "mCherry" not in drawn
    page.close()


def test_a_fusion_has_a_card_with_its_parts_below_and_a_part_inside_a_part_is_a_sub_feature(viewer):
    """On PX459 nothing said that Cas9, T2A and pac are one protein, the SpCas9 card showed no domains, a click on the
    fusion opened nothing, and the core of the lac promoter had a card beside the lac promoter's own."""
    import json
    import random
    seq = lambda slug: json.loads(next((ROOT / "parts").glob(f"*/{slug}.json")).read_text(encoding="utf-8"))["sequence"].upper()
    codon = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT".split()))
    coding = lambda slug: "".join(codon[x] for x in seq(slug).rstrip("*"))
    rnd = random.Random(2)
    pad = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
    page = viewer.page.context.browser.new_page(viewport={"width": 1440, "height": 1000})
    page.goto(viewer.page.url.split("?")[0])
    page.evaluate("localStorage.removeItem('orfs')")      # another test may have hidden the open reading frames
    page.reload()
    page.fill("#q", pad(300) + seq("Plac_with_CAP_site") + pad(300) + "ATG" + coding("3xFLAG") + coding("cas9") + coding("T2A")
              + coding("EGFP") + "TAA" + pad(300))
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    rows = page.locator("#feats > li")
    names = page.locator("#feats > li > button b").all_inner_texts()
    members = page.locator("#feats > li.member > button b").all_inner_texts()
    fusion = next(n for n in names if "SpCas9" in n and "T2A" in n)
    assert {"SpCas9", "T2A", "EGFP"} <= set(members) and names.index(fusion) == names.index(members[0]) - 1
    assert sum(n.startswith("Plac") for n in names) == 1
    rows.nth(names.index("SpCas9")).locator("button").first.click()
    assert "PAM-interacting domain" in rows.nth(names.index("SpCas9")).inner_text()
    page.wait_for_timeout(900)
    assert Viewer(page).selected(), "the sequence does not show the fusion's part"
    plac = next(i for i, n in enumerate(names) if n.startswith("Plac"))
    rows.nth(plac).locator("button").first.click()
    assert rows.nth(plac).locator('.plist a[href="../parts/Plac/"]').count() == 1
    # on the map, a click on a name selects that part, and a click anywhere on the arrow the whole fusion
    drawn, opened = page.query_selector(".map iframe").content_frame(), "n => document.querySelector('#feats > li.open b')?.textContent === n"
    drawn.locator("svg text", has_text="SpCas9").first.click()
    page.wait_for_function(opened, arg="SpCas9", timeout=5000)
    page.wait_for_timeout(500)
    assert drawn.locator("svg text", has_text="HNH").count()
    from seqmake.annotate.feature_types import ROLE_COLORS
    color = ROLE_COLORS["editing"]
    bands = drawn.locator(f'svg path[fill="{color}" i]')
    assert bands.count(), "SpCas9 is not drawn in the color of its card"
    x, y = bands.first.evaluate("(p) => { const m = p.getPointAtLength(p.getTotalLength() * .2).matrixTransform(p.getScreenCTM()); const s = p.ownerSVGElement.querySelector('circle').getBoundingClientRect(), cx = s.x + s.width / 2, cy = s.y + s.height / 2, d = Math.hypot(m.x - cx, m.y - cy); return [m.x - (m.x - cx) / d * 6, m.y - (m.y - cy) / d * 6]; }")
    box = page.query_selector(".map iframe").bounding_box()
    page.mouse.click(box["x"] + x, box["y"] + y)
    page.wait_for_function(opened, arg=fusion, timeout=5000)
    # beside a stretch no part covers, the reading frame has the card, with its search, and the known part is below it
    page.fill("#q", pad(300) + "TAATTAATTAA" + coding("EGFP") + "".join(codon[rnd.choice("ACDEFGHIKLMNPQRSTVWY")] for _ in range(260)) + "TAA" + pad(300))
    page.keyboard.press("Enter")
    page.wait_for_function("document.querySelector('#feats > li.member b')?.textContent === 'EGFP'", timeout=90000)
    frame = page.locator("#feats > li:has(+ li.member)")
    assert "EGFP-[" in frame.locator("button b").first.inner_text()
    frame.locator("button").first.click()
    assert frame.locator("[data-find]").count() == 1
    page.close()


def test_the_cut_sites_are_there_when_asked_for(viewer):
    """They come a moment after the map: the viewer drawn before them has to get them."""
    page, frame = viewer.page, viewer.frame
    page.wait_for_function("document.getElementById('dlgb').hasAttribute('href')", timeout=10000)
    names = "() => [...document.querySelectorAll('svg text')].map(t => t.textContent)"
    assert "HindIII" not in " ".join(frame.evaluate(names))
    frame.locator("button", has_text="Cut sites").click()
    frame.get_by_text("Enzymes that cut once").click()
    page.wait_for_timeout(500)
    assert "HindIII" in " ".join(frame.evaluate(names)), frame.evaluate(names)
    frame.get_by_text("Off", exact=True).click()                # the choice may be kept for the next plasmid


def test_the_list_of_features_comes_first(viewer):
    """The name, the length and one row of buttons, then the features. What the page knows of a feature is in its card."""
    page = viewer.page
    top = page.evaluate("document.querySelector('#feats').getBoundingClientRect().top - document.querySelector('#panel').getBoundingClientRect().top + document.querySelector('#panel').scrollTop")
    assert top < 130, top
    page.locator("#feats button", has_text="pUC ori").first.click()
    card = page.inner_text("#feats .open .in")
    page.locator("#feats button", has_text="pUC ori").first.click()
    assert re.search(r"Copy number\s+\d+ per cell, measured for .+ in E\. coli .+PMID", card), card


@pytest.mark.parametrize("width", [375, 1280, 1440])
def test_the_menu_over_the_map_is_one_line(viewer, width):
    """With and without the count of unnamed reading frames; on a phone the search is a button that opens."""
    page, frame = viewer.page, viewer.frame
    size = page.viewport_size
    page.set_viewport_size({"width": width, "height": 900})
    try:
        page.wait_for_timeout(500)
        tops = frame.evaluate("""() => { const at = (w) => [...document.querySelectorAll('button')].find((b) => b.textContent.trim().startsWith(w)).getBoundingClientRect();
          return ['Cut sites', 'ORFs', 'Translation', 'View'].map((w) => [Math.round(at(w).top), at(w).right <= innerWidth]); }""")
        assert len({t for t, _ in tops}) == 1 and all(inside for _, inside in tops), tops
    finally:
        page.set_viewport_size(size)
        page.wait_for_timeout(300)
