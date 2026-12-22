"""The embedded viewer, used as a visitor does: a real mouse, wheel and keyboard on
the built annotation page (the viewer draws in an iframe, where it once missed every
mouse release and click outside a menu)."""
import functools
import http.server
import threading
from pathlib import Path

import pytest

SITE = Path(__file__).resolve().parent.parent / "site"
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
        self.frame = page.query_selector("#view iframe").content_frame()

    def at(self, x, y):
        """A point of the iframe, on the page."""
        box = self.page.query_selector("#view iframe").bounding_box()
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
        yield page
        browser.close()
    srv.shutdown()


@pytest.fixture
def viewer(browser_page):
    page = browser_page
    page.evaluate("document.getElementById('result').hidden = true")
    page.set_input_files("input[type=file]", str(SITE / "annotate" / "example-pUC19.fasta"))
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.wait_for_function("""() => { const f = document.querySelector('#view iframe');
      return f?.contentDocument && /RE sites/.test(f.contentDocument.body?.innerText); }""", timeout=10000)
    page.evaluate("document.querySelector('#view iframe').scrollIntoView({block: 'center', behavior: 'instant'})")
    page.wait_for_timeout(900)              # the page scrolls to the result by itself first
    page.evaluate("document.querySelector('#view iframe').scrollIntoView({block: 'center', behavior: 'instant'})")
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


def test_columns_resize_and_menus_close(viewer):
    mouse, frame = viewer.page.mouse, viewer.frame
    handle = frame.locator('div[style*="col-resize"]').first
    box = handle.bounding_box()
    mouse.move(box["x"] + 3, box["y"] + 100)
    mouse.down()
    mouse.move(box["x"] + 43, box["y"] + 100, steps=5)
    mouse.up()
    assert 30 < handle.bounding_box()["x"] - box["x"] < 50
    count = "() => document.querySelectorAll('*').length"
    closed = frame.evaluate(count)
    frame.locator('button:has-text("Orientation")').click()
    viewer.page.wait_for_timeout(200)
    assert frame.evaluate(count) > closed
    mouse.click(*viewer.at(450, 545))
    viewer.page.wait_for_timeout(200)
    assert frame.evaluate(count) == closed


def test_nothing_is_cut_at_the_edge_of_the_map_or_the_list(viewer):
    cut = viewer.frame.evaluate("""() => [...document.querySelectorAll('svg text, td, th')].filter(t => {
      const r = t.getBoundingClientRect(), p = t.closest('.overflow-y-auto');
      if (!r.width || !p) return false;
      const b = p.getBoundingClientRect();
      return r.left < b.left - 1 || r.right > b.right + 1;
    }).map(t => t.textContent)""")
    assert not cut
    assert "blaTEM-116" in viewer.frame.evaluate("() => [...document.querySelectorAll('svg text')].map(t => t.textContent)")
