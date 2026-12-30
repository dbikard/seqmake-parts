"""Every word and button on the pages stands out from what is behind it, in light and dark, and no name is squeezed."""
import functools
import http.server
import threading
from pathlib import Path

import pytest

SITE = Path(__file__).resolve().parents[1] / "site"
pytestmark = pytest.mark.skipif(not (SITE / "pyodide").exists(), reason="site not built")

# text (or a button's label) against the first opaque background behind it, as WCAG counts contrast
FAINT = """() => {
  const rgb = (c) => { const m = c.match(/[\\d.]+/g).map(Number); return m.length < 4 ? [...m, 1] : m; };
  const lum = ([r, g, b]) => [r, g, b].map((v) => (v /= 255) <= .03928 ? v / 12.92 : ((v + .055) / 1.055) ** 2.4).reduce((s, v, i) => s + v * [.2126, .7152, .0722][i], 0);
  const out = [];
  for (const el of document.querySelectorAll("a,button,p,h1,h2,h3,b,small,span,li")) {
    if (el.closest(".seqv,.map,svg") || !el.checkVisibility({ opacityProperty: true, visibilityProperty: true }) || ![...el.childNodes].some((n) => n.nodeType === 3 && n.data.trim())) continue;
    let back = el; while (back && rgb(getComputedStyle(back).backgroundColor)[3] < 1) back = back.parentElement;
    const a = lum(rgb(getComputedStyle(el).color)), b = back ? lum(rgb(getComputedStyle(back).backgroundColor)) : 1;
    const ratio = (Math.max(a, b) + .05) / (Math.min(a, b) + .05);
    if (ratio < 3) out.push(`${el.tagName} "${el.textContent.trim().slice(0, 40)}" ${ratio.toFixed(1)}`);
  }
  return out; }"""


@pytest.fixture(scope="module")
def base():
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(SITE)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_port}/"
    srv.shutdown()


@pytest.mark.parametrize("theme", ["light", "dark"])
def test_every_word_and_button_can_be_read(base, theme):
    sync_api = pytest.importorskip("playwright.sync_api")
    gene = "ATG" + "GCTGATCGTAAACTGTCT" * 30 + "TAA"
    seq = (SITE / "annotate" / "example-pUC19.fasta").read_text().split("\n", 1)[1].replace("\n", "") + gene
    n = len(seq)
    gb = (f"LOCUS       mine {n} bp    DNA     circular SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n"
          f"     CDS             {n - len(gene) + 1}..{n}\n                     /gene=\"myOwnGene12\"\nORIGIN\n"
          + "\n".join(f"{i + 1:>9} {seq[i:i + 60].lower()}" for i in range(0, n, 60)) + "\n//\n")
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        page = browser.new_page(viewport={"width": 1280, "height": 950}, color_scheme=theme)
        for path in ("", "parts/", "parts/tetR/"):
            page.goto(base + path)
            assert not (bad := page.evaluate(FAINT)), (path, bad)
        page.goto(base + "annotate/")
        page.wait_for_function("/^Ready/.test(document.getElementById('status').textContent)", timeout=90000)
        page.set_input_files("input[type=file]", {"name": "mine.gb", "mimeType": "text/plain", "buffer": gb.encode()})
        page.wait_for_selector("#feats > li", state="visible", timeout=90000)
        cards = page.locator("#feats > li")
        for i in range(cards.count()):
            page.locator("#feats > li > button").nth(i).click()
            assert not (bad := page.evaluate(FAINT)), (i, bad)
        name = page.locator("#feats b", has_text="myOwnGene12").first
        assert name.evaluate("(b) => b.getBoundingClientRect().height") < 40, "a name without a symbol is squeezed"
        browser.close()
