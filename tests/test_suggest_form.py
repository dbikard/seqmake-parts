"""The suggestion form, used as a visitor does: what it sends, and what it keeps back."""
import functools
import http.server
import re
import threading
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pytest

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"


def test_the_guide_the_agents_are_sent_to_exists():
    js = (ROOT / "tools" / "site_templates" / "suggest.js").read_text(encoding="utf-8")
    guide = (ROOT / "FIXING.md").read_text(encoding="utf-8")
    assert "FIXING.md" in js and "## Add a missing part" in guide
    for tool in re.findall(r"tools/\w+\.py", guide):
        assert (ROOT / tool).exists(), tool


@pytest.fixture(scope="module")
def page():
    if not (SITE / "pyodide").exists() or not (SITE / "assets" / "suggest.js").exists():
        pytest.skip("site not built (tools/build_site.py, then tools/fetch_pyodide.py)")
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
        ctx = browser.new_context(permissions=["clipboard-read", "clipboard-write"])
        ctx.route("https://github.com/**", lambda r: r.fulfill(body="ok"))
        pg = ctx.new_page()
        pg.base = f"http://127.0.0.1:{srv.server_port}/"
        yield pg
        browser.close()
    srv.shutdown()


def sent(page):
    with page.context.expect_page() as new:
        page.click("#sg-gh")
    new.value.wait_for_load_state()
    url = new.value.url
    new.value.close()
    return url, {k: v[0] for k, v in parse_qs(urlparse(url).query).items()}


def test_a_story_suggestion_names_the_part_the_text_and_the_file(page):
    page.goto(page.base + "parts/lacZ_alpha/")
    page.locator(".story .sugbtn, .sugbtn[data-field=story]").first.click()
    page.fill("#sg-new", "Say which strain.")
    page.fill("#sg-src", "PMID 1093175")
    _, q = sent(page)
    now = page.inner_text("#sg-now")
    assert set(q) == {"title", "body"} and "lacZ_alpha" in q["title"] and len(now) > 50
    for text in ("lacZ_alpha", "story", now.split("\n")[0], "Say which strain.", "PMID 1093175"):
        assert text in q["body"], text                      # every box reaches GitHub
    page.click("#sg-agent")
    page.wait_for_function("document.getElementById('sg-note').textContent.startsWith('Copied')")
    text = page.evaluate("navigator.clipboard.readText()")
    file = re.search(r"File: (\S+)", text)[1]
    assert (ROOT / file).exists() and "FIXING.md" in text and "Say which strain." in text
    page.keyboard.press("Escape")
    assert not page.locator("dialog[open]").count()


def test_the_visitors_sequence_is_sent_only_if_they_tick_it(page):
    page.goto(page.base + "annotate/")
    insert = "GATTACACCTGAGTCA" * 60                       # nothing the catalog knows
    page.fill("#q", insert)
    page.keyboard.press("Enter")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.locator("#gaps .sugbtn").first.click()
    page.fill("#sg-name", "my insert")
    url, q = sent(page)
    assert set(q) == {"title", "body"} and "my insert" in q["title"] and "my insert" in q["body"]
    assert insert[:20] not in url
    page.check("#sg-priv")
    assert insert[:20] in page.inner_text("#sg-privt")      # shown before it is sent
    assert insert[:20] in sent(page)[1]["body"]


def test_every_page_has_a_link_to_report_a_mistake(page):
    pages = [p for p in SITE.rglob("index.html") if "pyodide" not in p.parts]
    without = [str(p.relative_to(SITE)) for p in pages if 'data-suggest="mistake"' not in p.read_text(encoding="utf-8")
               and "http-equiv" not in p.read_text(encoding="utf-8")]
    assert len(pages) > 1000 and not without, without[:5]
    page.goto(page.base + "parts/EGFP/")
    page.locator("footer [data-suggest=mistake]").click()
    assert page.inner_text("#sg-t") == "Report a mistake"
    page.fill("#sg-new", "The excitation peak is wrong.")
    url, q = sent(page)
    assert "EGFP" in q["title"] and "The excitation peak is wrong." in q["body"]
    # an annotated plasmid fills the window and has no footer: the link is under its feature list
    page.goto(page.base + "annotate/")
    assert page.locator(".acts [data-suggest=mistake]").count() == 1
