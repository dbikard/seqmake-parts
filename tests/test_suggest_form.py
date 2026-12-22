"""The suggestion form, used as a visitor does: what it sends, and what it keeps back."""
import functools
import http.server
import re
import threading
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pytest
import yaml

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
FORMS = ROOT / ".github" / "ISSUE_TEMPLATE"


def test_the_form_fills_fields_that_the_issue_templates_have():
    js = (ROOT / "tools" / "site_templates" / "suggest.js").read_text(encoding="utf-8")
    body = js[js.index("function fields()"):js.index("function issueUrl()")]
    for template, block in zip(("new-part.yml", "suggestion.yml"), body.split("return {")[1:]):
        ids = {f["id"] for f in yaml.safe_load((FORMS / template).read_text())["body"] if "id" in f}
        sent = set(re.findall(r"(\w+):", block.split("};")[0])) - {"template", "title"}
        assert template in block and sent == ids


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
    assert q["template"] == "suggestion.yml" and q["part"] == "lacZ_alpha" and q["where"] == "story"
    assert q["proposed"] == "Say which strain." and q["evidence"] == "PMID 1093175" and len(q["now"]) > 50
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
    page.fill("#seq", insert)
    page.wait_for_function("!document.getElementById('go').disabled")
    page.click("#go")
    page.wait_for_function("!document.getElementById('result').hidden", timeout=90000)
    page.locator("#gaps .sugbtn").first.click()
    page.fill("#sg-name", "my insert")
    url, q = sent(page)
    assert q["template"] == "new-part.yml" and q["name"] == "my insert"
    assert "sequence" not in q and insert[:20] not in url
    page.check("#sg-priv")
    assert insert[:20] in page.inner_text("#sg-privt")      # shown before it is sent
    assert insert[:20] in sent(page)[1]["sequence"]
