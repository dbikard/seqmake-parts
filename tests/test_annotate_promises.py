"""What the annotation page promises: the sequence stays in the browser, it works
offline once loaded, and nothing on the site depends on a lab's own registry."""
import functools
import http.server
import re
import threading
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "tools" / "site_templates" / "annotate"
SITE = ROOT / "site"


def test_the_only_way_out_is_the_ncbi_button():
    """The page's own code posts nothing: no fetch of anything but its own files, and
    one form, submitted by the visitor, that names what it sends."""
    code = "".join((PAGE / f).read_text(encoding="utf-8") for f in ("page.js", "worker.js", "sw.js", "annotate_page.py", "insights.py", "design.py"))
    assert not re.search(r"XMLHttpRequest|sendBeacon|WebSocket|EventSource|pyfetch|import (urllib|requests)", code)
    hosts = set(re.findall(r"https?://([a-z0-9.-]+)", code))
    assert hosts <= {"blast.ncbi.nlm.nih.gov", "w3id.org"}      # w3id: part identifiers, never fetched
    assert code.count("<form") == 1 and "Search at NCBI (sends this" in code


def test_nothing_shipped_refers_to_a_lab_registry():
    shipped = [*PAGE.iterdir(), ROOT / "tools" / "site_templates" / "index.html", *(ROOT / "stories").glob("*.json"),
               ROOT / "tools" / "build_site.py", ROOT / "tools" / "build_catalog.py"]
    for f in shipped:
        text = f.read_text(encoding="utf-8") if f.is_file() else ""
        assert not re.search(r"seqmake-registry|seqmake\.toml|SEQMAKE_CONFIG|/mnt/|/home/(?!pyodide)", text), f.name


@pytest.mark.skipif(not (SITE / "pyodide").exists() or not (SITE / "annotate").exists(),
                    reason="site not built (tools/build_site.py, then tools/fetch_pyodide.py)")
def test_offline_and_no_request_carries_the_sequence():
    sync_api = pytest.importorskip("playwright.sync_api")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(SITE)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    seq = "".join((SITE / "annotate" / "example-pUC19.fasta").read_text().splitlines()[1:])
    sent, errors = [], []
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        ctx = browser.new_context()
        ctx.on("request", lambda r: sent.append((r.method, r.url, r.post_data or "")))
        page = ctx.new_page()
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto(f"http://127.0.0.1:{srv.server_port}/annotate/")
        page.wait_for_function("/^Ready/.test(document.getElementById('status').textContent)", timeout=90000)
        ctx.set_offline(True)
        page.fill("#seq", seq)
        page.click("#go")
        page.wait_for_function("!document.getElementById('result').hidden", timeout=60000)
        page.wait_for_timeout(500)
        assert "AmpR" in page.inner_text("#rfacts") and page.locator("#stories article").count()
        # the viewer loads its own file a second time, inside its frame: offline too
        page.wait_for_function("""() => /RE sites/.test(
            document.querySelector('#view iframe')?.contentDocument?.body?.innerText)""", timeout=15000)
        browser.close()
    srv.shutdown()
    assert not errors
    outside = [r for r in sent if not r[1].startswith((f"http://127.0.0.1:{srv.server_port}/", "blob:", "data:", "about:"))]
    assert not outside
    assert all(m == "GET" and seq[:40] not in u and not body for m, u, body in sent)
