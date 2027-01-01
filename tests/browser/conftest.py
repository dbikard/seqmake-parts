"""What the tests in a real browser share: the built site, a web server for it, and the browser.

Without the site (``plasmidpedia site``) or a browser (``python -m playwright install chromium``) a test that
needs them is skipped. On GitHub a skipped one fails the job."""
import functools
import http.server
import threading

import pytest

from plasmidpedia import paths

SITE = paths.ROOT / "site"


class _Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass


@pytest.fixture(scope="session")
def site():
    """The folder of the built site."""
    if not all((SITE / x).exists() for x in ("pyodide", "annotate", "assets/sequences.json", "proteins")):
        pytest.skip("site not built (plasmidpedia site)")
    return SITE


@pytest.fixture(scope="session")
def serve():
    """``serve(folder)`` gives the address at which the folder is served."""
    servers = []

    def start(folder) -> str:
        servers.append(http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(_Quiet, directory=str(folder))))
        threading.Thread(target=servers[-1].serve_forever, daemon=True).start()
        return f"http://127.0.0.1:{servers[-1].server_port}/"
    yield start
    for server in servers:
        server.shutdown()


@pytest.fixture(scope="session")
def address(site, serve):
    """Where the built site is served."""
    return serve(site)


@pytest.fixture(scope="session")
def browser():
    sync_api = pytest.importorskip("playwright.sync_api")
    with sync_api.sync_playwright() as p:
        try:
            chromium = p.chromium.launch()
        except sync_api.Error:
            pytest.skip("no browser installed")
        yield chromium
        chromium.close()
