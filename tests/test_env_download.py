"""A busy server is asked again; a page that is not there is not."""
import http.server
import sys
import threading
import urllib.error
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from env import download  # noqa: E402


@pytest.fixture
def server():
    class Handler(http.server.BaseHTTPRequestHandler):
        answers, asked = [], 0

        def do_GET(self):
            Handler.asked += 1
            self.send_response(Handler.answers.pop(0))
            self.end_headers()
            self.wfile.write(b"bytes")

        def log_message(self, *a):
            pass
    s = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=s.serve_forever, daemon=True).start()
    yield Handler, f"http://127.0.0.1:{s.server_port}/"
    s.shutdown()


def test_a_busy_server_is_asked_again(server):
    handler, url = server
    handler.answers = [503, 429, 200]
    assert download(url, wait=0) == b"bytes" and handler.asked == 3


@pytest.mark.parametrize("answers, asked", [([404], 1), ([503] * 3, 3)])
def test_it_gives_up(server, answers, asked):
    handler, url = server
    handler.answers = list(answers)
    with pytest.raises(urllib.error.HTTPError):
        download(url, tries=3, wait=0)
    assert handler.asked == asked
