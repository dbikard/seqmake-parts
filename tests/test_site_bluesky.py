"""The file that lets the Bluesky account use the address of the site as its name."""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import build_site  # noqa: E402


def test_the_identifier_is_a_bare_did():
    assert re.fullmatch(r"did:plc:[a-z2-7]{24}", build_site.BLUESKY_DID)


def test_the_hidden_folder_is_published():
    # the upload action leaves out names that start with a dot unless it is told otherwise
    assert "include-hidden-files: true" in (ROOT / ".github" / "workflows" / "pages.yml").read_text()
