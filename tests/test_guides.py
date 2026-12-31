"""The guides name what is there: every script in tools/ has its line in DEVELOPING.md."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_every_script_is_listed_once():
    text = (ROOT / "DEVELOPING.md").read_text(encoding="utf-8")
    listed = re.findall(r"^\| `(\w+\.py)` \|", text.split("## The scripts in `tools/`")[1], re.M)
    assert len(listed) == len(set(listed)), "a script is listed twice"
    assert set(listed) == {p.name for p in (ROOT / "tools").glob("*.py")}
