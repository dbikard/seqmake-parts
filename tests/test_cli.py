"""Every script of the project has its command, and every command its script."""
import re
import subprocess
import sys

import pytest

from plasmidpedia.cli import COMMANDS, overview
from plasmidpedia.paths import ROOT


def test_every_script_has_a_command():
    scripts = {".".join(f.relative_to(ROOT / "plasmidpedia").with_suffix("").parts) for f in (ROOT / "plasmidpedia").rglob("*.py")
               if re.search(r"^def main\(", f.read_text(encoding="utf-8"), re.M)}
    assert scripts - {"cli"} == {module for module, _ in COMMANDS.values()}
    assert all(name in overview() for name in COMMANDS)


def test_the_guides_name_commands_that_exist():
    for f in [*ROOT.glob("*.md"), *(ROOT / "guides").glob("*.md"), *(ROOT / ".claude").rglob("*.md"), *(ROOT / ".github").rglob("*.y*ml")]:
        for words in re.findall(r"(?:^|`|-m )plasmidpedia ((?:check |build )?[a-z-]+)", f.read_text(encoding="utf-8"), re.M):
            words = words.strip()
            assert words in COMMANDS or words.split()[0] in COMMANDS or words == "help", f"{f.name}: plasmidpedia {words}"


@pytest.mark.parametrize("name", ["site", "new", "check", "changes"])
def test_help_tells_what_a_command_does(name):
    done = subprocess.run([sys.executable, "-m", "plasmidpedia", name, "--help"], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0 and len(done.stdout) > 100
