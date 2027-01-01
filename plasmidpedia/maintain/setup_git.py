"""Git settings for this clone, once after cloning: the quick checks run before every push."""
from __future__ import annotations

import subprocess

from plasmidpedia.paths import ROOT


def main() -> int:
    subprocess.run(["git", "config", "core.hooksPath", "plasmidpedia/maintain/hooks"], cwd=ROOT, check=True)
    print("git: the quick checks run before a push")
    return 0
