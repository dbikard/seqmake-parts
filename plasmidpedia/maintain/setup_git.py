"""Git settings for this clone, once after cloning.

A merge keeps our side of a generated file (``.gitattributes`` names them) instead of stopping on it; ``plasmidpedia
check`` rebuilds them afterwards. The quick checks run before every push.
"""
from __future__ import annotations

import subprocess

from plasmidpedia.paths import ROOT


def main() -> int:
    for key, value in (("merge.generated.name", "keep ours, then run plasmidpedia check"), ("merge.generated.driver", "true"),
                       ("core.hooksPath", "plasmidpedia/maintain/hooks")):
        subprocess.run(["git", "config", key, value], cwd=ROOT, check=True)
    print("git: generated files merge without a conflict (run plasmidpedia check after a merge), and the quick checks run before a push")
    return 0
