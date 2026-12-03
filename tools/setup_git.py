#!/usr/bin/env python3
"""Configure this clone's git for the catalog (run once after cloning).

Registers the ``generated`` merge driver named in ``.gitattributes``: on a merge
or rebase, a generated file (catalog.json, index.json, llms.txt, the RDF, each
part's .gb) keeps our side instead of conflicting. They are rebuilt from the
merged part JSON afterwards, so run ``python tools/check_all.py`` (it
regenerates them and fails if they are stale) before committing the merge.

GitHub's web merge does not use local drivers; a PR that conflicts only in
generated files is fixed by merging main locally, regenerating and pushing.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> int:
    for key, val in [("merge.generated.name", "keep ours; regenerate with tools/check_all.py"),
                     ("merge.generated.driver", "true")]:
        subprocess.run(["git", "config", key, val], cwd=ROOT, check=True)
    print("git: generated files now merge by keeping our side; "
          "run python tools/check_all.py after a merge to rebuild them")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
