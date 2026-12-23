"""Where the local, uncommitted source stores live (papers, carrier sequences).

There is ONE store per machine: git worktrees all use the main checkout's, so a paper deposited from
one of them is found from every other. Set ``DNA_PARTS_SOURCES`` to keep the stores elsewhere."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def store_dir(name: str) -> Path:
    override = os.environ.get("DNA_PARTS_SOURCES")
    if override:
        return Path(override).expanduser() / name
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--path-format=absolute", "--git-common-dir"],
                             capture_output=True, text=True, check=True).stdout.strip()
        if Path(out).name == ".git":
            return Path(out).parent / "sourcing" / name
    except (OSError, subprocess.CalledProcessError):
        pass
    return ROOT / "sourcing" / name
