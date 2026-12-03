"""Local settings for the networked tools: read ``.env`` and NCBI etiquette.

``.env`` (git-ignored, at the repo root) holds tokens such as ``ADDGENE_TOKEN``
and ``NCBI_API_KEY``. Tools call :func:`load_env` once so they work without the
user exporting those variables first; values already in the environment win.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TOOL = "seqmake-parts"


def load_env(path: Path | None = None) -> dict[str, str]:
    """Set every ``KEY=value`` of ``.env`` that is not already in ``os.environ``.

    Blank lines and ``#`` comments are skipped; surrounding quotes are removed.
    Returns the pairs it set."""
    p = path or ROOT / ".env"
    done: dict[str, str] = {}
    if not p.is_file():
        return done
    for line in p.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip().removeprefix("export ").strip()
        val = val.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = val
            done[key] = val
    return done


def ncbi_params(params: dict | None = None) -> dict:
    """E-utilities parameters with the tool name and, when set, ``NCBI_API_KEY``
    (which raises NCBI's limit from 3 to 10 requests per second)."""
    out = dict(params or {})
    out.setdefault("tool", TOOL)
    key = os.environ.get("NCBI_API_KEY", "").strip()
    if key:
        out["api_key"] = key
    return out
