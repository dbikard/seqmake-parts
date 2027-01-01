"""The releases of the catalog (``releases.json``), and the parts of the last one, for the citation on each part's page."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from plasmidpedia.paths import DATA, ROOT

RELEASES = ROOT / "releases.json"
PARTS = DATA / "release_parts.json"      # the parts of the last release and their sequences, for the citation on each part page


def load(root: Path = ROOT) -> list[dict]:
    f = root / "releases.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else []


def latest(root: Path = ROOT) -> dict | None:
    rel = load(root)
    return rel[-1] if rel else None


def fingerprint(part: dict) -> str:
    return hashlib.sha256((part.get("sequence") or "").upper().encode()).hexdigest()[:12]


def released_parts() -> dict[str, str]:
    return json.loads(PARTS.read_text(encoding="utf-8")) if PARTS.exists() else {}
