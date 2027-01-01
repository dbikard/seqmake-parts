"""The parts: where their files are and how to read them. Everything else asks here.

Each part is one JSON file that somebody wrote. Beside it are its GenBank file, built from the JSON, and for some a
longer text (``.md``).
"""
from __future__ import annotations

import json
from collections.abc import Iterator
from pathlib import Path

from plasmidpedia.paths import ROOT


def part_files(root: Path = ROOT) -> list[Path]:
    """Every part's JSON file, by name."""
    return sorted(root.glob("parts/*/*.json"), key=lambda f: f.name)


def part_file(slug: str, root: Path = ROOT) -> Path | None:
    """One part's JSON file, or None when there is no such part."""
    return next(root.glob(f"parts/*/{slug}.json"), None)


def read_part(slug: str, root: Path = ROOT) -> dict:
    """One part as its file says it; an empty dict when there is no such part."""
    f = part_file(slug, root)
    return json.loads(f.read_text(encoding="utf-8")) if f else {}


def read_parts(root: Path = ROOT) -> Iterator[dict]:
    """Every part, one after the other."""
    return (json.loads(f.read_text(encoding="utf-8")) for f in part_files(root))
