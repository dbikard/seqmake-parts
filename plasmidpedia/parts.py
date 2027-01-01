"""The parts: where their files are, how to read them and how to write them. Everything else asks here.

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
    return sorted(root.glob("parts/*.json"), key=lambda f: f.name)


def genbank_files(root: Path = ROOT) -> list[Path]:
    """Every part's GenBank file, by name."""
    return sorted(root.glob("parts/*.gb"), key=lambda f: f.name)


def part_file(slug: str, root: Path = ROOT) -> Path | None:
    """One part's JSON file, or None when there is no such part."""
    file = root / "parts" / f"{slug}.json"
    return file if file.exists() else None


def read_part(slug: str, root: Path = ROOT) -> dict:
    """One part as its file says it; an empty dict when there is no such part."""
    f = part_file(slug, root)
    return json.loads(f.read_text(encoding="utf-8")) if f else {}


def read_parts(root: Path = ROOT) -> Iterator[dict]:
    """Every part, one after the other."""
    return (json.loads(f.read_text(encoding="utf-8")) for f in part_files(root))


def write_part(part: dict, file: Path | None = None, root: Path = ROOT) -> Path:
    """Write a part the way every part file is written: to ``file``, else to the place its slug gives it."""
    file = file or root / "parts" / f"{part['slug']}.json"
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(as_written(part), encoding="utf-8")
    return file


def as_written(part: dict) -> str:
    return json.dumps(part, indent=2, ensure_ascii=False) + "\n"
