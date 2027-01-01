"""The parts: where their files are, how to read them and how to write them. Everything else asks here.

Each part is one JSON file that somebody wrote, some with a longer text (``.md``) beside it. The program works with the
part as the file has it: the fields of FORMAT.md, and no other form in between.
"""
from __future__ import annotations

import json
from collections.abc import Iterable, Iterator
from functools import lru_cache
from pathlib import Path

from plasmidpedia.model.part_format import as_text, tidy
from plasmidpedia.paths import ROOT


def part_files(root: Path = ROOT) -> list[Path]:
    """Every part's JSON file, by name."""
    return sorted(root.glob("parts/*.json"), key=lambda f: f.name)


def genbank_file(slug: str, root: Path = ROOT) -> Path:
    """Where ``plasmidpedia build`` puts the GenBank file of a part."""
    return root / "built" / "parts" / f"{slug}.gb"


def part_file(slug: str, root: Path = ROOT) -> Path | None:
    """One part's JSON file, or None when there is no such part."""
    file = root / "parts" / f"{slug}.json"
    return file if file.exists() else None


def read_file(file: Path) -> dict:
    return json.loads(file.read_text(encoding="utf-8"))


def read_part(slug: str, root: Path = ROOT) -> dict:
    """One part; an empty dict when there is no such part."""
    f = part_file(slug, root)
    return read_file(f) if f else {}


def read_parts(root: Path = ROOT) -> Iterator[dict]:
    """Every part, one after the other."""
    return (read_file(f) for f in part_files(root))


def write_part(part: dict, file: Path | None = None, root: Path = ROOT) -> Path:
    """Write a part the way every part file is written: to ``file``, else to the place its slug gives it."""
    file = file or root / "parts" / f"{part['slug']}.json"
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(as_text(tidy(part)), encoding="utf-8")
    return file


def untidy(files: Iterable[Path]) -> list[Path]:
    """Those of the files that are not written that way."""
    return [f for f in files if f.read_text(encoding="utf-8") != as_text(tidy(read_file(f)))]


@lru_cache
def names(root: Path = ROOT) -> dict[str, str]:
    """Slug -> name of every part, to show a link by the name of the part it leads to."""
    return {f.stem: read_file(f).get("name", f.stem) for f in part_files(root)}


def in_full(slug: str) -> dict:
    """A part's file with the details of its papers written in, to be read without the rest of the catalog."""
    part, papers = read_part(slug), read_papers()
    cited = [*part.get("references", []), *(s.get("paper") for s in part.get("statements", []))]
    return {**part, "bibliography": {p: papers[p] for p in cited if isinstance(p, str) and p in papers}}


def read_papers(root: Path = ROOT) -> dict[str, dict]:
    """``data/papers.json``: ``pmid:123`` or ``doi:10...`` -> authors, title, journal and DOI of every paper cited."""
    file = root / "data" / "papers.json"
    return read_file(file) if file.exists() else {}


def write_papers(papers: dict[str, dict], root: Path = ROOT) -> None:
    """Every paper the catalog cites, once, in the order of their numbers."""
    def order(key: str) -> tuple:
        kind, _, number = key.partition(":")
        return (1, 0, number) if kind == "doi" else (0, int(number), "")
    file = root / "data" / "papers.json"
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(json.dumps({k: papers[k] for k in sorted(papers, key=order)}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
