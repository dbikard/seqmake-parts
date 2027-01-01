"""The parts: where their files are, how to read them and how to write them. Everything else asks here.

Each part is one JSON file that somebody wrote (its form: FORMAT.md). Beside it are its GenBank file, built from
the JSON, and for some a longer text (``.md``). Reading gives the record the program works with, and writing turns
it back into the file: see ``plasmidpedia/model/part_format.py``.
"""
from __future__ import annotations

import json
from collections.abc import Iterator
from functools import lru_cache
from pathlib import Path

from plasmidpedia.model import part_format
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
    """The record of one part; an empty dict when there is no such part."""
    f = part_file(slug, root)
    return read_file(f) if f else {}


def read_parts(root: Path = ROOT) -> Iterator[dict]:
    """The record of every part, one after the other."""
    return (read_file(f) for f in part_files(root))


def read_file(file: Path) -> dict:
    """The record of the part in this file."""
    return as_record(_json(file), file.parent)


def as_record(part: dict, folder: Path = ROOT / "parts") -> dict:
    """The record of a part given in the form of a file."""
    names = _names(folder)
    return part_format.expand(part, lambda slug: names.name_of.get(slug, slug), names.papers)


def write_part(record: dict, file: Path | None = None, root: Path = ROOT) -> Path:
    """Write a part the way every part file is written: to ``file``, else to the place its slug gives it. A paper that
    the catalog does not cite yet goes into ``data/papers.json``."""
    file = file or root / "parts" / f"{record['slug']}.json"
    file.parent.mkdir(parents=True, exist_ok=True)
    names = _names(file.parent)
    names.learn(record)
    file.write_text(as_written(record, file.parent), encoding="utf-8")
    return file


def as_written(record: dict, folder: Path = ROOT / "parts") -> str:
    """The text of a part's file."""
    return part_format.as_text(part_format.compact(record, _names(folder).slug_of))


def in_full(slug: str) -> dict:
    """A part's file with the details of its papers written in, to be read without the rest of the catalog."""
    part, papers = _json(part_file(slug)), _names(ROOT / "parts").papers
    cited = [*part.get("references", []), *(s.get("paper") for s in part.get("statements", []))]
    return {**part, "papers": {p: papers[p] for p in cited if isinstance(p, str) and p in papers}}


def write_papers(papers: dict[str, dict], root: Path = ROOT) -> None:
    """``data/papers.json``: every paper the catalog cites, once, in the order of their numbers."""
    def order(key: str) -> tuple:
        kind, _, number = key.partition(":")
        return (1, 0, number) if kind == "doi" else (0, int(number), "")
    file = root / "data" / "papers.json"
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(json.dumps({k: papers[k] for k in sorted(papers, key=order)}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


class _Names:
    """What a file needs from the others: the names of the parts it links to, and its papers."""

    def __init__(self, folder: Path):
        self.root = folder.parent
        file = self.root / "data" / "papers.json"
        self.papers: dict[str, dict] = _json(file) if file.exists() else {}
        self.name_of: dict[str, str] = {}
        self._slugs: dict[str, str] = {}
        self._synonyms: dict[str, str] = {}
        for f in part_files(self.root):
            part = _json(f)
            self._add(f.stem, part.get("name", f.stem), part.get("synonyms", []))

    def _add(self, slug: str, name: str, synonyms: list[str]) -> None:
        self.name_of[slug] = name
        self._slugs[name.lower()] = slug
        for s in synonyms:
            self._synonyms.setdefault(s.lower(), slug)

    def slug_of(self, name: str) -> str:
        if name.lower() in self._slugs:
            return self._slugs[name.lower()]
        return name if name in self.name_of else self._synonyms.get(name.lower(), name)

    def learn(self, record: dict) -> None:
        """A part that is about to be written: its names, and the papers that are new."""
        q = next(f for f in record["features"] if "parent" not in f["qualifiers"])["qualifiers"]
        self._add(record["slug"], q["label"][0], q.get("synonym", []))
        new = {key: part_format.paper(r) for r in record.get("references") or [] if (key := part_format.paper_id(r)) and key not in self.papers}
        if new:
            self.papers |= new
            write_papers(self.papers, self.root)


@lru_cache
def _names(folder: Path) -> _Names:
    return _Names(folder)


def _json(file: Path) -> dict:
    return json.loads(file.read_text(encoding="utf-8"))
