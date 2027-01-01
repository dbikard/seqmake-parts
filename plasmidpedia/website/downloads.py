"""The files of each part that its page offers: GenBank, JSON, FASTA and RDF."""
from __future__ import annotations

import shutil
from pathlib import Path

from plasmidpedia.build import rdf
from plasmidpedia.parts import part_file


def fasta(name: str, seq: str) -> str:
    return "\n".join([f">{name}", *(seq[i:i + 70] for i in range(0, len(seq), 70))]) + "\n"


def write(out: Path) -> None:
    out.mkdir(parents=True)
    parts = {p["slug"]: p for p in rdf.linked_parts()}
    for slug, part in parts.items():
        source = part_file(slug)
        shutil.copyfile(source, out / f"{slug}.json")
        shutil.copyfile(source.with_suffix(".gb"), out / f"{slug}.gb")
        (out / f"{slug}.fasta").write_text(fasta(part["name"], part["_seq"]), encoding="utf-8")
        (out / f"{slug}.ttl").write_text(rdf.part_turtle(part, parts), encoding="utf-8")
