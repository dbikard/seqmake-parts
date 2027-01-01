"""The files of each part that its page offers: GenBank, JSON, FASTA and RDF."""
from __future__ import annotations

import shutil
from pathlib import Path

from plasmidpedia.build import rdf
from plasmidpedia.build.catalog import all_parts
from plasmidpedia.model.part_format import as_text
from plasmidpedia.parts import genbank_file, in_full, read_part


def fasta(name: str, seq: str) -> str:
    return "\n".join([f">{name}", *(seq[i:i + 70] for i in range(0, len(seq), 70))]) + "\n"


def write(out: Path) -> None:
    out.mkdir(parents=True)
    parts = {p["slug"]: p for p in all_parts()}
    for slug, part in parts.items():
        (out / f"{slug}.json").write_text(as_text(in_full(slug)), encoding="utf-8")
        shutil.copyfile(genbank_file(slug), out / f"{slug}.gb")
        (out / f"{slug}.fasta").write_text(fasta(part["name"], read_part(slug)["sequence"].upper()), encoding="utf-8")
        (out / f"{slug}.ttl").write_text(rdf.part_turtle(part, parts), encoding="utf-8")
