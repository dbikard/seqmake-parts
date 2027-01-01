"""Write each part's GenBank file from its JSON."""
from __future__ import annotations

from plasmidpedia.model.genbank import write_gb_from_json
from plasmidpedia.parts import part_files, read_file


def main() -> None:
    files = part_files()
    for f in files:
        write_gb_from_json(read_file(f), f.with_suffix(".gb"))
    print(f"{len(files)} GenBank files written")
