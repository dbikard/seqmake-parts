"""Write each part's GenBank file from its JSON."""
from __future__ import annotations

import json

from plasmidpedia.model.genbank import write_gb_from_json
from plasmidpedia.parts import part_files


def main() -> None:
    files = part_files()
    for f in files:
        write_gb_from_json(json.loads(f.read_text(encoding="utf-8")), f.with_suffix(".gb"))
    print(f"{len(files)} GenBank files written")
