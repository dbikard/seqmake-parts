"""Write each part's GenBank file, ``built/parts/<slug>.gb``."""
from __future__ import annotations

from pathlib import Path

from plasmidpedia.model import genbank
from plasmidpedia.parts import genbank_file, part_files, read_file, read_papers
from plasmidpedia.paths import ROOT


def main(root: Path = ROOT) -> None:
    files = {genbank_file(f.stem, root): f for f in part_files(root)}
    folder = genbank_file("", root).parent
    folder.mkdir(parents=True, exist_ok=True)
    for old in set(folder.glob("*.gb")) - set(files):       # of a part that was renamed or withdrawn
        old.unlink()
    papers = read_papers()
    for out, f in files.items():
        out.write_text(genbank.text(read_file(f), f.with_suffix(".md").exists(), papers), encoding="utf-8")
    print(f"{len(files)} GenBank files")
