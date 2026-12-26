#!/usr/bin/env python3
"""The parts as feature libraries for other programs: SnapGene, Benchling, Geneious, ApE,
pLannotate and the annotation engine. Called by build_site.py, which puts them in site/downloads/; never committed.

    python tools/build_exports.py <folder>

A part shorter than MIN_DNA bases or MIN_PROTEIN residues is left out: these programs annotate every
match, and one so short is found by chance.
"""
from __future__ import annotations

import csv
import io
import json
import shutil
import struct
import sys
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parent.parent
MIN_DNA, MIN_PROTEIN = 12, 6
LICENSE = "Plasmidpedia parts, https://w3id.org/seqmake/parts, CC BY 4.0"
# one codon for each residue: a gene of the catalog is a protein, and a SnapGene file holds DNA
CODON = dict(zip("ACDEFGHIKLMNPQRSTVWY*",
                 "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT TAA".split()))


def parts() -> list[dict]:
    """Every part long enough to be looked for: slug, name, type, color, description, sequence."""
    signs = json.loads((ROOT / "tools" / "site_templates" / "type_signs.json").read_text(encoding="utf-8"))
    out = []
    for f in sorted((ROOT / "parts").glob("*/*.json")):
        p = json.loads(f.read_text(encoding="utf-8"))
        protein, seq = p["molecule_type"] == "protein", p["sequence"].upper().rstrip("*")
        if len(seq) >= (MIN_PROTEIN if protein else MIN_DNA):
            main = p["features"][0]
            out.append({"slug": p["slug"], "name": main["qualifiers"]["label"][0], "type": main["type"], "protein": protein,
                        "color": signs[p["part_type"]]["color"], "about": " ".join(p["description"].split()), "seq": seq})
    return sorted(out, key=lambda p: p["name"].lower())


def _table(rows, **how) -> str:
    out = io.StringIO()
    csv.writer(out, lineterminator="\n", **how).writerows(rows)
    return out.getvalue()


def benchling(ps) -> str:
    return _table([["Name", "Feature", "Type", "Color", "Match type"]]
                  + [[p["name"], p["seq"], p["type"], p["color"], "protein" if p["protein"] else "nucleotide"] for p in ps])


def ape(ps) -> str:
    """Name, sequence, type, forward and reverse color; ApE looks for DNA only."""
    return "".join("\t".join([p["name"], p["seq"], p["type"], p["color"], p["color"], "0"]) + "\n" for p in ps if not p["protein"])


def fasta(ps) -> str:
    return "".join(f">{p['slug']}\n{p['seq']}\n" for p in ps)


def plannotate(ps) -> dict[str, str]:
    about = lambda ps: _table([["sseqid", "name", "type", "blurb"]] + [[p["slug"], p["name"], p["type"], p["about"]] for p in ps])
    dna, protein = [p for p in ps if not p["protein"]], [p for p in ps if p["protein"]]
    return {"dna.fasta": fasta(dna), "dna.csv": about(dna), "protein.fasta": fasta(protein), "protein.csv": about(protein),
            "build.sh": PLANNOTATE, "LICENSE.txt": LICENSE + "\n"}


PLANNOTATE = """#!/bin/sh
# Build a pLannotate 2 database from the Plasmidpedia parts. Run in this folder, then:
#   plannotate batch -i my_plasmid.gb -y plasmidpedia/databases.yml -o results
set -e
plannotate makedb -i dna.fasta -n plasmidpedia_dna -m blastn -c dna.csv -o plasmidpedia --no-builtins
plannotate makedb -i protein.fasta -n plasmidpedia_protein -m diamond -c protein.csv -o plasmidpedia --no-builtins -y plasmidpedia/protein.yml
grep -v '^---' plasmidpedia/protein.yml >> plasmidpedia/databases.yml
rm plasmidpedia/protein.yml
"""


def _feature(p, start: int, end: int) -> SeqFeature:
    return SeqFeature(SimpleLocation(start, end, None if p.get("aa") else 1), type=p["type"],
                      qualifiers={"label": [p["name"]], "note": [p["about"], f"https://w3id.org/seqmake/parts/part/{p['slug']}"]})


def genbank(ps, protein: bool) -> str:
    """One annotated record for each part, for Geneious."""
    out = io.StringIO()
    for p in (p for p in ps if p["protein"] == protein):
        r = SeqRecord(Seq(p["seq"]), id=p["slug"], name=p["slug"][:16], description=p["name"],
                      annotations={"molecule_type": "protein" if protein else "DNA", "topology": "linear"})
        r.features = [_feature({**p, "aa": protein}, 0, len(p["seq"]))]
        SeqIO.write(r, out, "genbank")
    return out.getvalue()


def snapgene(ps) -> bytes:
    """A SnapGene file with all the parts one after another, each a feature, to be added to its common features at once.

    Only SnapGene's own format says how to look for a feature: a gene is to be found by its protein,
    whatever its codons. The file is a row of blocks: a type, a length and the content."""
    seq, features, n = [], [], 0
    for i, p in enumerate(ps):
        dna = "".join(CODON[a] for a in p["seq"]) if p["protein"] else p["seq"]
        text = lambda name, value: f'<Q name="{name}"><V text={quoteattr(value)}/></Q>'
        found = ' detectionMode="exactProteinMatch"' if p["protein"] else ""
        features.append(
            f'<Feature recentID="{i}" name={quoteattr(p["name"])} directionality="1" type="{"CDS" if p["protein"] else escape(p["type"])}" '
            f'allowSegmentOverlaps="0" consecutiveTranslationNumbering="1"{found}>'
            f'<Segment range="{n + 1}-{n + len(dna)}" color="{p["color"].lower()}" type="standard"{" translated=" + chr(34) + "1" + chr(34) if p["protein"] else ""}/>'
            + ('<Q name="codon_start"><V int="1"/></Q><Q name="transl_table"><V int="1"/></Q>' + text("translation", p["seq"]) if p["protein"] else "")
            + text("note", f"{p['about']} https://w3id.org/seqmake/parts/part/{p['slug']}") + "</Feature>")
        seq.append(dna + "N" * 20)
        n += len(dna) + 20
    xml = f'<?xml version="1.0"?><Features nextValidID="{len(ps)}">{"".join(features)}</Features>'
    notes = f"<Notes><Type>Synthetic</Type><Description>{escape(LICENSE)}</Description></Notes>"
    return b"".join(struct.pack(">BI", kind, len(data)) + data for kind, data in (
        (9, b"SnapGene" + struct.pack(">HHH", 1, 15, 19)), (0, b"\x00" + "".join(seq).encode()),   # \x00: linear
        (10, xml.encode()), (6, notes.encode())))


def _zip(path: Path, files: dict) -> None:
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in sorted(files.items()):
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, data)


def build(out: Path) -> dict[str, int]:
    """Write every file; its name and size."""
    out.mkdir(parents=True, exist_ok=True)
    ps = parts()
    (out / "plasmidpedia-benchling.csv").write_text(benchling(ps), encoding="utf-8")
    (out / "plasmidpedia-snapgene.dna").write_bytes(snapgene(ps))
    (out / "plasmidpedia-ape.txt").write_text(ape(ps), encoding="utf-8")
    _zip(out / "plasmidpedia-geneious.zip", {"plasmidpedia-dna.gb": genbank(ps, False), "plasmidpedia-protein.gb": genbank(ps, True)})
    _zip(out / "plasmidpedia-plannotate.zip", plannotate(ps))
    _zip(out / "plasmidpedia-parts.zip", {"LICENSE.txt": LICENSE + "\n", **{f"parts/{f.name}": f.read_bytes() for f in (ROOT / "parts").glob("*/*.gb")}})
    wheel, = (ROOT / "docs" / "assets" / "annotate").glob("*.whl")
    shutil.copyfile(wheel, out / wheel.name)
    return {f.name: f.stat().st_size for f in sorted(out.iterdir())}


if __name__ == "__main__":
    for name, size in build(Path(sys.argv[1])).items():
        print(f"{size / 1e6:6.2f} MB  {name}")
