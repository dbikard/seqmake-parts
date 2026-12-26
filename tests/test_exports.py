"""The feature libraries for other programs hold the parts as the catalog has them."""
import csv
import io
import json
import sys
import zipfile
from pathlib import Path

import pytest
from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import build_exports  # noqa: E402


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    d = tmp_path_factory.mktemp("downloads")
    build_exports.build(d)
    return d


@pytest.fixture(scope="module")
def ours():
    """name -> (sequence, protein?) of every part that is long enough."""
    found = {}
    for f in (ROOT / "parts").glob("*/*.json"):
        p = json.loads(f.read_text(encoding="utf-8"))
        protein, seq = p["molecule_type"] == "protein", p["sequence"].upper().rstrip("*")
        if len(seq) >= (build_exports.MIN_PROTEIN if protein else build_exports.MIN_DNA):
            found[p["features"][0]["qualifiers"]["label"][0]] = (seq, protein)
    return found


def test_benchling_has_every_part_with_its_kind(out, ours):
    rows = list(csv.DictReader(open(out / "plasmidpedia-benchling.csv", encoding="utf-8")))
    assert {r["Name"]: (r["Feature"], r["Match type"] == "protein") for r in rows} == ours and len(rows) == len(ours)
    assert all(r["Type"] and len(r["Color"]) == 7 for r in rows)


def test_ape_has_every_dna_part(out, ours):
    rows = [line.split("\t") for line in (out / "plasmidpedia-ape.txt").read_text(encoding="utf-8").splitlines()]
    assert {r[0]: r[1] for r in rows} == {n: s for n, (s, protein) in ours.items() if not protein} and {len(r) for r in rows} == {6}


def test_geneious_and_plannotate_files_hold_the_same_sequences(out, ours):
    want = {p: sorted(s for s, protein in ours.values() if protein == p) for p in (True, False)}
    g, a = (zipfile.ZipFile(out / f"plasmidpedia-{n}.zip") for n in ("geneious", "plannotate"))
    for protein, name in ((True, "protein"), (False, "dna")):
        records = list(SeqIO.parse(io.StringIO(g.read(f"plasmidpedia-{name}.gb").decode()), "genbank"))
        assert sorted(str(r.seq) for r in records) == want[protein] and all(len(r.features) == 1 for r in records)
        fasta = list(SeqIO.parse(io.StringIO(a.read(f"{name}.fasta").decode()), "fasta"))
        about = list(csv.DictReader(io.StringIO(a.read(f"{name}.csv").decode())))
        assert sorted(str(r.seq) for r in fasta) == want[protein] and [r.id for r in fasta] == [r["sseqid"] for r in about]


def test_snapgene_looks_for_genes_by_their_protein(out, ours):
    """Added from a GenBank file, a gene was found only with the very codons of that file."""
    import re
    path = out / "plasmidpedia-snapgene.dna"
    r = SeqIO.read(path, "snapgene")
    assert len(r.features) == len(ours)
    for f in r.features:
        seq, protein = ours[f.qualifiers["label"][0]]
        assert str(f.extract(r.seq).translate() if protein else f.extract(r.seq)) == seq and f.location.strand == 1
    tags = re.findall(r'<Feature [^>]*>', path.read_bytes().decode("utf-8", "replace"))
    assert sum('detectionMode="exactProteinMatch"' in x for x in tags) == sum(protein for _, protein in ours.values())


def test_the_page_offers_files_that_exist(out):
    import re
    page = (ROOT / "tools" / "site_templates" / "downloads.html").read_text(encoding="utf-8")
    linked = set(re.findall(r'href="(plasmidpedia-[^"]+)"', page))
    assert len(linked) == 6 and all((out / name).exists() for name in linked)
    assert len(list(out.glob("*.whl"))) == 1
