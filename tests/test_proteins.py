"""Naming the protein of an open reading frame from Swiss-Prot (plasmidpedia/website/swissprot.py, annotate/proteins.py)."""
import random
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "website" / "annotate")]
import proteins  # noqa: E402
from plasmidpedia.website import swissprot

AA = "ACDEFGHIKLMNPQRSTVWY"


def _protein(rng, n):
    return "M" + "".join(rng.choice(AA) for _ in range(n - 1))


def _changed(rng, s, n):
    at = set(rng.sample(range(1, len(s)), n))
    return "".join(rng.choice(AA.replace(c, "")) if i in at else c for i, c in enumerate(s))


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """A small set: 300 unrelated proteins, and one with a mouse form (4% changed) and an identical one from the rat."""
    rng, out = random.Random(1), tmp_path_factory.mktemp("proteins")
    seqs = {f"P{i:03}": _protein(rng, rng.randint(80, 900)) for i in range(300)}
    base = seqs["P007"]
    rows = [dict(accession=a, entry=a, code="HUMAN", name=f"protein {a}", organism="Homo sapiens", gene=f"G{a}", level=1, sequence=s) for a, s in seqs.items()]
    rows += [{**rows[7], "accession": "M007", "code": "MOUSE", "organism": "Mus musculus", "sequence": _changed(rng, base, len(base) // 25)},
             {**rows[7], "accession": "R007", "code": "RAT", "organism": "Rattus norvegicus"}]
    swissprot.write(rows, out, "test")
    return seqs, rows, proteins.Fingerprints((out / "fingerprints.gz").read_bytes()), out


def _name(made, protein, known=()):
    _, _, prints, out = made
    read = [p for b in prints.bundles(prints.leads(protein, known)) for p in proteins.read_bundle((out / f"p{b}.gz").read_bytes())]
    return proteins.confirm(protein, known, read) if read else None


def test_every_protein_is_found_in_the_bundle_that_holds_it(made):
    seqs, _, prints, _ = made
    for a, s in list(seqs.items())[:60]:
        hit = _name(made, s)
        assert hit["accession"] == a and hit["same"] == hit["aligned"] == len(s) and not hit["changes"], a


def test_a_tie_names_the_other_organisms(made):
    hit = _name(made, made[0]["P007"])
    assert hit["organism"] == "Homo sapiens" and hit["also"] == ["Rattus norvegicus"]


def test_the_closest_species_wins(made):
    mouse = next(r for r in made[1] if r["accession"] == "M007")["sequence"]
    hit = _name(made, mouse)
    assert hit["accession"] == "M007" and hit["identity"] == 1 and hit["also"] == []


def test_changes_are_counted_in_the_known_protein(made):
    s = made[0]["P011"]
    new = next(a for a in AA if a != s[49])
    hit = _name(made, "MHHHHHH" + s[1:49] + new + s[50:100] + s[103:])
    assert {"kind": "change", "at": 50, "from": s[49], "to": new}.items() <= next(c for c in hit["changes"] if c["kind"] == "change").items()
    gap = next(c for c in hit["changes"] if c["kind"] == "missing")
    assert gap["to"] - gap["at"] == 2 and abs(gap["at"] - 101) <= 3


def test_a_known_part_of_a_fusion_is_left_out(made):
    a, b = made[0]["P020"], made[0]["P021"]
    assert _name(made, a + b, [(0, len(a))])["accession"] == "P021"
    assert _name(made, a + b, [(len(a), len(a) + len(b))])["accession"] == "P020"
    assert _name(made, a, [(0, len(a))]) is None


def test_unrelated_and_plain_sequences_name_nothing(made):
    rng = random.Random(2)
    assert not any(_name(made, _protein(rng, 400)) for _ in range(40))
    assert _name(made, "GGGGS" * 60) is None and _name(made, "MAA") is None and _name(made, "") is None


def test_no_word_runs_over_two_proteins():
    h = proteins.words(np.frombuffer(b"ACDEFGHIKL", np.uint8))
    assert len(h) == 5 and len(proteins.words(np.frombuffer(b"ACDE", np.uint8))) == 0


def _marks(strand: int, changes: list[dict], turn: int = 0) -> list[tuple]:
    """(name, the residues it lies on) of each change marked on a protein that stands at 31..330 of a circle."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    import annotate_page
    from record import _set_span
    gene = "".join(CODON[a] for a in PROTEIN)
    dna = "T" * 30 + gene + "T" * 30
    dna = str(Seq(dna).reverse_complement()) if strand == -1 else dna
    rec = SeqRecord(Seq(dna[turn:] + dna[:turn]))
    f = SeqFeature(SimpleLocation(0, 1, strand), type="CDS", qualifiers={"label": ["gene"]})
    _set_span(f, 30 - turn, 30 - turn + len(gene), len(dna))
    annotate_page.mark_changes(rec, {"accession": "P00000", "changes": changes}, f, 0)
    return [(m.qualifiers["label"][0], str(m.extract(rec.seq).translate()), m.qualifiers["parent"]) for m in rec.features]


CODON = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC GTG TGG TAT".split()))
PROTEIN = "MACDEFGHIKLMNPQRSTVWY" + "ACDEFGHIKLMNPQRSTVWY" * 4


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("turn", [0, 45])
def test_each_change_is_marked_where_it_is(strand, turn):
    """Numbered as in Swiss-Prot, placed on the residue of this copy, on either strand and over the start of a circle."""
    changes = [{"kind": "change", "at": 53, "frame_at": 7, "from": "A", "to": "G"},
               {"kind": "extra", "at": 56, "frame_at": 11, "residues": "LM"},
               {"kind": "missing", "at": 60, "to": 63, "frame_at": 15}]
    assert _marks(strand, changes, turn) == [("A53G", "G", ["gene"]), ("56insLM", "LM", ["gene"]), ("Δ60-63", "Q", ["gene"])]


def test_a_distant_relative_gets_no_marks():
    assert _marks(1, [{"kind": "change", "at": i, "frame_at": i, "from": "A", "to": "G"} for i in range(1, 14)]) == []


def test_a_protein_is_named_with_its_few_changes():
    import annotate_page
    hit = {"gene": "abcD", "name": "A protein", "organism": "Escherichia coli (strain K12)", "identity": 0.9987,
           "changes": [{"kind": "change", "at": 10, "from": "A", "to": "G"}]}
    assert annotate_page.protein_label(hit) == "abcD [A10G] (Escherichia coli)"
    assert annotate_page.protein_label(hit | {"changes": []}) == "abcD (Escherichia coli)"
    assert annotate_page.protein_label(hit | {"changes": hit["changes"] * 6}) == "abcD (Escherichia coli, 99.8% identical)"
