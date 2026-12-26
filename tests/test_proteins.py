"""Naming the protein of an open reading frame from Swiss-Prot (tools/build_proteins.py, annotate/proteins.py)."""
import random
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "tools" / "site_templates" / "annotate")]
import build_proteins  # noqa: E402
import proteins  # noqa: E402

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
    build_proteins.write(rows, out, "test")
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
