"""tools/variant_features.py: the changes of a variant are computed, and proven by undoing them."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import variant_features as vf  # noqa: E402

PROTEIN = "MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESF"
DNA = "GATTACAGGCTTAACCGGATATCGCGTACGTTAGCCATGGCTAAGCTTGCATGCCTGCAGG"


def part(name, seq, kind="DNA", **q):
    return {"slug": name, "sequence": seq, "molecule_type": kind,
            "features": [{"type": "CDS", "start": 0, "end": len(seq), "strand": 1, "qualifiers": {"label": [name], **q}}]}


def pair(old, new, kind="DNA"):
    a, b = part("old", old, kind), part("new", new, kind, variant_of=["old"])
    return a, b, {"old": a, "new": b}


def labels(b):
    return [f["qualifiers"]["label"][0] for f in b["features"][1:]]


def test_substitutions_in_a_protein_are_found_and_proven():
    a, b, parts = pair(PROTEIN, PROTEIN[:9] + "V" + PROTEIN[10:], "protein")
    assert vf.problem(b, parts)
    b["features"] += vf.features_for(b, a)
    assert labels(b) == ["V10 (L in old)"] and vf.problem(b, parts) is None


def test_deletion_insertion_and_neighbouring_bases():
    new = DNA[:15] + DNA[18:30] + "CC" + DNA[30:40] + "TA" + DNA[42:]
    a, b, parts = pair(DNA, new)
    b["features"] += vf.features_for(b, a)
    assert any(x.startswith("lacks ") for x in labels(b)) and any(x.startswith("extra ") for x in labels(b))
    assert vf.problem(b, parts) is None


def test_a_label_may_use_the_numbering_of_the_literature_but_not_other_letters():
    a, b, parts = pair(PROTEIN, PROTEIN[:9] + "V" + PROTEIN[10:], "protein")
    b["features"] += vf.features_for(b, a)
    b["features"][1]["qualifiers"]["label"] = ["V12 (L in old)"]
    assert vf.problem(b, parts) is None
    b["features"][1]["qualifiers"]["label"] = ["V12 (A in old)"]
    assert vf.problem(b, parts)


def test_a_wrong_position_or_an_extra_change_is_refused():
    a, b, parts = pair(DNA, DNA[:20] + "C" + DNA[21:])
    b["features"] += vf.features_for(b, a)
    good = b["features"][1]
    b["features"][1] = {**good, "start": 5, "end": 6}
    assert vf.problem(b, parts)
    extra = {**good, "start": 0, "end": 1, "qualifiers": {"label": ["base G1 (A in old)"]}}
    b["features"][1:] = [good, extra]
    assert vf.problem(b, parts)


def test_a_form_that_is_only_longer_has_no_changes():
    a, b, parts = pair(DNA, DNA + "ACGTTGCA")
    assert vf.features_for(b, a) == [] and vf.problem(b, parts) is None


def test_no_name_reads_like_a_mutation_of_the_readers_plasmid():
    for bad in ("A184V", "c148t", "pUC mutation c148t", "Thr2Ala", "delTATA", "insGCC", "lacO (a1c, t20g)", "cpEGFP (K18H Q56E)"):
        assert vf.reads_as_mutation(bad) and not vf.is_change(bad), bad
    for good in ("V184 (A in blaTEM-1)", "base T148 (C in ColE1)", "bases TC 15-16 (CT in FRT)", "lacks TATA (present in X)",
                 "extra GCC (not in X)", "Active site: Proton donor (S130)", "pUC high-copy base T148 (C in pBR322)", "+1 TSS",
                 "insA/insB' frameshift site", "lacO (PLlacO-1 form)", "tetO2", "-10"):
        assert not vf.reads_as_mutation(good), good
