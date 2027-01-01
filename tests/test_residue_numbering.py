"""/residue_numbering says how the literature counts a protein's residues: "start[-end]:offset", counted from 1 in our own
sequence; published number = position + offset. A wrong offset misnames every change, so it must agree with the part's marks."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.model.residue_numbering import explained, published, ranges, scheme

PARTS = [json.loads(f.read_text(encoding="utf-8")) for f in (ROOT / "parts").glob("*/*.json")]
NUMBERED = {p["slug"]: p for p in PARTS if p["features"][0]["qualifiers"].get("residue_numbering")}


def test_the_ranges_are_in_order_and_inside_the_protein():
    assert len(NUMBERED) >= 48
    for slug, p in NUMBERED.items():
        got, at = ranges(p), 0
        for a, b, _ in got:
            assert at < a <= b <= len(p["sequence"].rstrip("*")), slug
            at = b
        assert p["molecule_type"].lower() == "protein" and p["features"][0]["qualifiers"]["numbering_source"][0].endswith("."), slug


def test_the_numbers_agree_with_the_marks_of_the_part():
    """A mark named V84I on residue 82 of TEM-116 needs +2 there."""
    seen, wrong = 0, []
    for slug, p in NUMBERED.items():
        for f in p["features"][1:]:
            m = re.match(r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])?\b", (f["qualifiers"].get("label") or [""])[0])
            if m and f["end"] - f["start"] == 1 and p["sequence"][f["start"]] == (m[3] or m[1]):
                at, seen = f["start"] + 1, seen + 1
                told = [at + o for a, b, o in ranges(p) if a <= at <= b]
                if told != [int(m[2])]:
                    wrong.append((slug, m[0], at, told))
    assert seen > 60 and not wrong


def test_ambler_numbers_skip_239_and_253():
    assert [published(NUMBERED["blaTEM-116"], n) for n in (68, 164, 236, 237, 249, 250)] == [70, 166, 238, 240, 252, 254]


def test_a_mark_says_what_its_number_means():
    """Somebody who does not know Ambler numbering counts to 166 and finds another residue."""
    told = explained(NUMBERED["blaTEM-116"], "Active site: Proton acceptor (E166)", 163, 164)
    assert told.startswith("Number in the name: Ambler numbering, the standard one for class A beta-lactamases")
    assert told.endswith("Counted from the start of this part, it is residue 164.")
    assert explained(NUMBERED["blaTEM-116"], "Binds beta-lactams (234-236)", 231, 234).endswith("they are residues 232 to 234.")
    assert explained(NUMBERED["blaTEM-116"], "Signal", 0, 23) == ""


def test_every_scheme_reads_as_a_phrase():
    for slug, p in NUMBERED.items():
        assert re.match(r"counted |EU numbering, |Ambler numbering, ", scheme(p)) and len(scheme(p)) < 150 and scheme(p).count("(") == scheme(p).count(")"), (slug, scheme(p))


def test_no_mark_counts_otherwise_than_its_part():
    """A mark from UniProt named by its place in the protein, beside a change named as papers do, reads as another residue."""
    for slug, p in NUMBERED.items():
        for f in p.get("uniprot_features") or []:
            m = re.search(r"\(([A-Z]?)(\d+)", f["label"])
            if m and f["uniprot_type"] in ("Active site", "Binding site", "Site", "Modified residue", "Disulfide bond"):
                assert int(m[2]) == (published(p, f["start"] + 1) or f["start"] + 1), (slug, f["label"])


def test_every_numbered_mark_says_whose_number_it_has():
    """In the page's notes and in the .gb, from which seqmake shows them."""
    from plasmidpedia.website.annotate import subfeature_notes
    from plasmidpedia.model.genbank import json_to_record
    from plasmidpedia.model.residue_numbering import scheme
    bare = []
    for slug, p in NUMBERED.items():
        notes = subfeature_notes([p]).get(slug, {})
        for f in json_to_record(p).features:
            q = f.qualifiers
            if "parent" not in q or not explained(p, q["label"][0], int(f.location.start), int(f.location.end)):
                continue
            number = re.search(r"\d+", q["label"][0])[0]
            for said in (" ".join(q["note"]), notes.get(q["label"][0], "")):
                if scheme(p) not in said and "umbering" not in said and f"esidue {number} of" not in said:
                    bare.append((slug, q["label"][0], said))
    assert not bare
