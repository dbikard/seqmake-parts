"""The UniProt sequence classifier: it must tell a few-SNP variant from a wrong
accession (and from an isoform), using sequence identity."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

import pytest  # noqa: E402

from import_uniprot_features import (  # noqa: E402
    classify_sequences,
    features_from_uniprot,
    _next_link,
    parse_uniparc,
    parse_uniparc_databases,
    variant_disposition,
)


def test_parse_uniparc_returns_the_exact_uniparc_ids():
    # the search response (2026 shape): no cross-references, only the UPI and
    # a bare accession list that carries no active flag
    seq = "MKVLAT" * 5
    data = {"results": [
        {"uniParcId": "UPI0000000001", "sequence": {"value": seq},
         "uniProtKBAccessions": ["P00000.1", "A0A111.1"]},
        {"uniParcId": "UPI0000000002", "sequence": {"value": "DIFFERENT"}},
    ]}
    assert parse_uniparc(data, seq) == ["UPI0000000001"]


def test_parse_uniparc_ignores_non_exact_sequences():
    # a checksum hit whose sequence differs (collision) must be ignored
    data = {"results": [{"uniParcId": "UPI0000000002", "sequence": {"value": "DIFFERENT"}}]}
    assert parse_uniparc(data, "MKVLAT" * 5) == []


def test_parse_uniparc_raises_on_an_unknown_response_shape():
    # an exact hit it cannot follow must not read as "no other accession": that
    # silently sent the importer on to normalize the part's residues
    seq = "MKVLAT" * 5
    data = {"results": [{"sequence": {"value": seq},
                         "uniParcCrossReferences": [
                             {"database": "UniProtKB/TrEMBL", "id": "A0A111", "active": True}]}]}
    with pytest.raises(ValueError):
        parse_uniparc(data, seq)


def test_parse_uniparc_databases_returns_active_uniprotkb_reviewed_then_oldest():
    data = {"results": [
        {"database": "UniProtKB/TrEMBL", "id": "A0A111", "active": True, "created": "2016-01-20"},
        {"database": "UniProtKB/Swiss-Prot", "id": "P99999", "active": True, "created": "2020-01-01"},
        {"database": "UniProtKB/Swiss-Prot", "id": "P00000", "active": False, "created": "1986-07-21"},
        {"database": "EnsemblBacteria", "id": "X1", "active": True},
        {"database": "UniProtKB/TrEMBL", "id": "A0A111", "active": True, "created": "2016-01-20"},
        {"database": "UniProtKB/TrEMBL", "id": "Q79DX9", "active": True, "created": "2004-07-05"},
        {"database": "UniProtKB/TrEMBL", "id": "Z9Z999", "active": True},
    ]}
    assert [h[:2] for h in parse_uniparc_databases(data)] == [
        ("P99999", True), ("Q79DX9", False), ("A0A111", False), ("Z9Z999", False)]


def test_next_link_reads_the_rel_next_url():
    hdr = '<https://rest.uniprot.org/uniparc/UPI1/databases?cursor=abc&size=500>; rel="next"'
    assert _next_link(hdr) == "https://rest.uniprot.org/uniparc/UPI1/databases?cursor=abc&size=500"
    assert _next_link(None) is None
    assert _next_link("") is None


def test_incidental_variant_is_reported_not_normalized_by_default():
    # a part's sequence is an annotation decision: never rewritten unless asked
    assert variant_disposition({}) == "report"
    assert variant_disposition({"variant_rationale": "  "}) == "report"


def test_incidental_variant_is_normalized_only_when_allowed():
    assert variant_disposition({}, allow_normalize=True) == "normalize"


def test_intentional_variant_is_kept():
    assert variant_disposition({"variant_rationale": "dCas9 D10A/H840A"}) == "keep"
    assert variant_disposition({"variant_rationale": "dCas9 D10A/H840A"},
                               allow_normalize=True) == "keep"


def _variant_part(tmp_path):
    import json
    canon = "MKVLAT" * 30                      # 180 aa "UniProt" sequence
    part = list(canon)
    part[10], part[50] = "D", "E"              # a 2-substitution variant
    data = {"slug": "x", "molecule_type": "protein", "sequence": "".join(part),
            "features": [{"type": "CDS", "start": 0, "end": 180, "strand": 1,
                          "qualifiers": {"label": ["x"], "db_xref": ["UniProt:P99999"]}}]}
    path = tmp_path / "x.json"
    path.write_text(json.dumps(data))
    entry = {"sequence": {"value": canon}, "features": [], "entryAudit": {"entryVersion": 1}}
    return path, canon, "".join(part), entry


def test_import_part_keeps_a_variant_sequence_by_default(tmp_path, monkeypatch):
    import json

    import import_uniprot_features as iuf
    path, canon, part, entry = _variant_part(tmp_path)
    monkeypatch.setattr(iuf, "_fetch", lambda acc: entry)
    monkeypatch.setattr(iuf, "uniparc_exact_accessions", lambda seq: [])
    msg = iuf.import_part(path)
    data = json.loads(path.read_text())
    assert "VARIANT (not normalized)" in msg
    assert data["sequence"] == part                      # untouched
    assert data["uniprot_import"]["status"] == "variant_unreviewed"
    assert data["uniprot_import"]["sequence_match"] is False
    assert len(data["uniprot_import"]["variants"]) == 2


def test_import_part_normalizes_only_with_the_flag(tmp_path, monkeypatch):
    import json

    import import_uniprot_features as iuf
    path, canon, part, entry = _variant_part(tmp_path)
    monkeypatch.setattr(iuf, "_fetch", lambda acc: entry)
    monkeypatch.setattr(iuf, "uniparc_exact_accessions", lambda seq: [])
    iuf.import_part(path, allow_normalize=True)
    data = json.loads(path.read_text())
    assert data["sequence"] == canon
    assert data["uniprot_import"]["status"] == "normalized_to_canonical"

# A realistic-length base protein so identities are meaningful.
BASE = ("MKVLAT" * 30)            # 180 aa


def test_exact_match():
    assert classify_sequences(BASE, BASE)["status"] == "match"


def test_few_snps_is_a_variant():
    v = list(BASE)
    v[10], v[50] = "D", "E"        # 2 substitutions -> ~99% identity
    r = classify_sequences("".join(v), BASE)
    assert r["status"] == "variant"
    assert len(r["variants"]) == 2
    assert r["identity"] > 0.98


def test_wrong_accession_is_flagged_distinctly():
    # a different protein of the same length -> very low identity
    other = ("WYFPGQ" * 30)
    r = classify_sequences(other, BASE)
    assert r["status"] == "wrong_accession"
    assert r["identity"] < 0.6


def test_length_variant_is_same_protein_not_wrong():
    # same protein, truncated (an isoform/fragment) -> high identity, length change
    r = classify_sequences(BASE[:150], BASE)
    assert r["status"] == "length_variant"
    assert r["identity"] >= 0.9
    assert (r["part_len"], r["uniprot_len"]) == (150, 180)


def test_wrong_accession_on_length_change_too():
    # different protein AND different length -> still wrong_accession, not isoform
    r = classify_sequences("WYFPGQ" * 20, BASE)   # 120 aa, unrelated
    assert r["status"] == "wrong_accession"
    assert r["identity"] < 0.6


def test_residue_features_say_which_residue():
    from import_uniprot_features import residue_label
    seq = "MKCNDC"
    assert residue_label("Binding site", "Binding site", 3, 4, seq) == "Binding site (N4)"
    assert residue_label("Binding site", "Binding site", 1, 4, seq) == "Binding site (2-4)"
    assert residue_label("Disulfide bond", "Disulfide bond", 2, 6, seq) == "Disulfide bond (C3-C6)"
    assert residue_label("S1 motif", "Domain", 1, 4, seq) == "S1 motif"
    named = residue_label("Binding site", "Binding site", 3, 4, seq)
    assert residue_label(named, "Binding site", 3, 4, seq) == named


def test_a_replaced_residue_is_not_an_active_site():
    from import_uniprot_features import lost_residue
    site = {"uniprot_type": "Active site", "start": 9, "end": 10}
    assert lost_residue(site, [{"pos": 10, "part": "A", "uniprot": "D"}])
    assert not lost_residue(site, [{"pos": 11, "part": "A", "uniprot": "D"}])
    assert not lost_residue({**site, "uniprot_type": "Domain"}, [{"pos": 10, "part": "A", "uniprot": "D"}])
    assert not lost_residue(site, None)


def test_beta_lactamase_residues_carry_their_ambler_numbers():
    import json
    from pathlib import Path
    from import_uniprot_features import _ambler
    assert [_ambler(n) for n in (68, 236, 237, 249, 250)] == [70, 238, 240, 252, 254]
    part = json.loads(next(Path(__file__).parents[1].glob("parts/*/bla.json")).read_text())
    labels = " ".join(f["label"] for f in part["uniprot_features"])
    assert all(f"({x})" in labels for x in ("S70", "K73", "S130", "E166", "C77-C123")), labels


def test_a_domain_that_is_the_whole_protein_is_not_a_mark():
    # ubiquitin's one domain is ubiquitin: on a map it took the place of the protein's own name
    def domain(name, start, end):
        return {"type": "Domain", "description": name, "location": {"start": {"value": start}, "end": {"value": end}}}

    entry = {"sequence": {"value": "M" * 100}, "features": [domain("whole", 3, 98), domain("part", 1, 50)]}
    assert [f["label"] for f in features_from_uniprot(entry)] == ["part"]


def test_no_part_carries_a_domain_that_is_the_whole_protein():
    import json
    root = Path(__file__).resolve().parent.parent
    whole = [(d["slug"], f["label"]) for p in root.glob("parts/*/*.json") for d in [json.loads(p.read_text(encoding="utf-8"))]
             for f in d.get("uniprot_features") or []
             if f["uniprot_type"] == "Domain" and f["end"] - f["start"] >= 0.85 * len(d["sequence"])]
    assert not whole


def test_a_binding_site_says_what_it_binds_and_one_residue_is_marked_once():
    site = lambda at, note: {"type": "Binding site", "location": {"start": {"value": at}, "end": {"value": at}},
                             "ligand": {"name": "Mn(2+)", "label": note}}
    feats = features_from_uniprot({"features": [site(10, "1"), site(10, "2"), site(12, "1")]})
    assert [(f["label"], f["start"]) for f in feats] == [("Binds Mn2+", 9), ("Binds Mn2+", 11)]


def test_named_regions_are_domains_and_what_a_stretch_was_seen_to_do_is_not():
    region = lambda what: {"type": "Region", "description": what, "location": {"start": {"value": 1}, "end": {"value": 9}}}
    names = ["RuvC-I", "Hinge", "Bridge helix", "Disordered", "Interaction with host USP7", "Binds crRNA",
             "Not essential for gene 3 function", "Required for self-assembly"]
    assert [f["label"] for f in features_from_uniprot({"features": [region(n) for n in names]})] == names[:3]


def test_cas9_carries_the_domains_of_its_structure_paper():
    from import_uniprot_features import curated
    marks = curated("Q99ZW2", [{"uniprot_type": "Binding site", "description": "", "label": "Binds Mn2+", "start": 9, "end": 10}])
    limits = {f["label"]: (f["start"] + 1, f["end"]) for f in marks if f["uniprot_type"] == "Domain"}
    assert limits["HNH"] == (775, 908) and limits["REC2"] == (180, 307) and limits["PAM-interacting domain"] == (1099, 1368)
    assert "Binds Mn2+" not in {f["label"] for f in marks} and all(f["source"] == "PMID:24529477" for f in marks)
    dead = [{"pos": 10}, {"pos": 840}]
    from import_uniprot_features import lost_residue
    left = {f["start"] + 1 for f in marks if f["uniprot_type"] == "Active site" and not lost_residue(f, dead)}
    assert left == {762, 839, 863, 983, 986}


def test_the_pieces_of_one_domain_say_they_belong_together():
    """RuvC is three stretches of Cas9: a map draws them in one color, from ``domain_group`` in the .gb."""
    import json
    from pathlib import Path
    from import_uniprot_features import _CURATED, curated
    from part_json import json_to_record
    marks = curated("Q99ZW2", [])
    assert [m["label"] for m in marks if m.get("domain_group") == "RuvC"] == ["RuvC-I", "RuvC-II", "RuvC-III"]
    assert "domain_group" not in next(m for m in marks if m["label"] == "HNH")
    seen = set()
    for path in sorted((Path(__file__).resolve().parents[1] / "parts").glob("*/*.json")):
        part = json.loads(path.read_text(encoding="utf-8"))
        accession = ((part.get("uniprot_import") or {}).get("accession") or "").split(":")[-1]
        groups = _CURATED.get(accession, {}).get("groups", {}) if accession else {}
        want = {name: g for g, names in groups.items() for name in names}
        got = {f["label"]: f["domain_group"] for f in part.get("uniprot_features") or [] if f.get("domain_group")}
        assert got == want, part["slug"]
        if want:
            seen.add(accession)
            written = {f.qualifiers["label"][0]: f.qualifiers["domain_group"][0]
                       for f in json_to_record(part).features if "domain_group" in f.qualifiers}
            assert written == want, part["slug"]
    assert seen == {a for a, c in _CURATED.items() if isinstance(c, dict) and c.get("groups")}


def test_an_exact_piece_of_a_protein_takes_the_marks_that_lie_inside_it():
    from import_uniprot_features import _marks, fragment_offset
    whole = "MKTAYIAKQRQISFVKSHFSRQDEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"
    piece = whole[10:40]
    assert fragment_offset(piece, whole) == 10
    entry = {"primaryAccession": "X00000", "sequence": {"value": whole}, "features": [
        {"type": "Domain", "description": "Inside", "location": {"start": {"value": 15}, "end": {"value": 30}}},
        {"type": "Domain", "description": "Across the end", "location": {"start": {"value": 35}, "end": {"value": 50}}},
        {"type": "Domain", "description": "Before", "location": {"start": {"value": 2}, "end": {"value": 9}}},
        {"type": "Active site", "description": "Nucleophile", "location": {"start": {"value": 20}, "end": {"value": 20}}}]}
    marks = _marks({"sequence": piece}, entry, {"status": "fragment", "offset": 10})
    assert [(m["start"], m["end"]) for m in marks] == [(4, 20), (9, 10)]
    assert f"{whole[19]}20" in marks[1]["label"]   # the residue keeps its number in the full protein


def test_a_piece_with_a_change_or_two_places_is_not_a_fragment():
    from import_uniprot_features import fragment_offset
    assert fragment_offset("MKTAYIA", "MKTAYIA") is None            # the whole protein
    assert fragment_offset("AYIW", "MKTAYIAKQR") is None            # one residue differs
    assert fragment_offset("GGS", "MGGSKKGGSQ") is None             # fits in two places


def test_a_binding_site_names_the_substrate_or_is_left_out():
    site = {"type": "Binding site", "location": {"start": {"value": 27}, "end": {"value": 27}},
            "ligand": {"name": "substrate"}}
    entry = {"sequence": {"value": "M" * 159}, "features": [site]}
    assert [f["label"] for f in features_from_uniprot({**entry, "primaryAccession": "P0ABQ4"})] == ["Binds dihydrofolate"]
    assert features_from_uniprot({**entry, "primaryAccession": "Q9BYF1"}) == []


def test_no_part_carries_a_mark_that_only_says_substrate():
    import json
    root = Path(__file__).resolve().parent.parent / "parts"
    bare = [(p.stem, f["label"]) for p in sorted(root.glob("*/*.json"))
            for f in json.loads(p.read_text(encoding="utf-8")).get("uniprot_features") or []
            if f["label"].lower().startswith(("binds substrate", "site: substrate binding"))]
    assert bare == []
