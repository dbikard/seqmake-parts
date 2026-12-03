"""Part-page review: the criteria file, the pre-check (tools/review_text.py) and the
guarded applier (tools/apply_review.py). See REVIEW.md."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import apply_review  # noqa: E402
import review_text as rt  # noqa: E402

NOTE = ("Yeast GAL1 promoter. Extracted from pYES2 (Addgene 244550), GAL1 promoter "
        "feature (442 bp).")
SOURCE = ("K02115 (GAL1-GAL10; Johnston et al. 1984) 368..809, identical over 442 bp. "
          "The part read T at position 9 until 2026-11, a form in neither source.")
MD = ("Summary paragraph.\n\n## Origin\nFrom yeast. Until 2026-11 the part was 450 bp.\n\n"
      "## Properties\nInducible.\n\n## Use\nExpression.\n\n## References\n- x\n")


def _rec(slug="GAL1"):
    return {"schema_version": "1.0", "slug": slug, "locus": slug, "id": slug,
            "description": "GAL1.", "molecule_type": "DNA", "sequence": "ACGT" * 10,
            "references": [{"pubmed_id": "111"}],
            "features": [{"type": "promoter", "start": 0, "end": 40, "strand": 1,
                          "qualifiers": {"label": [slug], "synonym": ["PGAL1"],
                                         "note": [NOTE]}}],
            "provenance": {"sequence_source": SOURCE}, "functional_claims": []}


def _catalog(tmp_path, status="validated", md=MD):
    d = tmp_path / "parts" / status
    d.mkdir(parents=True)
    (d / "GAL1.json").write_text(json.dumps(_rec(), indent=2) + "\n", encoding="utf-8")
    if md is not None:
        (d / "GAL1.md").write_text(md, encoding="utf-8")
    return d


def _findings(tmp_path, *fs):
    p = tmp_path / "f.json"
    p.write_text(json.dumps({"criteria_version": "1.0.0", "findings": list(fs)}))
    return p


def _f(**kw):
    base = {"part": "GAL1", "criterion": "no-change-history",
            "field": "provenance.sequence_source",
            "current": " The part read T at position 9 until 2026-11, a form in neither source.",
            "proposed": "", "rationale": "history"}
    base.update(kw)
    return base


def _run(tmp_path, fpath, *extra):
    return apply_review.main(["--findings", str(fpath), "--root", str(tmp_path), *extra])


# ------------------------------------------------------------------- criteria file
def test_criteria_file_is_well_formed():
    c = rt.load_criteria()
    ids = [x["id"] for x in c["criteria"]]
    assert len(ids) == len(set(ids))
    for x in c["criteria"]:
        assert x["status"] in ("agreed", "proposed")
        assert x["severity"] in c["severities"]
        assert x["fix"] in c["fix_modes"]
        assert x["rule"] and x["fields"] and x["fail_examples"] and x["pass_examples"]
    agreed = {x["id"] for x in c["criteria"] if x["status"] == "agreed"}
    assert {"no-change-history", "provenance-in-sequence-source"} <= agreed


def test_criteria_fail_examples_trip_the_precheck_patterns():
    c = rt.load_criteria()["by_id"]
    for ex in c["no-change-history"]["fail_examples"]:
        assert any(rx.search(ex) for rx in rt.HISTORY), ex
    for ex in c["no-change-history"]["pass_examples"]:
        assert not any(rx.search(ex) for rx in rt.HISTORY), ex


# ----------------------------------------------------------------------- precheck
def test_precheck_flags_history_extracted_and_bare_description():
    out = rt.check_part(_rec(), MD, "validated")
    crit = {(f["criterion"], f["field"]) for f in out}
    assert ("no-change-history", "provenance.sequence_source") in crit
    assert ("no-change-history", "md#Origin") in crit
    assert ("provenance-in-sequence-source", "features[0].note") in crit
    assert ("description-one-sentence", "description") in crit
    hist = [f for f in out if f["field"] == "provenance.sequence_source"
            and f["criterion"] == "no-change-history"]
    assert hist[0]["current"] == ("The part read T at position 9 until 2026-11, "
                                  "a form in neither source.")
    assert all(f["proposed"] is None for f in out)


def test_precheck_lets_md_restate_the_sequence_source_deposit():
    md = MD.replace("From yeast.", "The sequence is taken from K02115.")
    out = rt.check_part(_rec(), md, "validated")
    assert not [f for f in out if f["criterion"] == "provenance-in-sequence-source"
                and f["field"].startswith("md")]


def test_precheck_md_sections_for_validated_parts_only():
    md = "Summary.\n\n## Origin\nx\n\n## References\n- y\n"
    missing = {f["rationale"] for f in rt.check_part(_rec(), md, "validated")
               if f["criterion"] == "md-sections"}
    assert missing == {"no '## Properties' section", "no '## Use' section"}
    assert not [f for f in rt.check_part(_rec(), None, "candidate")
                if f["criterion"] == "md-sections"]


def test_precheck_flags_pmid_missing_from_references():
    md = MD.replace("Inducible.", "Inducible (PMID 2222222).")
    out = [f for f in rt.check_part(_rec(), md, "validated")
           if f["criterion"] == "cited-in-references"]
    assert [f["current"] for f in out] == ["PMID 2222222"]


# ------------------------------------------------------------------------ applier
def test_apply_dry_run_changes_nothing(tmp_path):
    d = _catalog(tmp_path)
    before = (d / "GAL1.json").read_text()
    assert _run(tmp_path, _findings(tmp_path, _f())) == 0
    assert (d / "GAL1.json").read_text() == before


def test_apply_write_edits_only_the_text(tmp_path):
    d = _catalog(tmp_path)
    fs = _findings(
        tmp_path, _f(),
        _f(criterion="provenance-in-sequence-source", field="features[0].note",
           current=" Extracted from pYES2 (Addgene 244550), GAL1 promoter feature (442 bp).",
           proposed=""),
        _f(field="md#Origin", current=" Until 2026-11 the part was 450 bp.", proposed=""))
    assert _run(tmp_path, fs, "--write") == 0
    rec = json.loads((d / "GAL1.json").read_text())
    assert rec["provenance"]["sequence_source"] == (
        "K02115 (GAL1-GAL10; Johnston et al. 1984) 368..809, identical over 442 bp.")
    assert rec["features"][0]["qualifiers"]["note"] == ["Yeast GAL1 promoter."]
    assert "## Origin\nFrom yeast.\n" in (d / "GAL1.md").read_text()
    assert rec["sequence"] == _rec()["sequence"]


def test_apply_refuses_ambiguous_or_missing_current(tmp_path):
    d = _catalog(tmp_path)
    before = (d / "GAL1.json").read_text()
    fs = _findings(tmp_path, _f(current="not there"), _f(field="features[0].note", current="GAL1"))
    assert _run(tmp_path, fs, "--write") == 1
    assert (d / "GAL1.json").read_text() == before


def test_apply_refuses_non_text_fields(tmp_path):
    _catalog(tmp_path)
    for field in ("sequence", "slug", "features[0].label", "features[0].synonym",
                  "provenance.migrated_from"):
        assert _run(tmp_path, _findings(tmp_path, _f(field=field, current="A"))) == 1


def test_apply_refuses_dropping_an_accession_or_identity(tmp_path):
    _catalog(tmp_path)
    drop_acc = _f(current="K02115 (GAL1-GAL10; Johnston et al. 1984) ", proposed="")
    drop_id = _f(current=", identical over 442 bp", proposed="")
    assert _run(tmp_path, _findings(tmp_path, drop_acc)) == 1
    assert _run(tmp_path, _findings(tmp_path, drop_id)) == 1


def test_apply_refuses_a_fix_that_introduces_a_forbidden_phrase(tmp_path):
    _catalog(tmp_path)
    f = _f(criterion="no-change-history", field="features[0].note",
           current="Yeast GAL1 promoter.", proposed="Yeast GAL1 promoter, renamed in 2026.")
    assert _run(tmp_path, _findings(tmp_path, f)) == 1


def test_apply_refuses_removing_a_required_md_section(tmp_path):
    _catalog(tmp_path)
    f = _f(field="md", current="## Use\nExpression.\n\n", proposed="")
    assert _run(tmp_path, _findings(tmp_path, f)) == 1


def test_apply_skips_proposed_criteria_and_report_only(tmp_path):
    d = _catalog(tmp_path)
    before = (d / "GAL1.json").read_text()
    fs = _findings(tmp_path,
                   _f(criterion="description-one-sentence", field="description",
                      current="GAL1.", proposed="The yeast GAL1 promoter."),
                   _f(proposed=None))
    assert _run(tmp_path, fs, "--write") == 0
    assert (d / "GAL1.json").read_text() == before
    assert _run(tmp_path, fs, "--write", "--include-proposed") == 0
    assert json.loads((d / "GAL1.json").read_text())["description"] == "The yeast GAL1 promoter."


def test_apply_holds_review_criteria_without_accept_review(tmp_path):
    d = _catalog(tmp_path)
    f = _f(criterion="text-matches-record", field="features[0].note",
           current="(442 bp)", proposed="(440 bp)")
    fs = _findings(tmp_path, f)
    assert _run(tmp_path, fs, "--write", "--include-proposed") == 0
    assert "(442 bp)" in (d / "GAL1.json").read_text()
    assert _run(tmp_path, fs, "--write", "--include-proposed", "--accept-review") == 0
    assert "(440 bp)" in (d / "GAL1.json").read_text()


def test_protected_projection_ignores_only_text_fields():
    a, b = _rec(), _rec()
    b["description"] = "x"
    b["provenance"]["sequence_source"] = "y"
    b["features"][0]["qualifiers"]["note"] = ["z"]
    assert apply_review.protected(a) == apply_review.protected(b)
    b["features"][0]["end"] = 39
    assert apply_review.protected(a) != apply_review.protected(b)
    c = _rec()
    c["features"][0]["qualifiers"]["synonym"] = ["other"]
    assert apply_review.protected(a) != apply_review.protected(c)


def test_findings_schema_accepts_the_committed_findings():
    import jsonschema
    schema = json.loads((ROOT / "schema" / "review_findings.schema.json").read_text())
    for p in (ROOT / "proposals" / "part-review").glob("*.findings.json"):
        jsonschema.validate(json.loads(p.read_text()), schema)
