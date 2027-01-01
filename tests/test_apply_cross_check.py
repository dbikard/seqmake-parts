"""plasmidpedia/author/apply_cross_check.py: what each verdict of a second reader does to a statement.

``verified`` is earned with the paper's own words, what was wrong stays in the file, and a paper that nobody could open is
put on the list."""
import json

from plasmidpedia.author import apply_cross_check
from plasmidpedia.author.apply_cross_check import apply_verdict, load_verdicts
from plasmidpedia.check.schema import _statement_problems

DATE = "2026-06-22"


def _part(**said):
    return {"slug": "P", "statements": [{"id": "s1", "type": "mechanism", "says": "S", "value": {"x": 1}, "paper": "pmid:111", "quote": "old",
                                         "quote_source": "catalog-doc", "confidence": "high", "status": "pending", **said}]}


def _verdict(**said):
    return {"part": "P", "statement": "s1", "type": "mechanism", "read": "full_text", "quote_check": "verbatim", "verdict": "confirmed",
            "verified": True, "confidence": "high", "action": "keep", "change": {}, "note": "", "quote": "words of the paper", "reasoning": "x", **said}


def _after(verdict, **said):
    """The statements of the part after the verdict, its outcome and the papers wanted."""
    part, wanted = _part(**said), []
    outcome, _ = apply_verdict(part, verdict, DATE, wanted)
    assert not _statement_problems("P", part)             # whatever the verdict, the file stays sound
    return part["statements"], outcome, wanted


def test_a_confirmed_statement_is_verified_with_the_words_of_the_paper():
    (s,), outcome, _ = _after(_verdict())
    assert (outcome, s["status"], s["quote"], s["checked"]) == ("verified", "verified", "words of the paper", DATE)


def test_without_a_passage_nothing_is_verified():
    (s,), _, _ = _after(_verdict(quote=""))
    assert s["status"] != "verified"


def test_a_paper_nobody_could_read_is_wanted():
    (s,), _, wanted = _after(_verdict(verdict="partly", verified=False, read="abstract", confidence="low", note="full text needed", action="comment", quote=""))
    assert (s["status"], s["confidence"]) == ("sources-pending", "low")
    assert wanted == [{"paper": "pmid:111", "for": "P/s1", "read": "abstract"}]


def test_a_wrong_paper_is_corrected_and_nothing_of_it_stays():
    (s,), _, _ = _after(_verdict(action="fix_source", change={"paper": "pmid:222"}), figure="Fig. 2")
    assert (s["paper"], s["status"], s["quote"]) == ("pmid:222", "verified", "words of the paper") and "figure" not in s
    (s,), _, _ = _after(_verdict(action="fix_source", verified=False, verdict="undecided", read="none", quote="", change={"paper": "pmid:222"}), figure="Fig. 2")
    assert s["paper"] == "pmid:222" and not {"figure", "quote", "quote_source"} & set(s)


def test_a_replaced_statement_stays_and_names_the_new_one():
    (old, new), outcome, _ = _after(_verdict(action="replace", change={"says": "Right", "value": {"x": 9}}, note="overstated"))
    assert outcome == "replaced" and (new["id"], new["says"], new["value"], new["status"]) == ("s1__v2", "Right", {"x": 9}, "verified")
    assert (old["status"], old["replaced_by"], old["says"]) == ("flagged", "s1__v2", "S") and "overstated" in old["comment"]


def test_the_new_statement_cites_the_paper_that_supports_it():
    (old, new), _, _ = _after(_verdict(action="replace", change={"says": "Right", "paper": "pmid:222"}, quote="words of the new paper"), figure="Fig. 2")
    assert old["paper"] == "pmid:111" and old["figure"] == "Fig. 2"
    assert (new["paper"], new["quote"]) == ("pmid:222", "words of the new paper") and "figure" not in new


def test_a_replacement_that_says_nothing_is_a_doubt():
    (s,), outcome, _ = _after(_verdict(action="replace", verdict="partly", verified=False, note="needs splitting"))
    assert (outcome, s["status"], s["comment"]) == ("flagged", "flagged", "needs splitting")


def test_a_doubt_is_written_beside_the_statement():
    (s,), _, _ = _after(_verdict(action="comment", verdict="partly", verified=False, confidence="medium", note="figure not looked at"))
    assert (s["status"], s["comment"], s["confidence"]) == ("flagged", "figure not looked at", "medium")


def test_a_passage_not_in_the_paper_is_no_longer_shown_as_a_quotation():
    for found, want in (("real words", ("real words", None)), ("", ("old", "catalog-doc"))):
        part = _part()
        del part["statements"][0]["quote_source"]
        apply_verdict(part, _verdict(action="comment", verdict="partly", verified=False, quote_check="not_verbatim", quote=found, note="n"), DATE, [])
        s = part["statements"][0]
        assert (s["quote"], s.get("quote_source")) == want


def test_a_statement_confirmed_by_a_review_is_not_called_partly_supported():
    (s,), _, _ = _after(_verdict(verified=False))
    assert s["status"] == "sources-pending" and "review" in s["comment"]


def test_the_reader_may_correct_the_type():
    (s,), _, _ = _after(_verdict(type="binding_affinity"), type="strength")
    assert s["type"] == "binding_affinity"


def test_an_unknown_statement_changes_nothing():
    (s,), outcome, _ = _after(_verdict(statement="other"))
    assert outcome == "not found" and s == _part()["statements"][0]


def test_the_output_of_the_workflow_is_read_whole_or_as_a_list(tmp_path):
    f = tmp_path / "v.json"
    for data in ({"result": {"verdicts": [_verdict()]}}, {"verdicts": [_verdict()]}, [_verdict()]):
        f.write_text(json.dumps(data))
        assert load_verdicts(f) == [_verdict()]


def test_a_wanted_paper_is_put_on_the_list(tmp_path, monkeypatch):
    monkeypatch.setenv("DNA_PARTS_SOURCES", str(tmp_path))      # not the reader's own list
    apply_cross_check._ask_for({"paper": "pmid:111", "for": "P/s1", "read": "abstract"})
    assert "111" in (tmp_path / "REQUESTS.md").read_text(encoding="utf-8")
