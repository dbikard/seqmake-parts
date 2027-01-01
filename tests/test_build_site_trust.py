"""The site says no more about a claim than has been checked."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.model.part_format import current
from plasmidpedia.parts import read_parts
from plasmidpedia.paths import BUILT
from plasmidpedia.website import annotate, browse, part_page, statements

SAID = {"id": "a", "says": "x", "type": "mechanism", "status": "pending", "paper": "pmid:1", "quote": "some words"}


def test_only_the_sources_words_are_shown_as_a_quotation():
    theirs = statements.statement_html(SAID)
    ours = statements.statement_html({**SAID, "quote_source": "catalog-doc"})
    assert "\u201csome words\u201d" in theirs
    assert "\u201c" not in ours and "Our summary: some words" in ours


def test_a_statement_nobody_checked_says_so():
    assert "Not checked yet" in statements.statement_html(SAID)


def test_the_homepage_counts_what_was_checked_and_no_more():
    manifest = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))
    page = browse.home_page(manifest)
    said = [s["status"] for p in manifest["parts"] for s in current(p)]
    page = " ".join(page.split())
    assert f"<b>{said.count("verified"):,} of {len(said):,} are confirmed</b>" in page
    assert "{{" not in page.replace("${{", "")
    assert "Validated" not in page


def test_written_pages_are_shown_without_repeating_title_and_references():
    h = part_page.doc_html("BlastR")
    assert "<h3>Origin</h3>" in h and "References" not in h
    assert part_page.doc_html("no_such_part") == ""
    lead = part_page.doc_html("ColE1").split("<h3>")[0]
    assert "<p>ColE1" in lead and "<p>" not in part_page.doc_html("ColE1", "a description").split("<h3>")[0]


def test_a_replaced_statement_is_folded_away_and_not_counted():
    p = {"statements": [{**SAID, "replaced_by": "a__v2"}, {**SAID, "id": "a__v2", "status": "flagged"}]}
    assert [s["id"] for s in current(p)] == ["a__v2"] and statements.corrected(p) == {"a__v2"}
    assert "Corrected from the source" in statements.statement_html(p["statements"][1], corrects=True)


def test_the_badge_says_how_much_of_the_paper_was_read():
    badge = lambda status, read, **k: statements.status_badge({**SAID, "status": status, "read": read}, **k).lower()  # noqa: E731
    assert "checked against the abstract" in badge("verified", "abstract")
    assert "corrected from the abstract" in badge("sources-pending", "abstract", corrects=True)
    assert "full text not read yet" in badge("sources-pending", "abstract")
    assert "source not read yet" in badge("sources-pending", "none")


def test_a_sentence_does_not_end_at_an_abbreviation():
    f = annotate.first_sentence
    assert f("The E. coli form (Adra et al. 1987, e.g. in pGL3) is short. More.") == "The E. coli form (Adra et al. 1987, e.g. in pGL3) is short."


def test_no_description_stops_mid_sentence():
    import re
    for p in read_parts():
        d = p["description"].strip()
        assert len(d.split()) >= 4 and not re.search(r"(\bet al\.|\be\.g\.|\bi\.e\.|\.\.\.|…)$", d), p["slug"]
        assert d.count("(") == d.count(")"), p["slug"]


def test_every_collection_and_part_is_reachable_without_javascript(tmp_path):
    manifest = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))
    page = browse.browse_page(manifest)
    assert all(f'href="../parts/{p["slug"]}/"' in page for p in manifest["parts"])
    for c in manifest["collections"]:
        assert c["id"] in part_page.COLLECTIONS and c["members"]


def test_a_source_link_names_the_record():
    f = statements.record_name
    assert f("https://www.ncbi.nlm.nih.gov/nuccore/J01749") == "GenBank J01749"
    assert f("https://www.nature.com/articles/nbt1188-1321") == "nature.com"
