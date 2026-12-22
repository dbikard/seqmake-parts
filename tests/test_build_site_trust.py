"""The site says no more about a claim than has been checked."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import build_site  # noqa: E402

CLAIM = {"label": "x", "type": "mechanism", "analysis_status": "pending",
         "source": {"pmid": "1", "quote": "some words"}}


def test_only_the_sources_words_are_shown_as_a_quotation():
    theirs = build_site._claim_html({**CLAIM, "source": {**CLAIM["source"], "quote_source": "primary"}})
    ours = build_site._claim_html({**CLAIM, "source": {**CLAIM["source"], "quote_source": "catalog-doc"}})
    assert "\u201csome words\u201d" in theirs
    assert "\u201c" not in ours and "Our summary: some words" in ours


def test_a_claim_nobody_checked_says_so():
    assert "not checked yet" in build_site._claim_html(CLAIM)


def test_the_homepage_counts_checked_claims_and_claims_no_more():
    manifest = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    page, _ = build_site.build_index_html(build_site.TEMPLATE.read_text(encoding="utf-8"), manifest, "assets/site.css")
    claims = [c for p in manifest["parts"] for c in build_site.current_claims(p)]
    page = " ".join(page.split())
    assert f"Of {len(claims)} claims, <b>{sum(map(build_site.is_confirmed, claims))} were confirmed</b>" in page
    assert f"and {sum(map(build_site.is_corrected, claims))} corrected" in page
    assert "{{" not in page.replace("${{", "")
    assert "Validated" not in page


def test_written_pages_are_shown_without_repeating_title_and_references():
    h = build_site.doc_html("BlastR")
    assert "<h2>Origin</h2>" in h and "References" not in h
    assert build_site.doc_html("no_such_part") == ""
    lead = build_site.doc_html("ColE1").split("<h2>")[0]
    desc = json.loads((ROOT / "parts" / "validated" / "ColE1.json").read_text(encoding="utf-8"))["description"]
    assert desc[:60] in lead and desc[:60] not in build_site.doc_html("ColE1", desc)


def test_a_replaced_claim_is_folded_away_and_not_counted():
    p = {"functional_claims": [{**CLAIM, "id": "a", "superseded_by": "a__v2"},
                               {**CLAIM, "id": "a__v2", "supersedes": "a", "analysis_status": "flagged"}]}
    assert [c["id"] for c in build_site.current_claims(p)] == ["a__v2"]
    assert "corrected from the source" in build_site._claim_html(p["functional_claims"][1])


def test_the_badge_says_how_much_of_the_paper_was_read():
    badge = lambda **k: build_site._status_badge({**CLAIM, **k})
    assert "checked against the abstract" in badge(analysis_status="verified", source_read="abstract")
    assert "corrected from the abstract" in badge(analysis_status="sources-pending", source_read="abstract", supersedes="a")
    assert "full text not read yet" in badge(analysis_status="sources-pending", source_read="abstract")
    assert "source not read yet" in badge(analysis_status="sources-pending", source_read="none")


def test_a_sentence_does_not_end_at_an_abbreviation():
    f = build_site._first_sentence
    assert f("The E. coli form (Adra et al. 1987, e.g. in pGL3) is short. More.") == "The E. coli form (Adra et al. 1987, e.g. in pGL3) is short."


def test_no_description_stops_mid_sentence():
    import re
    for f in ROOT.glob("parts/*/*.json"):
        d = json.loads(f.read_text(encoding="utf-8"))["description"].strip()
        assert len(d.split()) >= 4 and not re.search(r"(\bet al\.|\be\.g\.|\bi\.e\.|\.\.\.|…)$", d), f.stem
        assert d.count("(") == d.count(")"), f.stem


def test_every_collection_and_part_is_reachable_without_javascript(tmp_path):
    manifest = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    page = build_site.all_parts_page(manifest["parts"])
    assert all(f'href="../parts/{p["slug"]}/"' in page for p in manifest["parts"])
    for c in manifest["collections"]:
        assert c["id"] in build_site.COLLECTIONS and c["members"]


def test_a_source_link_names_the_record():
    f = build_site._record_name
    assert f("https://www.ncbi.nlm.nih.gov/nuccore/J01749") == "GenBank J01749"
    assert f("https://www.nature.com/articles/nbt1188-1321") == "nature.com"
