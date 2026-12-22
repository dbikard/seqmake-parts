"""tools/build_site.py: a retired part's permanent IRI still resolves to a page."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))

from build_site import retired_page  # noqa: E402

ENTRY = {"slug": "Pold", "name": "Pold", "retired": "2026-11-30", "replaced_by": "Pa",
         "reason": "Merged into Pa.", "iri": "https://w3id.org/seqmake/parts/part/Pold"}


def test_retired_page_says_why_and_links_its_replacement():
    page = retired_page(ENTRY, {"Pa": "P a"}, "../../assets/site.css")
    assert "Pold (retired)" in page and "Merged into Pa." in page
    assert 'href="../Pa/"' in page and ">P a</a>" in page
    assert "w3id.org/seqmake/parts/part/Pold" in page and "Retired 2026-11-30" in page


def test_retired_page_without_a_successor_has_no_link():
    page = retired_page({**ENTRY, "replaced_by": None}, {}, "../../assets/site.css")
    assert "Replaced by" not in page


def test_every_former_slug_leads_to_a_part():
    import json
    from build_site import ROOT, renamed_slugs
    parts = {f.stem for f in (ROOT / "parts").glob("*/*.json")}
    retired = set(json.loads((ROOT / "retired.json").read_text(encoding="utf-8")))
    gone = {old: new for old, new in renamed_slugs().items() if new not in parts | retired}
    assert gone == {}
    assert renamed_slugs()["acrII4A"] == "AcrIIA4"
