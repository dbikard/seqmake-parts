"""What harvesters and search engines read on the pages, and that every link of a page to a schema file is served."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import build_site  # noqa: E402
import vocabulary  # noqa: E402


def _data(html: str) -> dict:
    return json.loads(re.search(r'<script type="application/ld\+json">(.*?)</script>', html, re.S)[1])


def test_the_dataset_names_its_licence_release_and_files():
    d = _data(build_site.dataset_ld())
    assert d["@type"] == "Dataset" and d["license"].startswith("https://creativecommons.org/") and d["version"]
    assert {x["contentUrl"].rsplit("/", 1)[1] for x in d["distribution"]} == {"catalog.ttl", "catalog.jsonld", "catalog.json"}
    assert 50 <= len(d["description"]) <= 5000          # the length Google's dataset search accepts


def test_a_part_page_describes_the_part():
    parts = {p["slug"]: p for p in json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
    for slug, kind in (("EGFP", "Protein"), ("pUC_ori", "BioChemEntity")):
        d = _data(build_site.part_ld(parts[slug], "What it is."))
        assert d["@type"] == kind and d["@id"].endswith("/part/" + slug) and d["name"] == parts[slug]["name"]
    assert "</script" not in build_site.part_ld(parts["EGFP"], "</script><b>")[35:].split("</script>")[0]


def test_every_term_has_its_place_on_the_vocabulary_page():
    html = build_site.vocabulary_page()
    assert all(f'id="{t}"' in html for t in vocabulary.TERMS)


def test_the_schema_files_the_pages_link_to_are_published():
    linked = set(re.findall(r"schema/([a-z_.]+\.json)", (ROOT / "tools" / "site_templates" / "downloads.html").read_text(encoding="utf-8")
                            + (ROOT / "llms.txt").read_text(encoding="utf-8")))
    assert linked and all((ROOT / "schema" / f).exists() for f in linked)
    assert "cp schema/*.json site/schema/" in (ROOT / ".github" / "workflows" / "pages.yml").read_text(encoding="utf-8")
