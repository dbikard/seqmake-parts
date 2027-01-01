"""What harvesters and search engines read on the pages, and that every link of a page to a schema file is served."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

from plasmidpedia.website import browse, part_page
from plasmidpedia.model import vocabulary


def _data(html: str) -> dict:
    return json.loads(re.search(r'<script type="application/ld\+json">(.*?)</script>', html, re.S)[1])


def test_the_dataset_names_its_licence_release_and_files():
    d = _data(browse.dataset_json_ld())
    assert d["@type"] == "Dataset" and d["license"].startswith("https://creativecommons.org/") and d["version"]
    assert {x["contentUrl"].rsplit("/", 1)[1] for x in d["distribution"]} == {"catalog.ttl", "catalog.jsonld", "catalog.json"}
    assert 50 <= len(d["description"]) <= 5000          # the length Google's dataset search accepts


def test_a_part_page_describes_the_part():
    parts = {p["slug"]: p for p in json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))["parts"]}
    for slug, kind in (("EGFP", "Protein"), ("pUC_ori", "BioChemEntity")):
        d = _data(part_page.part_json_ld(parts[slug], "What it is."))
        assert d["@type"] == kind and d["@id"].endswith("/part/" + slug) and d["name"] == parts[slug]["name"]
    assert "</script" not in part_page.part_json_ld(parts["EGFP"], "</script><b>")[35:].split("</script>")[0]


def test_every_term_has_its_place_on_the_vocabulary_page():
    html = browse.vocabulary_page()
    assert all(f'id="{t}"' in html for t in vocabulary.TERMS)


def test_the_schema_files_the_pages_link_to_are_published():
    linked = set(re.findall(r"schema/([a-z_.]+\.json)", (ROOT / "website" / "pages" / "downloads.html").read_text(encoding="utf-8")
                            + (ROOT / "llms.txt").read_text(encoding="utf-8")))
    assert linked and all((ROOT / "schema" / f).exists() for f in linked)


def test_programs_find_the_data_at_its_addresses(tmp_path, monkeypatch):
    from plasmidpedia.website import site
    monkeypatch.setattr(site.rdf, "main", lambda: None)
    copied = []
    monkeypatch.setattr(site.shutil, "copyfile", lambda a, b: copied.append(str(b.relative_to(tmp_path))))
    site._data_files(tmp_path)
    assert {"catalog.json", "index.json", "llms.txt", "catalog.ttl", "catalog.jsonld", "vocabulary.ttl", "replicons.json",
            "changes.json", "papers.json", "schema/part.schema.json", "schema/hosts.json"} <= set(copied)
