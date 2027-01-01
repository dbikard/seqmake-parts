"""What ``build.catalog`` writes: every entry has the fields that schema/catalog.schema.json describes, and the short index finds every part."""
import json
import re
from pathlib import Path

from jsonschema import Draft202012Validator

from plasmidpedia.build.catalog import build_agent_index, render_llms_txt
from plasmidpedia.paths import BUILT, SCHEMA

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = json.loads((BUILT / "catalog.json").read_text())
INDEX = build_agent_index(MANIFEST)
LLMS = render_llms_txt(MANIFEST)


def test_index_counts_match_manifest():
    for key in ("n_parts", "n_documented", "n_statements"):
        assert INDEX[key] == MANIFEST[key], key
    assert len(INDEX["parts"]) == MANIFEST["n_parts"]


def test_index_part_set_and_fields_mirror_manifest():
    by_slug = {p["slug"]: p for p in MANIFEST["parts"]}
    assert {p["slug"] for p in INDEX["parts"]} == set(by_slug)
    for entry in INDEX["parts"]:
        src = by_slug[entry["slug"]]
        # how much is said of a part: an agent chooses by it
        assert entry["n_statements"] == sum("replaced_by" not in s for s in src["statements"]), entry["slug"]
        for field in ("name", "type", "genbank_type", "molecule", "role"):
            assert entry[field] == src[field], (entry["slug"], field)


def test_index_collections_match_manifest():
    cat = {c["id"]: c["n_parts"] for c in MANIFEST["collections"]}
    idx = {c["id"]: c["n_parts"] for c in INDEX["collections"]}
    assert idx == cat


def test_url_templates_well_formed():
    t = INDEX["url_templates"]
    for key in ("iri", "page", "record", "genbank", "fasta", "rdf"):
        assert "{slug}" in t[key], key
    assert INDEX["base_iri"].startswith("https://w3id.org/seqmake/parts")
    assert INDEX["catalog"].endswith("/catalog.json")


def test_llms_txt_carries_live_counts_and_entry_urls():
    assert str(MANIFEST["n_parts"]) in LLMS
    for path in ("index.json", "catalog.json", "schema/part.schema.json"):
        assert f"{INDEX['site']}/{path}" in LLMS, path
    # The trust caveat is the contract with consumers -- it must stay present.
    assert "pending" in LLMS and "VERIFY" in LLMS


def test_index_retired_mirrors_manifest():
    # agents (and annotators) can tell a retired identifier from an unknown one
    assert [r["slug"] for r in INDEX["retired"]] == [r["slug"] for r in MANIFEST["retired"]]
    assert all({"slug", "name", "replaced_by"} <= set(r) for r in INDEX["retired"])


def test_our_own_files_are_linked_at_our_own_address():
    """w3id.org names parts and leads to them. A file linked through it breaks when its redirect is late."""
    templates = "".join(f.read_text(encoding="utf-8") for f in sorted((ROOT / "website" / "pages").glob("*.html")))
    for text in (LLMS, templates, (ROOT / "README.md").read_text(encoding="utf-8"), json.dumps({k: v for k, v in INDEX.items() if k != "parts"})):
        assert not re.search(r"w3id\.org/seqmake/parts/[\w./-]+\.(txt|json|jsonld|ttl)\b", text)


def test_the_entries_have_the_fields_that_are_described():
    """FORMAT.md lists them from the schema. A new field is described there, and gets a new version of the format."""
    described = json.loads((SCHEMA / "catalog.schema.json").read_text(encoding="utf-8"))["$defs"]
    for file, form in (("catalog.json", "entry"), ("index.json", "index")):
        check = Draft202012Validator(described[form])
        wrong = [(p["slug"], e.message[:200]) for p in json.loads((BUILT / file).read_text(encoding="utf-8"))["parts"] for e in check.iter_errors(p)]
        assert wrong == [], file
