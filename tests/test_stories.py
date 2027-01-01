"""Part stories (stories/*.json): each sentence has a source, and each story its parts."""
import json
from collections import Counter
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.parts import part_files
from plasmidpedia.paths import BUILT
from plasmidpedia.website import layout, stories

FILES = sorted((ROOT / "stories").glob("*.json"))
SCHEMA = Draft202012Validator(json.loads((ROOT / "schema" / "story.schema.json").read_text(encoding="utf-8")))
SLUGS = {f.stem for f in part_files()}


@pytest.mark.parametrize("f", FILES, ids=lambda f: f.stem)
def test_story(f):
    s = json.loads(f.read_text(encoding="utf-8"))
    assert not [e.message for e in SCHEMA.iter_errors(s)]
    assert s["key"] == f.stem
    assert set(s["applies_to"]) <= SLUGS and set(s["names"]) <= set(s["applies_to"])
    assert {x["sentence"] for x in s["facts"]} == set(range(-1, len(s["story"]))), "a sentence without a source"
    assert all(any(x["source"].values()) for x in s["facts"])


def test_one_story_per_part():
    n = Counter(slug for s in stories.load_stories() for slug in s["applies_to"])
    assert not [slug for slug, k in n.items() if k > 1]


def test_a_story_shows_on_its_part_page():
    s = stories.public_story(stories.load_stories()[0])
    h = stories.story_html(s["applies_to"][0])
    assert layout.E(s["hook"]) in h and s["sources"][0]["url"] in h
    assert stories.story_html("no_such_part") == ""


def test_programs_get_every_story_once_and_the_index_points_to_them():
    from plasmidpedia.website import stories
    told = stories.stories_file()["stories"]
    assert len(told) == len({s["key"] for s in told}) == len(list((ROOT / "stories").glob("*.json")))
    assert all(s["hook"] and s["text"] and s["sources"] and s["applies_to"] for s in told)
    index = json.loads((BUILT / "index.json").read_text(encoding="utf-8"))
    assert {p["slug"] for p in index["parts"] if p.get("has_story")} == {a for s in told for a in s["applies_to"]}
    assert index["stories"].endswith("/stories.json")
