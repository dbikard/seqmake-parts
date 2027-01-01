"""What a shared link to a part shows: its own card, and text that does not stop in the middle."""
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
from plasmidpedia.paths import BUILT
from plasmidpedia.website import cards, layout, part_page


@pytest.mark.parametrize("text, shown", [
    ("One sentence. " + "Another one that is far too long to fit " * 6 + ".", "One sentence."),
    ("A gene of E. Coli origin. Short.", "A gene of E. Coli origin. Short."),
    ("No end", "No end"),
])
def test_whole_sentences(text, shown):
    assert layout.whole_sentences(text) == shown


def test_every_part_has_a_type_the_card_can_draw():
    signs = json.loads((ROOT / "website" / "pages" / "type_signs.json").read_text())
    for p in json.loads((BUILT / "catalog.json").read_text())["parts"]:
        assert p["part_type"] in signs and p["part_type"] in cards.LABELS, p["slug"]


def test_a_part_page_names_its_own_card():
    parts = json.loads((BUILT / "catalog.json").read_text())["parts"]
    part = next(p for p in parts if p["slug"] == "pUC_ori")
    html = part_page.part_page(part, None)
    assert f'og:image" content="{layout.SITE_URL}parts/pUC_ori/card.png"' in html
    assert re.search(r'og:description" content="[^"]+[.!?]"', html)


def test_the_cards_are_drawn_when_the_site_is_deployed():
    steps = (ROOT / ".github" / "workflows" / "pages.yml").read_text()
    assert steps.index("plasmidpedia site --cards") < steps.index("upload-pages-artifact")
