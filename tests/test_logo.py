"""The logo is drawn by one script and reaches every page."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
from plasmidpedia.website import layout
from plasmidpedia.website import logo as make_logo


def test_the_files_are_what_the_script_draws():
    for name, text in (("logo.svg", make_logo.logo()), ("favicon.svg", make_logo.favicon()), ("mark.svg", make_logo.mark())):
        assert (make_logo.OUT / name).read_text(encoding="utf-8") == text


def test_a_page_carries_the_logo_its_icons_and_a_link_preview():
    page = layout.page("A title", "What it is.", "<main></main>", "../")
    assert '<svg aria-hidden="true" viewBox="46 26 118 144">' in page       # beside the name, not read aloud
    for file in ("icon-32.png", "favicon.svg", "icon-180.png"):
        assert f'href="../assets/logo/{file}"' in page and (make_logo.OUT / file).exists()
    assert 'property="og:image" content="https://plasmidpedia.github.io/assets/logo/preview.png"' in page
    assert (make_logo.OUT / "preview.png").exists()
