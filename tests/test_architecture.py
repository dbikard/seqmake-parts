"""The program keeps its shape: each package uses only those before it, and no text names a file that is gone."""
import ast
import re

import pytest

from plasmidpedia.paths import ROOT

# what a part is, where records come from, what is checked, what writes a part, what is made from the parts, the site, releases
LAYERS = ["model", "sources", "check", "author", "build", "website", "maintain"]


def imported(path):
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom) and node.module:
            yield from [node.module] if node.module != "plasmidpedia" else [f"plasmidpedia.{a.name}" for a in node.names]
        elif isinstance(node, ast.Import):
            yield from (a.name for a in node.names)


def test_there_is_no_package_without_a_place():
    assert {d.parent.name for d in (ROOT / "plasmidpedia").glob("*/__init__.py")} == set(LAYERS)


@pytest.mark.parametrize("layer", LAYERS)
def test_a_package_uses_only_those_before_it(layer):
    above = LAYERS[LAYERS.index(layer) + 1:]
    wrong = [f"{f.relative_to(ROOT)} imports {m}" for f in (ROOT / "plasmidpedia" / layer).glob("*.py") for m in imported(f)
             if m.startswith("plasmidpedia.") and m.split(".")[1] in above]
    assert not wrong, "\n".join(wrong)


def test_only_one_module_knows_where_the_part_files_are():
    """Everything else asks plasmidpedia/parts.py, so that their place can change."""
    place = re.compile(r'''glob\(f?"(?:parts/)?\*/(?:\*|\{\w+\})\.json|ROOT / "parts(?:" / "|/)(?:candidate|validated)''')
    asked = [f for d in ("plasmidpedia", "tests") for f in (ROOT / d).rglob("*.py")]
    wrong = [f"{f.relative_to(ROOT)}: {line.strip()}" for f in asked if f.name not in ("parts.py", "test_architecture.py")
             for line in f.read_text(encoding="utf-8").splitlines() if place.search(line)]
    assert not wrong, "\n".join(wrong)


def test_every_file_named_in_the_code_and_the_guides_exists():
    texts = [*ROOT.glob("*.md"), *(ROOT / "guides").glob("*.md"), *(ROOT / ".claude").rglob("*.md"), *(ROOT / ".claude").rglob("*.js"),
             *(ROOT / ".github").rglob("*.y*ml"), *(ROOT / "plasmidpedia").rglob("*.py"), *(ROOT / "tests").rglob("*.py"),
             *(ROOT / "website" / "annotate").glob("*.*"), *(ROOT / "website" / "pages").glob("*.html"), *(ROOT / "schema").glob("*.json")]
    named = re.compile(r"(?<![\w./-])(?:plasmidpedia|website|tests|schema|guides|data|tools|docs|scripts)/[\w./-]*\w\.(?:py|js|json|md|html|css|ttl)\b")
    gone = sorted({f"{f.relative_to(ROOT)}: {m}" for f in texts for m in named.findall(f.read_text(encoding="utf-8")) if not (ROOT / m).exists()})
    assert not gone, "\n".join(gone)
