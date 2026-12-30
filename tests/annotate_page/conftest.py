"""Shared paths and module-scoped annotation page fixture."""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "tools" / "site_templates" / "annotate"))

import build_site  # noqa: E402


@pytest.fixture(scope="module")
def page(tmp_path_factory):
    import annotate_page
    d = tmp_path_factory.mktemp("catalog")
    manifest = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    bundle = build_site.catalog_bundle(manifest)
    for name, text in bundle["files"].items():
        (d / name).write_text(text, encoding="utf-8")
    info = json.loads(annotate_page.init(str(d), json.dumps(bundle["parts"]), json.dumps(bundle["stories"])))
    assert info["n_parts"] == manifest["n_parts"]
    return annotate_page
