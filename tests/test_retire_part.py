import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from retire_part import retire  # noqa: E402


def _write(root, status, slug, label, syn=(), **links):
    d = root / "parts" / status
    d.mkdir(parents=True, exist_ok=True)
    q = {"label": [label], "synonym": list(syn), **{k: [v] for k, v in links.items()}}
    (d / f"{slug}.json").write_text(json.dumps({"slug": slug, "sequence": "ACGT",
                                                "features": [{"type": "promoter", "qualifiers": q}]}))
    (d / f"{slug}.gb").write_text("LOCUS")
    (d / f"{slug}.md").write_text(f"see [x]({slug}.md)" if slug == "C" else "")


def test_retire_folds_names_deletes_files_and_reports_links(tmp_path):
    _write(tmp_path, "candidate", "A", "A old", syn=["A-alt", "taken"])
    _write(tmp_path, "validated", "B", "B")
    _write(tmp_path, "candidate", "C", "taken", variant_of="A old")
    (tmp_path / "retired.json").write_text("{}")
    left = retire("A", "a second record of B", "B", root=tmp_path, today="2026-12-03")
    assert not list(tmp_path.glob("parts/*/A.*"))
    b = json.loads((tmp_path / "parts/validated/B.json").read_text())
    assert b["features"][0]["qualifiers"]["synonym"] == ["A old", "A-alt"]   # "taken" is C's name
    r = json.loads((tmp_path / "retired.json").read_text())
    assert r["A"] == {"name": "A old", "retired": "2026-12-03", "replaced_by": "B",
                      "reason": "a second record of B"}
    assert any("variant_of names it" in x for x in left)
