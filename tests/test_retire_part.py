import json

from plasmidpedia.author.retire import retire
from plasmidpedia.parts import read_part, write_part


def _write(root, slug, label, syn=(), **links):
    d = root / "parts"
    d.mkdir(parents=True, exist_ok=True)
    write_part({"slug": slug, "name": label, "synonyms": list(syn), "links": links, "sequence": "ACGT"}, root=root)
    (d / f"{slug}.md").write_text(f"see [x]({slug}.md)" if slug == "C" else "")


def test_retire_folds_names_deletes_files_and_reports_links(tmp_path):
    _write(tmp_path, "A", "A old", syn=["A-alt", "taken"])
    _write(tmp_path, "B", "B")
    _write(tmp_path, "C", "taken", variant_of="A")
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "retired.json").write_text("{}")
    left = retire("A", "a second record of B", "B", root=tmp_path, today="2026-12-03")
    assert not list(tmp_path.glob("parts/A.*"))
    b = read_part("B", tmp_path)
    assert b["synonyms"] == ["A old", "A-alt"]   # "taken" is C's name
    r = json.loads((tmp_path / "data" / "retired.json").read_text())
    assert r["A"] == {"name": "A old", "retired": "2026-12-03", "replaced_by": "B",
                      "reason": "a second record of B"}
    assert any("variant_of names it" in x for x in left)
