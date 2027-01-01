"""The vendored part-view widget bundle must carry provenance and match its hash.

``website/assets/seqmake-part-view.js`` is an opaque, minified bundle auto-copied
from its source repo — we don't review it by hand. Instead the copy step records
a provenance sidecar (source / version / commit / built / sha256) so each update
is auditable from the diff, and CI verifies the committed bundle is exactly what
the sidecar claims (catching a partial/corrupted copy, or a forgotten sidecar
update). See guides/MAINTAINING.md (interactive viewer)."""
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUNDLE = ROOT / "website" / "assets" / "seqmake-part-view.js"
SIDECAR = ROOT / "website" / "assets" / "seqmake-part-view.version.json"


def test_sidecar_present_with_required_fields():
    assert SIDECAR.exists(), "missing provenance sidecar for the vendored bundle"
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    for k in ("source", "version", "commit", "built", "sha256"):
        assert k in meta, f"sidecar is missing '{k}'"


def test_bundle_matches_recorded_hash():
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    actual = hashlib.sha256(BUNDLE.read_bytes()).hexdigest()
    assert actual == meta["sha256"], (
        "vendored bundle sha256 does not match its sidecar — re-run the copy step "
        "so the sidecar records this build (or the copy was partial/corrupted)")


def test_the_viewer_colors_the_types_as_the_site_does():
    """The viewer has its own table of colors, written for dark ground and turned light by its filter. On white, a type
    must come out as on the cards beside the map (type_signs.json)."""
    import pytest
    colors = pytest.importorskip("seqmake.annotate.feature_types").ROLE_COLORS
    spec = re.search(r"invert\(1\) hue-rotate\(180deg\)[^\"'`;]*", BUNDLE.read_text(encoding="utf-8"))[0]
    steps = [(name, float(x.removesuffix("deg"))) for name, x in re.findall(r"([\w-]+)\(([^)]+)\)", spec)]
    gray = (.213, .715, .072)

    def on_white(rgb):
        for name, a in steps:
            g = sum(w * c for w, c in zip(gray, rgb))
            rgb = {"invert": lambda: [1 - c for c in rgb], "hue-rotate": lambda: [2 * g - c for c in rgb],
                   "saturate": lambda: [g + a * (c - g) for c in rgb], "brightness": lambda: [a * c for c in rgb],
                   "contrast": lambda: [(c - .5) * a + .5 for c in rgb]}[name]()
            rgb = [min(1, max(0, c)) for c in rgb]
        return rgb

    def rgb(color):
        return [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]

    signs = json.loads((ROOT / "website/pages/type_signs.json").read_text(encoding="utf-8"))
    types = {t: x["color"] for t, x in signs.items() if isinstance(x, dict)}
    assert set(types) == set(colors)
    for t, color in types.items():
        assert max(abs(a - b) for a, b in zip(on_white(rgb(colors[t])), rgb(color))) < .03, t
