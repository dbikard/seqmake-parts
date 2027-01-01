"""The sequence on the page of a part: its map and letters, drawn by the viewer shared with seqmake, and where enzymes cut a cloning site."""
from __future__ import annotations

import functools
import json
import os
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from plasmidpedia.model import genbank
from plasmidpedia.model.part_format import is_protein
from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.parts import read_part
from plasmidpedia.paths import BUILT
from plasmidpedia.website.annotate import ENGINE
from plasmidpedia.website.layout import E

LONGEST_CLONING_SITE = 300     # bp; a longer one is a stuffer, and what matters is outside it


def molecule(data: dict) -> dict:
    """Serialize a part's GenBank record into the viewer's ``MoleculeInfo``
    shape — the contract the embedded part-view widget renders (sequence +
    features in feature coordinates). A protein part carries ``kind:
    'protein'`` and no crick strand; a DNA part gets the reverse-complement
    crick. Feature colors are omitted (the widget derives them from the type).
    """
    record = genbank.record(data)
    seq = data["sequence"].upper()
    protein = is_protein(data)
    features = []
    for f in record.features:
        if f.type == "source":
            continue
        feat = {
            "type": f.type,
            "start": int(f.location.start),
            "end": int(f.location.end),
            "strand": -1 if f.location.strand == -1 else 1,
            "label": (f.qualifiers.get("label") or [f.type])[0],
            "qualifiers": {k: [str(x) for x in v] for k, v in f.qualifiers.items()},
        }
        parent = (f.qualifiers.get("parent") or [None])[0]
        if parent:
            feat["parent"] = parent  # main feature stays parent-less
        features.append(feat)
    main = next((f for f in features if "parent" not in f), None)
    return {
        "name": main["label"] if main else data["slug"],
        "kind": "protein" if protein else "dna",
        "topology": "linear",
        "watson": seq,
        "crick": "" if protein else reverse_complement(seq),
        "length_bp": len(seq),
        "strand_state": "single" if protein else "double",
        "features": features,
    }


def length_text(part: dict) -> str:
    n = part.get("length")
    return "" if n is None else f"{n:,} {'aa' if is_protein(part) else 'bp'}"


@functools.lru_cache(maxsize=1)
def cut_sites_of_parts() -> dict[str, list[dict]]:
    """The restriction sites of each short cloning site (plasmidpedia/website/cut_sites.py), found by the vendored engine."""
    parts = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))["parts"]
    seqs = {}
    for p in parts:
        if p["type"] == "cloning_site" and p.get("length", 0) <= LONGEST_CLONING_SITE:
            seqs[p["slug"]] = read_part(p["slug"])["sequence"]
    with tempfile.TemporaryDirectory() as tmp:
        zipfile.ZipFile(next(ENGINE.glob("*.whl"))).extractall(tmp)
        done = subprocess.run([sys.executable, "-W", "ignore", str(Path(__file__).with_name("cut_sites.py"))], input=json.dumps(seqs),
                              check=True, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": tmp})
    return json.loads(done.stdout)


def cut_table(seq: str, cuts: list[dict]) -> str:
    """Each enzyme, where it cuts its site and the ends it leaves: EcoRI, G^AATTC, 5' AATT."""
    rows = []
    for c in cuts:
        a, b, top, low = c["recognition_start"], c["recognition_end"], c["cut_watson"], c["cut_crick"]
        cut = E(seq[a:top]) + '<span class="cutmark">^</span>' + E(seq[top:b]) if a <= top <= b else E(seq[a:b])
        end = "blunt" if top == low else f"{'5′' if top < low else '3′'} {seq[min(top, low):max(top, low)]}"
        rows.append(f"<tr><td>{E(c['enzyme'])}</td><td>{a + 1}–{b}</td><td><code>{cut}</code></td><td>{end}</td></tr>")
    return ('<table class="recs cuts"><thead><tr><th>Enzyme</th><th>Position</th><th>Cut on the top strand</th><th>Overhang</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table>')


def viewer(part: dict, mol: dict | None) -> str:
    if not mol:
        return ""
    cuts = cut_sites_of_parts().get(part["slug"]) if part["type"] == "cloning_site" else None
    j = json.dumps({**mol, "sites": cuts} if cuts else mol, separators=(",", ":")).replace("<", "\\u003c")
    told = '<p>Marked: the enzymes that cut this site once and recognize six bases or more. They may also cut elsewhere in your plasmid.</p>' if cuts else ""
    return (f'<h2>Sequence ({length_text(part)})</h2>{told}<div id="viewer" data-t="{part["type"]}"><div class="pmap"></div><div class="pseq"></div>'
            f'<p class="pnote" aria-live="polite"></p><script type="application/json">{j}</script></div>' + (cut_table(mol["watson"], cuts) if cuts else ""))
