"""Shared constants, markers, and synthetic plasmid helpers for annotation-page tests."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
WHEEL_DIR = ROOT / "docs" / "assets" / "annotate"

SIDECAR = WHEEL_DIR / "seqmake-annotate.version.json"

EXAMPLE = ROOT / "tools" / "site_templates" / "annotate" / "example-pUC19.fasta"

HAVE_ENGINE = importlib.util.find_spec("seqmake.annotate") is not None \
    if importlib.util.find_spec("seqmake") else False

engine = pytest.mark.skipif(not HAVE_ENGINE, reason="seqmake-annotate is not installed")

WAITS = pytest.mark.xfail(strict=True, reason="the engine names a piece of a relative here; known, and left as it is")

_IUPAC_RE = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]",
             "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
             "V": "[ACG]", "N": "[ACGT]"}

PUC19 = "".join(EXAMPLE.read_text().splitlines()[1:]).upper()

def _annotate(page, seq, name=""):
    r = json.loads(page.annotate(seq.encode() if isinstance(seq, str) else seq, name, True))
    return r if "error" in r else {**r, **json.loads(page.rest())}

def _amp(page):
    g = next(p for p in _annotate(page, PUC19)["parts"] if p["slug"] == "blaTEM-116")
    return g["start"] - 1, g["end"]

def _part(slug):
    f = next((ROOT / "parts").glob(f"*/{slug}.json"))
    return json.loads(f.read_text(encoding="utf-8"))["sequence"]

def _filler(n, seed):
    import random
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))

def _protein(n, seed):
    import random
    r = random.Random(seed)
    return "".join(r.choice("ADEFGHIKLNPQRSTVWY") for _ in range(n))

def _coded(prot):
    from Bio.Seq import Seq
    table = {str(Seq(a + b + c).translate()): a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    return "".join(table[x] for x in prot) + "TAA"

def _changed(slug, *changes):
    q = list(_part(slug).rstrip("*"))
    for t in changes:
        assert q[int(t[1:-1]) - 1] == t[0]
        q[int(t[1:-1]) - 1] = t[-1]
    return "".join(q)

def _open(aa, seed):
    """A made-up protein of this length, coded without a stop."""
    import random
    r = random.Random(seed)
    return "ATG" + "".join(r.choice(["GCT", "GAA", "CTG", "AAA", "GGT", "GAC", "ACC", "TTC", "CAG", "GTT"]) for _ in range(aa - 1))

def _file(whole, *features):
    """A GenBank file with a sequence and the features of its owner: (type, start, end, strand, qualifiers)."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    rec = SeqRecord(Seq(whole), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [SeqFeature(SimpleLocation(a, b, st), type=kind, qualifiers=q) for kind, a, b, st, q in features]
    out = io.StringIO()
    SeqIO.write(rec, out, "genbank")
    return out.getvalue()

def _turned(seq, flip=False, by=0):
    from Bio.Seq import Seq
    seq = seq[by:] + seq[:by]
    return str(Seq(seq).reverse_complement()) if flip else seq

def _titles(r):
    return [f["title"] for f in r["insights"]["findings"]]

def _behind_stops(first, second, between=""):
    stop = lambda site, k: _part(site) + _filler(60, k) + _part("bGH_polyA") + _filler(60, k + 1) + _part(site)
    return _part("CMV_with_TSS") + _filler(40, 6201) + (stop(first, 6202) + _filler(40, 6204) if first else "") + stop(second, 6205) + _filler(20, 6207) + between \
        + _coded(_changed("mCherry")) + "TAA" + _filler(400, 6208) + _part("pUC_ori") + _filler(900, 6209)

def _say(page, s):
    r = _annotate(page, s)
    return {f["title"]: f["text"] for f in r["insights"]["findings"]}, [p["label"] for p in r["parts"]]

def _orfs(page, seq, name=""):
    r = _annotate(page, seq, name)
    drawn = {(f["start"], f["end"], f["strand"]) for f in r["molecule"]["features"] if f["label"].startswith("ORF (")}
    return r, r["orfs"], drawn
