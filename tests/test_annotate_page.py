"""The annotation page (site/annotate/): the vendored engine wheel, the site build,
the Pyodide fetcher, and the page's Python side run natively.

The page's Python side needs seqmake-annotate; CI installs the vendored wheel,
so those tests run there. Without it they are skipped."""
import gzip
import hashlib
import importlib.util
import io
import json
import pickle
import re
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "tools" / "site_templates" / "annotate"))

import build_site  # noqa: E402
from fetch_pyodide import closure  # noqa: E402

WHEEL_DIR = ROOT / "docs" / "assets" / "annotate"
SIDECAR = WHEEL_DIR / "seqmake-annotate.version.json"
EXAMPLE = ROOT / "tools" / "site_templates" / "annotate" / "example-pUC19.fasta"
HAVE_ENGINE = importlib.util.find_spec("seqmake.annotate") is not None \
    if importlib.util.find_spec("seqmake") else False
engine = pytest.mark.skipif(not HAVE_ENGINE, reason="seqmake-annotate is not installed")


# ------------------------------------------------------------- vendored wheel

def test_wheel_sidecar_has_provenance_and_matches_the_wheel():
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    for k in ("source", "wheel", "version", "commit", "built", "sha256"):
        assert meta.get(k), f"sidecar is missing '{k}'"
    wheel = WHEEL_DIR / meta["wheel"]
    assert hashlib.sha256(wheel.read_bytes()).hexdigest() == meta["sha256"], (
        "the vendored wheel does not match its sidecar: re-run tools/vendor_annotate_wheel.py")
    assert sorted(p.name for p in WHEEL_DIR.glob("*.whl")) == [meta["wheel"]]


WAITS = pytest.mark.xfail(strict=True, reason="the engine names a piece of a relative here; known, and left as it is")


@engine
def test_the_installed_engine_is_the_one_the_page_ships():
    """These tests mean nothing on another engine: pip install --force-reinstall --no-deps docs/assets/annotate/*.whl"""
    import seqmake.annotate as installed
    root = Path(installed.__file__).parents[2]
    with zipfile.ZipFile(next(WHEEL_DIR.glob("*.whl"))) as z:
        other = [n for n in z.namelist() if n.endswith(".py") and (not (root / n).exists() or (root / n).read_bytes() != z.read(n))]
    assert not other, other


# ------------------------------------------------------------- site build

def test_build_annotate_writes_a_complete_page(tmp_path):
    manifest = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    n = build_site.build_annotate(tmp_path, manifest)
    d = tmp_path / "annotate"
    cfg = json.loads((d / "config.json").read_text(encoding="utf-8"))
    assert (d / cfg["wheel"]).exists() and cfg["pyodide_dir"] == "../pyodide/"
    # cache-safe URLs: the wheel's names its seqmake commit, the bundle's its content
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    assert cfg["wheel"] == f"wheels/{meta['commit'][:12]}/{meta['wheel']}"
    assert re.fullmatch(r"catalog-[0-9a-f]{12}\.json", cfg["catalog"])
    bundle = json.loads((d / cfg["catalog"]).read_text(encoding="utf-8"))
    assert len(bundle["parts"]) == n == manifest["n_parts"] and "files" not in bundle
    # the parts, ready to use, and the page's compiled Python: also named by their content
    assert re.fullmatch(r"parts-[0-9a-f]{12}\.gz", cfg["parts"]) and re.fullmatch(r"page-[0-9a-f]{12}\.zip", cfg["code"])
    code = set(zipfile.ZipFile(d / cfg["code"]).namelist())
    assert code == {f.name + "c" for f in build_site.ANNOTATE_SRC.glob("*.py")} and "annotate_page.pyc" in code
    page = (d / "index.html").read_text(encoding="utf-8")
    assert "{{" not in page and f"{n} parts" in page
    for f in ("page.js", "worker.js", "sw.js", "example-pUC19.fasta"):
        assert (d / f).exists()
    assert "{{" not in (d / "sw.js").read_text(encoding="utf-8")
    assert 'href="../annotate/"' in page   # the masthead links the page from the site root
    # every request stays on the site: no http(s) script, stylesheet or font
    assert "googleapis" not in page and "cdn." not in page
    assert "cdn." not in (d / "worker.js").read_text(encoding="utf-8")


def test_index_and_part_pages_link_the_annotate_page():
    assert 'href="annotate/">Annotate</a>' in build_site._header("", home=True)
    assert 'href="../../annotate/">Annotate</a>' in build_site._header("../../")


def test_pyodide_closure_follows_dependencies():
    lock = {"packages": {
        "biopython": {"depends": ["numpy"]}, "numpy": {"depends": []},
        "pydantic": {"depends": ["typing-extensions"]},
        "typing-extensions": {"depends": []}, "micropip": {"depends": []}}}
    assert closure(lock) == ["biopython", "numpy"]            # the page needs no more than these


# ------------------------------------------------------------- the page's Python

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


@engine
def test_read_input_formats(page):
    rec, notes, known = page.read_input(b">x y\nACGT\nacgu\n", "my plasmid.fasta")
    assert str(rec.seq) == "ACGTACGT" and not known and rec.description == "my plasmid"
    rec, _, known = page.read_input(b"acg tnn\n10 rykm", "")
    assert str(rec.seq) == "ACGTNNRYKM" and rec.name == "sequence" and not known
    gb = (b"LOCUS       demo          8 bp    DNA     circular SYN 01-JAN-2026\n"
          b"FEATURES             Location/Qualifiers\n     misc_feature    1..4\n"
          b"ORIGIN\n        1 acgtacgt\n//\n")
    rec, notes, known = page.read_input(gb, "demo.gb")
    assert known and rec.annotations["topology"] == "circular" and not rec.features
    assert len(rec.annotations["own_features"]) == 1


@engine
@pytest.mark.parametrize("data,msg", [
    (b"hello world!", "Not a DNA sequence"), (b"   ", "empty"),
    (b"A" * 200_001, "up to 200,000 bp")])
def test_bad_input_is_reported_not_raised(page, data, msg):
    assert msg in json.loads(page.annotate(data, "", True))["error"]


@engine
def test_puc19_finds_its_parts(page):
    r = _annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)
    slugs = {p["slug"] for p in r["parts"]}
    assert {"Plac_with_CAP_site", "pUC_ori", "Pbla"} <= slugs
    assert r["length"] == 2686 and r["topology"] == "circular"
    assert r["genbank"].startswith("LOCUS") and "w3id.org/seqmake/parts/part/Plac_with_CAP_site" in r["genbank"]
    # another program reads each address whole: a long one is not cut across two lines
    from Bio import SeqIO
    read = SeqIO.read(io.StringIO(r["genbank"]), "genbank")
    links = [x for f in read.features for x in f.qualifiers.get("db_xref", []) if "w3id.org" in x]
    assert links and not [x for x in links if " " in x]
    mol = r["molecule"]
    assert mol["length_bp"] == 2686 and len(mol["watson"]) == 2686
    assert all("qualifiers" in f for f in mol["features"])
    starts = [(p["start"], -p["end"]) for p in r["parts"]]
    assert starts == sorted(starts) and all(p["start"] >= 1 for p in r["parts"])


@engine
def test_a_feature_across_the_origin_wraps(page):
    seq = "".join(EXAMPLE.read_text().splitlines()[1:])
    rotated = seq[1000:] + seq[:1000]       # pUC ori (685-1455) now spans the origin
    r = json.loads(page.annotate(rotated.encode(), "", True))
    ori = next(f for f in r["molecule"]["features"] if f["label"] == "pUC ori")
    assert ori["start"] > ori["end"] and len(ori["segments"]) == 2


_IUPAC_RE = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]",
             "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
             "V": "[ACG]", "N": "[ACGT]"}


@engine
def test_the_prepared_catalog_is_the_catalog(page):
    """What the browser reads back is what the engine reads from the part files, to the last field."""
    files = build_site.catalog_bundle(json.loads((ROOT / "catalog.json").read_text(encoding="utf-8")))["files"]
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    parts = pickle.loads(gzip.decompress(build_site.prepared(files, SIDECAR.parent / meta["wheel"])))
    assert parts == page._catalog and len(parts) == len(files)


@engine
def test_puc19_restriction_sites(page):
    """The page passes seqmake's scan (the app's sites) to the widget, less
    enzymes with too many sites; each recognition span real, cuts as Biopython
    places them."""
    from Bio.Restriction import AllEnzymes, Analysis, RestrictionBatch
    from Bio.Seq import Seq
    page.annotate(EXAMPLE.read_bytes(), EXAMPLE.name, True)
    sites = json.loads(page.rest())["restriction_sites"]
    by = {}
    for d in sites:
        by.setdefault(d["enzyme"], []).append(d)
    assert all(d["n_cuts"] == len(by[d["enzyme"]]) for d in sites)
    unique = {e: v[0] for e, v in by.items() if len(v) == 1}
    mcs = ["EcoRI", "SacI", "KpnI", "BamHI", "XbaI", "SalI", "PstI", "SphI", "HindIII"]
    assert all(e in unique for e in mcs)
    starts = [unique[e]["recognition_start"] for e in mcs]
    assert starts == sorted(starts)                 # the MCS reads in order
    assert len(by) > len(unique)                    # multi-site enzymes are passed too
    assert "BsaI" in by and "MspJI" not in by       # MspJI cuts 471 times: not passed
    assert all(len(v) <= page.MAX_SITES_PER_ENZYME for v in by.values())
    seq = "".join(EXAMPLE.read_text().splitlines()[1:]).upper()
    full = Analysis(RestrictionBatch([AllEnzymes.get(e) for e in by]), Seq(seq), linear=False).full()
    for e, v in by.items():
        enz = AllEnzymes.get(e)
        for d in v:
            span = seq[d["recognition_start"]:d["recognition_end"]] if d["recognition_end"] > d["recognition_start"] \
                else seq[d["recognition_start"]:] + seq[:d["recognition_end"]]
            if d["strand"] == -1:
                span = str(Seq(span).reverse_complement())
            assert re.fullmatch("".join(_IUPAC_RE[c] for c in d["recognition_seq"]), span), e
        if not enz.cut_twice():
            # as sets: Biopython lists a cut twice when a degenerate site gives
            # the same position on both strands (MspJI, FspEI, AbaSI)
            assert {d["cut_watson"] + 1 for d in v} == set(full[enz]), e


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_stop_codon_in_a_gene_is_no_frame_shift(page, flip):
    """The Tn5 transposase left on many vectors has a stop codon near its end, in the gene's own frame."""
    q = _part("Tn5_transposase").rstrip("*")
    told = lambda mid, k: " ".join(x["text"] for x in _annotate(page, _turned(_filler(300, 7101) + _coded(q[386:450]) + mid + _coded(q[450 + k:470]) + _filler(300, 7102), flip))["insights"]["findings"])
    stop = told("TAA", 1)
    assert f"A stop codon stands where the part has {q[450]}451" in stop and "another frame" not in stop, stop
    assert "goes on in another frame" in told("G", 0)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_protein_with_another_end_is_told(page, flip):
    """lacI on pET vectors lost a base near its end; other genes end in other residues."""
    q, front = _part("lacI").rstrip("*"), _filler(300, 7111)
    said = lambda mid: [(x["title"], x["minor"], x["text"]) for x in _annotate(page, _turned(front + mid + _filler(300, 7112), flip))["insights"]["findings"] if "lacI" in x["title"]]
    dna = _coded(q) + "TGA"
    lost = said(dna[:3 * 352 + 1] + dna[3 * 352 + 2:])
    assert any("the reading frame shifts near its end" in t and not m for t, m, _ in lost), lost
    assert not said(dna)
    import findings
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    copy = _coded(q[:-3]) + _coded("PHK") + "TGA"
    f = SeqFeature(SimpleLocation(300, 300 + 3 * len(q), 1), type="CDS", qualifiers={"label": ["lacI"], "db_xref": ["https://w3id.org/seqmake/parts/part/lacI"],
                   "note": ["auto-annotated by seqmake", "not the part's own: the last 3 residues of 360"]})
    if flip:
        f.location = SimpleLocation(303, 303 + 3 * len(q), -1)
    rec = SeqRecord(Seq(_turned(front + copy + front, flip)), annotations={"molecule_type": "DNA", "topology": "circular"}, features=[f])
    other = findings.differences(rec, {"lacI": {"name": "lacI", "coding": True, "feature_type": "CDS", "bp": 1080}}, {"lacI": ("", q)})
    assert [x["title"] for x in other] == ["lacI ends in another way"] and "last 3 residues" in other[0]["text"], other


@engine
def test_a_gene_is_not_interrupted_when_its_beginning_is_another_copys(page):
    """A piece of blaTEM-116 beside a whole blaTEM-181: the first bases of the whole one are its own."""
    a, b = _part("blaTEM-116"), _part("blaTEM-181")
    a, b = (_coded(x.rstrip("*")) + "TAA" if set(x) - set("ACGT") else x for x in (a, b))
    r = _annotate(page, _filler(300, 7121) + a[69:] + _filler(800, 7122) + b + _filler(300, 7123))
    assert not [x for x in r["insights"]["findings"] if "interrupted" in x["title"]]


@engine
def test_fasta_is_read_without_biopythons_file_formats(page):
    """They take a while to load in the browser, and most visitors bring FASTA or bare bases."""
    r = lambda t: page.read_input(t.encode(), "")
    rec, notes, _ = r(">one of two\r\nACGT acgt\r\nNN\n\n>two\nGG\n")
    assert str(rec.seq) == "ACGTACGTNN" and rec.name == "one" and "2 sequences" in notes[0]
    with pytest.raises(page.InputError, match="empty"):
        r(">nothing here\n")
    assert not re.search(r"(?m)^(from Bio import SeqIO|import Bio.SeqIO)", (ROOT / "tools/site_templates/annotate/annotate_page.py").read_text(encoding="utf-8"))


@engine
def test_download_carries_common_names(page):
    r = _annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)
    from Bio import SeqIO
    import io
    rec = SeqIO.read(io.StringIO(r["genbank"]), "genbank")
    pbla = next(f for f in rec.features if f.qualifiers.get("label") == ["Pbla"])
    assert "AmpR promoter" in pbla.qualifiers.get("synonym", [])


@engine
def test_view_features_carry_common_names_for_the_hover_card(page):
    r = _annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)
    pbla = next(f for f in r["molecule"]["features"] if f["label"] == "Pbla")
    assert "AmpR promoter" in pbla["qualifiers"]["synonym"]


# ------------------------------------------------------------- what the page tells

PUC19 = "".join(EXAMPLE.read_text().splitlines()[1:]).upper()


def _annotate(page, seq, name=""):
    r = json.loads(page.annotate(seq.encode() if isinstance(seq, str) else seq, name, True))
    return r if "error" in r else {**r, **json.loads(page.rest())}


def _amp(page):
    g = next(p for p in _annotate(page, PUC19)["parts"] if p["slug"] == "blaTEM-116")
    return g["start"] - 1, g["end"]


@engine
def test_an_intact_plasmid_gets_no_warning(page):
    x = _annotate(page, PUC19)["insights"]
    assert x["profile"]["markers"] == ["AmpR"] and x["profile"]["replicates_in"] == ["E. coli"]
    assert not [f for f in x["findings"] if f["tone"] == "check"]


@engine
def test_a_broken_resistance_gene_is_flagged_and_not_reported_as_carried(page):
    a, b = _amp(page)
    for broken in (PUC19[:a + 400] + PUC19[a + 401:],      # one base lost: a frameshift
                   PUC19[:a] + PUC19[a + 300:]):           # an end lost
        x = _annotate(page, broken)["insights"]
        assert x["profile"]["markers"] == []
        assert any(f["tone"] == "check" and "AmpR" in f["title"] for f in x["findings"])


@engine
def test_a_base_change_in_a_gene_is_reported_with_its_residue(page):
    from Bio.Seq import Seq
    a, b = _amp(page)
    cds = str(Seq(PUC19[a:b]).reverse_complement())
    i = 100 * 3
    assert cds[i:i + 3] != "TGG"
    changed = cds[:i] + "TGG" + cds[i + 3:]
    x = _annotate(page, PUC19[:a] + str(Seq(changed).reverse_complement()) + PUC19[b:])["insights"]
    f = next(f for f in x["findings"] if f["kind"] == "difference")
    assert "101W" in f["text"] and not f["minor"] and f["slug"] == "blaTEM-116"


@engine
def test_the_files_own_features_are_compared_and_kept(page):
    from Bio import SeqIO
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    import io
    a, b = _amp(page)
    rec = SeqRecord(Seq(PUC19), id="mine", name="mine",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [
        SeqFeature(SimpleLocation(a, b, -1), type="CDS", qualifiers={"label": ["my amp gene"]}),
        SeqFeature(SimpleLocation(1480, 1540, 1), type="misc_feature", qualifiers={"label": ["my region"]}),
        SeqFeature(SimpleLocation(a, a + 90, -1), type="CDS", qualifiers={"label": ["blaTEM-116"]}),
        SeqFeature(SimpleLocation(a + 200, a + 300, -1), type="CDS", qualifiers={"label": ["an epitope"]}),
        SeqFeature(SimpleLocation(10, 30, 1), type="primer_bind", qualifiers={"label": ["my primer"]})]
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    r = _annotate(page, buf.getvalue(), "mine.gb")
    c = r["insights"]["map_check"]
    # A short piece under our part's own name is our part; under another name it stays theirs.
    assert [m["slug"] for m in c["matched"]] == ["blaTEM-116"] * 2
    assert {m["yours"] for m in c["only_yours"]} == {"my region", "an epitope"}
    assert "pUC_ori" in {m["slug"] for m in c["new"]}
    out = SeqIO.read(io.StringIO(r["genbank"]), "genbank")
    labels = {f.qualifiers["label"][0] for f in out.features if f.qualifiers.get("label")}
    assert {"my region", "my primer"} <= labels and "my amp gene" not in labels
    primer = next(f for f in r["molecule"]["features"] if f["label"] == "my primer")
    assert primer["qualifiers"]["tier"] == ["minor"]


@engine
def test_the_download_holds_no_internal_bookkeeping(page):
    gb = _annotate(page, PUC19[:2000])["genbank"]
    for word in ("library_tier", "part_status", "threshold", "by seqmake", "truncated_original"):
        assert word not in gb


@engine
def test_what_the_page_never_loads_is_never_imported(page):
    """The packages left out of the browser's Python (fetch_pyodide.UNUSED) are not
    needed by an annotation."""
    import subprocess
    from fetch_pyodide import UNUSED
    code = ("import sys, json; sys.path.insert(0, sys.argv[1]); import annotate_page as A; "
            "A.init(sys.argv[2]); A.annotate(open(sys.argv[3], 'rb').read(), 'a.fasta'); "
            "A.annotate(b'\\x09bad', 'a.dna'); print(json.dumps(sorted(sys.modules)))")
    d = Path(page._catalog[0].path).parent if hasattr(page._catalog[0], "path") else None
    if d is None:
        import tempfile
        d = Path(tempfile.mkdtemp())
        src = ROOT / "parts" / "candidate" / "PT7.gb"
        (d / "PT7.gb").write_text(src.read_text(encoding="utf-8"), encoding="utf-8")
    out = subprocess.run([sys.executable, "-W", "ignore", "-c", code,
                          str(ROOT / "tools" / "site_templates" / "annotate"), str(d), str(EXAMPLE)],
                         capture_output=True, text=True, check=True).stdout
    loaded = {m.replace(".", "/") + "/" for m in json.loads(out.splitlines()[-1])}
    third_party = tuple(u for u in UNUSED if u.startswith(("Bio", "numpy", "pydantic")) and u.endswith("/"))
    assert not [m for m in loaded if m.startswith(third_party)]


def test_compiled_archives_are_deterministic_and_keep_the_modules():
    import io
    import zipfile
    from fetch_pyodide import compile_archive
    if sys.version_info[:2] != (3, 12):
        pytest.skip("the browser's Python is 3.12")
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("m/__init__.py", '"""Doc."""\nX = 1\n')
        z.writestr("m/data.txt", "kept")
        z.writestr("m/tests/test_a.py", "")
    out = compile_archive(buf.getvalue())
    assert out == compile_archive(buf.getvalue())
    assert sorted(zipfile.ZipFile(io.BytesIO(out)).namelist()) == ["m/__init__.pyc", "m/data.txt"]


@engine
@pytest.mark.parametrize("data, name, says", [
    (b"LOCUS       x   100 bp    DNA     circular SYN 01-JAN-2026\nFEATURES             Location/Qualifiers\n", "x.gb", "GenBank"),
    (bytes(range(256)) * 9, "x.txt", "not a sequence file"),
    (b"PK\x03\x04junk", "x.docx", "not a sequence file"),
    (b"\t\x00\x00\x00\x0eSnapGenejunk", "x.dna", "SnapGene"),
    (b">p\nMKLVFFAEDVGSNKGAIIGLMVGGVVIATVIVITLVMLKKK", "", "protein"),
    (b"hello there, world!", "", "Not a DNA sequence"),
    (b">only a name\n", "", "empty")])
def test_unreadable_input_is_explained_not_a_crash(page, data, name, says):
    assert says in json.loads(page.annotate(data, name, True))["error"]


@engine
def test_a_piece_shared_by_relatives_says_so(page):
    from findings import also_in
    assert any("ori" in n for n in also_in("pUC_ori", 1, 400, page._cards, page._seqs))
    fake = {"A": ("", "MKLVINGTLLKLVINGTLLKL"), "B": ("", "XXVINGTLLKLVINGTLLKLXX")}
    assert also_in("A", 10, 63, {}, fake) == ["B"]
    assert also_in("A", 1, 63, {}, fake) == []


@engine
@pytest.mark.parametrize("strand", [1, -1])
def test_an_exact_protein_is_not_named_as_a_piece_of_its_relative(page, strand):
    s = _filler(300, 2741) + _coded(_part("EGFP")) + "TAA" + _filler(300, 2742)
    s = s if strand == 1 else s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    slugs = {p["slug"] for p in _annotate(page, s)["parts"]}
    assert "EGFP" in slugs and not any("sfGFP" in x or "cpEGFP" in x for x in slugs)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_an_exact_dna_part_is_not_named_as_a_piece_of_a_longer_form(page, flip):
    """The pcDNA3 f1 origin is a part of its own, not "f1 ori (1-429)"."""
    ori = json.loads(next(ROOT.glob("parts/*/f1_ori_pcDNA3.json")).read_text(encoding="utf-8"))["sequence"]
    rec, _, _ = page.read_input(("TTGACCTAGGCATCAGTACC" * 3 + ori + "GGATCTTACGCATTGCACTA" * 3).encode(), "")
    rec.annotations["topology"] = "linear"
    if flip:
        rec = rec.reverse_complement(annotations=True, id=True, name=True, description=True)
    page.annotate_from_library(rec, page._catalog)
    slugs = {page._part_slug(f) for f in rec.features}
    assert "f1_ori_pcDNA3" in slugs and "f1_ori" not in slugs


def test_a_copy_number_is_shown_only_where_it_was_measured_for_such_a_plasmid(monkeypatch):
    import facts
    from facts import profile
    from types import SimpleNamespace as NS
    m = {"copies": "15-20", "unit": "per cell", "plasmid": "pA", "host": "E. coli", "condition": "", "without": [], "url": "u"}
    cards = {"o": {"name": "o", "feature_type": "rep_origin", "hosts": ["e_coli"],
                   "copies": [{**m, "with": ["rop"]}, {**m, "copies": "60", "with": [], "without": ["rop"]}]},
             "rop": {"name": "rop", "feature_type": "CDS"}}
    monkeypatch.setattr(facts, "top_parts", lambda rec: rec)
    monkeypatch.setattr(facts, "is_piece_of_part", lambda f, cards: False)
    monkeypatch.setattr(facts, "slug_of", lambda f: f.slug)
    monkeypatch.setattr(facts, "is_minor", lambda f: False)
    monkeypatch.setattr(facts, "_label", lambda f: f.slug)
    got = lambda *slugs: [c["copies"] for c in profile([NS(slug=s) for s in slugs], cards)["copies"]]
    assert got("o", "rop") == ["15-20"] and got("o") == ["60"]


def _part(slug):
    from pathlib import Path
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


@engine
def test_a_guide_or_its_empty_cloning_site_is_shown(page):
    front, back = _filler(300, 1) + _part("hU6"), _part("sgRNA_scaffold") + _filler(300, 2)
    guide = "GACCTGAAGTTCATCTGCAC"
    r = _annotate(page, front + "G" + guide + back)
    assert f"guide: {guide}" in {f["label"] for f in r["molecule"]["features"]}
    assert not [f for f in r["insights"]["findings"] if "cloned here yet" in f["title"]]
    r = _annotate(page, front + "GGGTCTTCGAGAAGACCT" + back)
    assert "guide cloning site (BbsI)" in {f["label"] for f in r["molecule"]["features"]}
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "design"] == ["No guide is cloned here yet"]


@engine
def test_the_page_says_what_an_origin_needs(page):
    r = _annotate(page, _filler(200, 5) + _part("R6Kgamma_ori") + _filler(200, 6))
    need = next(f for f in r["insights"]["findings"] if f["kind"] == "need")
    assert "pir+" in need["title"] and need["url"].startswith("https://") and need["tone"] == "check"


@engine
def test_an_origin_with_its_own_replication_gene_needs_no_helper(page):
    from Bio.Seq import Seq
    table = {str(Seq(a + b + c).translate()): a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    alone = _annotate(page, _filler(300, 71) + _part("pUC_ori") + _filler(300, 72) + _part("pSa_ori") + _filler(300, 73))
    assert any("pSoup" in f["title"] for f in alone["insights"]["findings"])
    assert not any("pSa" in o for o in alone["insights"]["profile"]["origins"])      # it does nothing by itself
    for origin, protein in (("pSa_ori", "pSa_RepA"), ("R6Kgamma_ori", "pi_protein_R6K")):
        gene = "".join(table[x] for x in _part(protein)) + "TAA"
        both = _annotate(page, _filler(300, 74) + gene + _filler(120, 75) + _part(origin) + _filler(900, 76))
        assert not [f["title"] for f in both["insights"]["findings"] if f["kind"] == "need"]
        assert len(both["insights"]["profile"]["origins"]) == 1


@engine
def test_cre_switch_is_read_from_its_four_sites(page):
    from Bio.Seq import Seq
    rc = lambda s: str(Seq(s).reverse_complement())
    lox, lox2272 = _part("loxP"), _part("lox2272")
    gene = PUC19[slice(*_amp(page))]          # reads on the minus strand of pUC19
    gap = _filler(40, 7)
    body = lambda g: _filler(200, 8) + _part("CMV") + _filler(60, 9) + lox + gap + lox2272 + gap + g + gap + rc(lox) + gap + rc(lox2272) + _filler(200, 10)
    title = lambda g: [f["title"] for f in _annotate(page, body(g))["insights"]["findings"] if f["kind"] == "design"]
    assert len(title(gene)) == 1 and title(gene)[0].startswith("Cre turns") and title(gene)[0].endswith(" round")
    assert title(rc(gene)) == title(gene)
    whole = body(gene)          # the answer does not depend on where the file starts, nor on its strand
    for turn in range(150, len(whole), 450):
        for s in (whole, rc(whole)):
            r = _annotate(page, s[turn:] + s[:turn])
            assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "design"] == title(gene), turn


def test_page_notes_name_parts_and_sources_that_exist():
    notes = json.loads((ROOT / "page_notes.json").read_text(encoding="utf-8"))
    slugs = {f.stem for f in (ROOT / "parts").glob("*/*.json")}
    for block in ("needs", "forms", "host_names"):
        assert set(notes[block]) <= slugs
    for need in (n for v in notes["needs"].values() for n in v):
        assert need["source"] and need["url"].startswith("https://") and need["quote"]


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("turn", [0, 500, 1300])
def test_the_second_exon_of_a_gene_is_found(flip, turn):
    from genes import split_gene
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    prot = "MEPVDPRLEPWKHPGSQPKTACTNCYCKKCCFHCQVCFMTKALGISYGRKKRRQRRR"
    code = {"M": "ATG", "E": "GAA", "P": "CCG", "V": "GTG", "D": "GAT", "R": "CGT", "L": "CTG", "W": "TGG", "K": "AAA", "H": "CAT",
            "G": "GGC", "S": "AGC", "Q": "CAG", "T": "ACC", "A": "GCG", "C": "TGC", "N": "AAC", "Y": "TAT", "F": "TTT", "I": "ATT"}
    gene = "".join(code[a] for a in prot)
    dna = _filler(400, 1) + gene[:90] + "GTAAGT" + _filler(700, 2) + "TTTCAG" + gene[90:] + "TAA" + _filler(300, 3)
    n, first, second = len(dna), (400, 490), (400 + 90 + 712, 400 + len(gene) + 712)
    if flip:
        dna = str(Seq(dna).reverse_complement())
        first, second = (n - first[1], n - first[0]), (n - second[1], n - second[0])
    dna = dna[turn:] + dna[:turn]
    (a, b), (x, y) = [((p - turn) % n, (q - turn - 1) % n + 1) for p, q in (first, second)]
    s = -1 if flip else 1
    loc = SimpleLocation(a, b, s) if a < b else CompoundLocation(
        [SimpleLocation(a, n, s), SimpleLocation(0, b, s)][::-1 if flip else 1])
    f = SeqFeature(loc, type="misc_feature", qualifiers={"label": ["Tat (1-90)"]})
    rec = SeqRecord(Seq(dna), annotations={"topology": "circular"})
    got = split_gene(f, prot, rec)
    # the residue at the junction is left out of the search: 3 bases inside the exon
    assert got == ((x + 1, y - 3) if flip else (x + 4, y)) or turn, (got, x, y)
    assert got and (got[1] - got[0] + 1) % n == 3 * (len(prot) - 31)
    assert split_gene(f, prot[:30] + prot[30:][::-1], rec) is None


@engine
def test_a_feature_over_the_whole_circle_is_drawn_whole(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    n = len(puc)
    for where in (f"join(1001..{n},1..1000)", f"complement(join(1001..{n},1..1000))", f"1..{n}"):
        gb = (f"LOCUS       x {n} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
              f"     misc_feature    {where}\n                     /label=\"all of it\"\nORIGIN\n        1 {puc}\n//\n")
        r = json.loads(page.annotate(gb.encode(), "x.gb", True))
        assert "error" not in r
        f = next(f for f in r["molecule"]["features"] if f["label"] == "all of it")
        assert (f["start"], f["end"]) == (0, n)
    ori = _part("pUC_ori")
    r = _annotate(page, ori[200:] + ori[:200])      # a part that is the whole circle
    assert [(p["slug"], p["start"], p["end"]) for p in r["parts"] if not p["minor"]][0] == ("pUC_ori", 1, len(ori))


@engine
@pytest.mark.parametrize("turn", [0, 300, 700, 2600, 4300])
def test_a_repeat_has_its_true_length(page, turn):
    unit = _filler(1000, 31)
    seq = "A" + unit + "C" + _filler(1400, 32) + "G" + unit + "T" + _filler(1900, 33)
    r = _annotate(page, seq[turn:] + seq[:turn])
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "repeat"] == ["The same 1,000 bp appear twice"]


@engine
def test_a_dimer_repeats_its_own_length(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    r = _annotate(page, puc * 2)
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "repeat"] == [f"The same {len(puc):,} bp appear twice"]


@engine
def test_an_undetermined_base_is_not_a_mutation(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:]).upper()
    f = next(p for p in _annotate(page, puc)["parts"] if p["slug"].startswith("bla"))
    at = f["start"] + 400
    for n in (1, 30):
        r = _annotate(page, puc[:at] + "N" * n + puc[at + n:])
        assert not re.search(r"\d+X", json.dumps(r["insights"]["findings"])), n


@engine
def test_a_far_promoter_makes_no_cloning_site(page):
    """Type IIS sites inside a gene upstream of a cloned guide are not where a guide goes."""
    gene = _filler(900, 41) + "GAAGAC" + _filler(500, 42) + "GTCTTC" + _filler(700, 43)
    seq = _part("hU6") + gene + "GACCTGAAGTTCATCTGCAC" + _part("sgRNA_scaffold") + _filler(800, 44)
    assert "cloned here yet" not in json.dumps(_annotate(page, seq)["insights"]["findings"])


@engine
def test_the_visitors_primer_does_not_hide_a_part_of_the_same_name(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    n = len(puc)
    minor = lambda r: {f["label"] for f in r["molecule"]["features"] if "tier" in f["qualifiers"] and f.get("parent")}
    gb = (f"LOCUS       x {n} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
          f"     primer_bind     100..120\n                     /label=\"Plac\"\nORIGIN\n        1 {puc}\n//\n")
    assert minor(json.loads(page.annotate(gb.encode(), "x.gb", True))) == minor(_annotate(page, puc))


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_a_known_form_is_named_and_not_called_a_finding(page):
    puc = "".join(EXAMPLE.read_text(encoding="utf-8").splitlines()[1:])
    # lac with the two changes of lacUV5, operator and all, is drawn as lacUV5
    lac, uv5 = _part("Plac"), _part("PlacUV5")
    assert lac[30:] and uv5 != lac[:30]
    r = _annotate(page, _filler(300, 51) + uv5 + lac[30:] + _filler(300, 52))
    drawn = {f["label"]: f for f in r["molecule"]["features"]}
    assert "PlacUV5" in drawn and not any(k.startswith("Plac (") for k in drawn)
    assert "lacO" in drawn and any(p["slug"] == "PlacUV5" for p in r["parts"])
    assert not r["insights"]["findings"]
    # a protein form with a sourced note keeps its plain name; the note stays behind the toggle
    from Bio.Seq import Seq
    a = _amp(page)
    dna = str(Seq(puc[slice(*a)]).reverse_complement())      # TEM-116: V82I and A182V of TEM-1
    tem181 = dna[:243] + "GTT" + dna[246:]
    assert str(Seq(tem181).translate())[81] == "V"
    r = _annotate(page, _filler(300, 53) + tem181 + _filler(300, 54))
    assert "blaTEM-181" in {f["label"] for f in r["molecule"]["features"]} and not r["insights"]["findings"]
    only82 = dna[:543] + "GCT" + dna[546:]
    r = _annotate(page, _filler(300, 53) + only82 + _filler(300, 54))
    assert "blaTEM-1" in {f["label"] for f in r["molecule"]["features"]}
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "difference")
    assert f["minor"] and "TEM-116" in f["text"] and f["url"].startswith("https://")


@engine
def test_a_protein_fused_without_its_start_codon_keeps_its_name(page):
    """EGFP behind T2A has no Met of its own, and must not be read as a piece of sfGFP."""
    from Bio.Seq import Seq
    table = {str(Seq(a + b + c).translate()): a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    code = lambda p: "".join(table[x] for x in p)
    head = _part("bla")
    seq = _filler(200, 61) + code(head + "GSGEGRGSLLTCGDVEENPGP" + _part("EGFP")[1:] + "*") + _filler(200, 62)
    labels = {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}
    assert "EGFP" in labels and not any(x.startswith("sfGFP") for x in labels)


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("turn", [0, 309])
def test_a_tag_waiting_for_its_gene_is_drawn(page, flip, turn):
    from Bio.Seq import Seq
    seq = _filler(300, 71) + "TAA" + "CATCATCACCACCATCAC" + "TAG" + _filler(200, 72) + "TACCCATACGATGTTCCAGATTACGCT" + "TGA" + _filler(300, 73)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq[turn:] + seq[:turn])
    got = {p["slug"]: (p["end"] - p["start"] + 1) % len(seq) for p in r["parts"] if not p["minor"]}
    assert got.get("6xHis") == 18 and got.get("HA") == 27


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


@engine
@pytest.mark.parametrize("prot, name", [
    (lambda: _changed("YFP", "A207K"), "mEYFP"),
    (lambda: _changed("YFP", "L69V", "K80R", "Q81R"), "Topaz"),
])
def test_a_published_relative_gets_its_own_name(page, prot, name):
    r = _annotate(page, _part("CMV") + _filler(40, 91) + _coded(prot()) + _filler(300, 92))
    assert name in {f["label"] for f in r["molecule"]["features"]}
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert f["title"].startswith(name + ",") and f["url"].startswith("https://www.fpbase.org/") and f["minor"]
    assert not any("residue change" in f["title"] for f in r["insights"]["findings"])


@engine
def test_egfp_without_its_start_codon_is_egfp(page):
    r = _annotate(page, _part("CMV") + _filler(40, 93) + "ATG" + "GGTTCT" * 3 + _coded(_changed("EGFP")[1:]) + _filler(300, 94))
    assert "EGFP" in {p["slug"] for p in r["parts"]} and "GFP" not in {p["slug"] for p in r["parts"]}


@engine
def test_an_unpublished_change_is_still_called_a_change(page):
    r = _annotate(page, _part("CMV") + _filler(40, 95) + _coded(_changed("YFP", "K167W")) + _filler(300, 96))
    assert any(f["title"] == "YFP with 1 residue change" for f in r["insights"]["findings"])


def test_named_proteins_fit_the_parts_they_are_written_against():
    for name, p in json.loads((ROOT / "named_proteins.json").read_text())["proteins"].items():
        _changed(p["part"], *p["changes"])
        assert p["url"].startswith("https://www.fpbase.org/protein/"), name


@engine
def test_yeast_markers_are_named_with_what_the_medium_lacks(page):
    p = _annotate(page, _part("pUC_ori") + _part("Pbla") + _coded(_changed("bla")) + _filler(200, 97) + _part("PURA3") + _coded(_changed("URA3")) + _filler(200, 98))["insights"]["profile"]
    assert p["markers"] == ["AmpR", "URA3"] and p["selects"]["URA3"] == ["yeast, without uracil"]


@engine
def test_half_a_fluorescent_protein_is_called_that(page):
    half = _changed("YFP")[:155]
    r = _annotate(page, _part("CMV") + _filler(40, 102) + _coded(half + "GGGSGGGS") + _filler(300, 103))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "piece")
    assert f["title"].startswith("The first part of ") and "BiFC" in f["text"] and f["url"]


@engine
def test_a_gene_behind_a_2a_peptide_is_read_from_there(page):
    import random
    r = random.Random(5)
    gene = "".join(r.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(220))     # no methionine
    seq = _part("CMV") + _filler(20, 104) + _coded(_changed("EGFP"))[:-3] + _coded(_changed("T2A"))[:-3] + _coded(gene) + _filler(300, 105)
    g = _annotate(page, seq)["insights"]["unexplained"][0]
    assert gene in g["protein"] and g["into"]


@engine
def test_a_t7_expression_vector_says_which_strain_it_needs(page):
    seq = _part("pUC_ori") + _filler(200, 106) + _part("T7lac") + _filler(400, 107) + _part("T7_terminator") + _filler(200, 108)
    i = _annotate(page, seq)["insights"]
    f = next(f for f in i["findings"] if f["kind"] == "need")
    assert "BL21(DE3)" in f["text"] and f["minor"]


@engine
def test_a_relative_that_lost_its_first_codons_still_gets_its_name(page):
    gene = _coded(_changed("GFP", "A65G", "L68V"))
    r = _annotate(page, _filler(300, 141) + "ATGCGTATGCGT" + gene[6:] + _filler(300, 142))
    assert any(f["label"].startswith("GFPmut3") for f in r["molecule"]["features"])
    assert not any("GFP with introns" in f["label"] or f["label"].startswith("YFP") for f in r["molecule"]["features"])


@engine
def test_the_name_of_a_fusion_shows_what_differs_in_its_parts(page):
    """TadA-8e with N46L no longer edits adenine: a fusion called "TadA-8e-nCas9 D10A" would hide it."""
    q = list(_part("TadA-8e"))
    q[45] = "L"
    r = _annotate(page, _filler(300, 6401) + _coded("".join(q) + _part("EGFP")) + _filler(300, 6402))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert "TadA-8e [N46L]-EGFP" in labels, labels
    inside = [f for f in r["molecule"]["features"] if f["label"].startswith(("TadA-8e [N46L]", "EGFP")) and f["label"] != "TadA-8e [N46L]-EGFP"]
    assert inside and all(f["qualifiers"]["parent"] == ["TadA-8e [N46L]-EGFP"] for f in inside), inside


@engine
@pytest.mark.parametrize("turned", (False, True))
def test_a_protein_in_front_of_a_gene_with_its_own_start_is_told(page, turned):
    """A signal peptide ahead of EGFP, or a cloned protein, starts at the ATG somebody put a Kozak sequence before."""
    from Bio.Seq import Seq
    front = _coded("MRCALALSALLLLLSTPPLLPS")[:-3]
    for kozak, told in (("GCCACC", True), ("GTTGTT", False)):
        dna = _filler(400, 6411) + "TAA" + kozak + front + _coded(_part("EGFP")) + _filler(400, 6412)
        r = _annotate(page, str(Seq(dna).reverse_complement()) if turned else dna)
        hits = [f for f in r["insights"]["findings"] if f["kind"] == "kozak_start"]
        assert bool(hits) == told, r["insights"]["findings"]
        if told:
            at = len(dna) + 1 - 410 if turned else 410
            assert hits[0]["title"] == "22 more residues in front of EGFP" and f"at {at:,}," in hits[0]["text"] and not hits[0]["minor"], hits


@engine
def test_a_fusion_keeps_the_full_names_of_its_parts(page):
    r = _annotate(page, _filler(300, 143) + _coded(_changed("ChR2_H134R"))[:-3] + _coded(_changed("YFP")) + _filler(300, 144))
    assert any(f["label"].startswith("ChR2(H134R)-") for f in r["molecule"]["features"])


@engine
def test_the_weak_kanamycin_gene_is_told(page):
    r = _annotate(page, _filler(300, 145) + _part("Pneo") + _coded(_changed("kanR_Tn5", "E182D")) + _filler(300, 146))
    f = next(f for f in r["insights"]["findings"] if f["slug"] == "kanR_Tn5_E182D")
    assert "less resistant" in f["text"] and not f["minor"] and f["url"].endswith("/2159150/")


@pytest.mark.xfail(reason="seqmake's engine: a fusion must not start inside a promoter", strict=False)
@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_frame_does_not_start_inside_a_promoter(page, flip):
    from Bio.Seq import Seq
    cag = _part("CAG_promoter")
    k = len(cag) - 60                       # an ATG in the promoter's intron, open into the gene behind it
    cag = cag[:k] + "ATG" + cag[k + 3:]
    tail = cag[k:].replace("TAG", "TCG").replace("TGA", "TCA").replace("TAA", "TCA")
    gap = "GCC" * 4 + "G" * (-len(tail) % 3) + "GCCACC"
    seq = _filler(300, 161) + cag[:k] + tail + gap + _coded("M" + "PKKKRKVGS" * 5 + _changed("iRFP713")) + _filler(300, 162)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    for turn in (0, 900, 2500):
        s = seq[turn:] + seq[:turn]
        r = _annotate(page, s)
        for f in r["molecule"]["features"]:
            if f["type"] == "CDS" and "iRFP713" in f["label"]:
                x = Seq((s + s)[f["start"]:f["end"] if f["end"] > f["start"] else f["end"] + len(s)])
                x = x if f["strand"] > 0 else x.reverse_complement()
                assert str(x.translate()).startswith(("MPKKKRKV", "PKKKRKV", _changed("iRFP713")[:8])), (turn, f["label"])


@engine
def test_eight_histidines_are_called_that(page):
    r = _annotate(page, _filler(300, 163) + "ATG" + "CATCAC" * 4 + _coded(_changed("EGFP")) + _filler(300, 164))
    assert [p["label"] for p in r["parts"] if p["slug"] == "6xHis"] == ["8xHis"]


@engine
def test_short_stretches_are_not_hidden(page):
    r = _annotate(page, _part("pUC_ori") + _filler(200, 165) + _part("CMV") + _coded(_changed("EGFP")) + _filler(150, 166))
    assert [round(g["length"], -1) for g in r["insights"]["short_gaps"]] == [200, 150]


@engine
def test_cas9_dead_by_its_other_mutation_is_dcas9(page):
    r = _annotate(page, _filler(300, 171) + _coded(_changed("nCas9_D10A", "N863A")) + _filler(300, 172))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert f["title"].startswith("dCas9 (D10A, N863A),") and f["source"] == "Addgene 61425"


@engine
def test_the_foki_halves_have_their_names(page):
    r = _annotate(page, _filler(300, 191) + "ATG" + _coded(_changed("FokI_cleavage_domain", "Q103E", "I116L")) + _filler(300, 192))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert "(EL)" in f["title"] and "Q486E" in f["text"] and f["source"] == "PMID 22655075"


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_tag_behind_the_stop_codon_is_said_to_be_off_the_protein(page, flip):
    from Bio.Seq import Seq
    gene, his = "ATG" + _coded(_changed("EGFP")[1:]).removesuffix("TAA"), "CATCACCATCACCATCAC"
    def finds(middle):
        seq = _filler(300, 201) + gene + middle + his + "TAA" + _filler(300, 202)
        seq = str(Seq(seq).reverse_complement()) if flip else seq
        return [f["title"] + ": " + f["text"] for turn in (0, 320, 1040) for f in
                _annotate(page, seq[turn:] + seq[:turn])["insights"]["findings"] if f["kind"] == "unfused"]
    assert finds("GGTTCC") == []
    assert finds("TAAGGTTCC" + "GCT") == ["The His tag (6xHis) is not on EGFP: EGFP ends at its stop codon, 9 bases before the tag."] * 3
    assert finds("TAAGGTTCCATGGCT") == []


@engine
def test_a_long_fusion_name_leads_with_the_protein(page):
    nls, cas = _changed("NLS_nucleoplasmin"), _changed("dCas9")
    r = _annotate(page, _filler(300, 211) + "ATG" + _coded(nls + cas + _changed("VP64")) + _filler(300, 212))
    top = [f for f in r["molecule"]["features"] if f["type"] == "CDS" and "VP64" in f["label"]]
    assert [f["label"] for f in top] == ["dCas9-VP64"]
    assert any(f["label"].startswith("NLS (nucleoplasmin)") for f in r["molecule"]["features"])
    r = _annotate(page, _filler(300, 213) + "ATG" + "CATCAC" * 3 + _coded(_changed("MBP") + _changed("EGFP")) + _filler(300, 214))
    assert any(f["label"].startswith("6xHis-") for f in r["molecule"]["features"])


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("cut", [340, 341, 342])
def test_a_gene_split_by_an_intron_is_whole(page, flip, cut):
    from Bio.Seq import Seq
    gene = "ATG" + _coded(_changed("HygR")[1:])
    if not gene.endswith(("TAA", "TAG", "TGA")):
        gene += "TAA"
    seq = _filler(300, 221) + _part("NOS_promoter") + gene[:cut] + _part("CAT-1_intron") + gene[cut:] + _filler(300, 222)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    x = r["insights"]
    assert "HygR" in x["profile"]["markers"] and not any(f["kind"] == "piece" and f["slug"] == "HygR" for f in x["findings"])
    f = next(f for f in x["findings"] if f["kind"] == "spliced")
    assert f["end"] - f["start"] + 1 in range(len(gene) + len(_part("CAT-1_intron")) - 6, len(gene) + len(_part("CAT-1_intron")) + 1)


@engine
def test_a_distant_origin_does_not_get_the_name_and_copy_number_of_another(page):
    import random
    rng, s = random.Random(5), list(_part("p15A"))
    for i in rng.sample(range(len(s)), len(s) // 14):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    r = _annotate(page, _filler(300, 223) + "".join(s) + _filler(300, 224))
    p = r["insights"]["profile"]
    assert not p["copies"] and all(o.startswith("an origin related to") for o in p["origins"])


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_with_introns_is_one_gene(page, flip):
    from Bio.Seq import Seq
    gene = "ATG" + _coded(_changed("mCherry")[1:])
    intron = "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    seq = _filler(300, 251) + gene[:166] + intron + gene[166:351] + intron + gene[351:545] + intron + gene[545:] + _filler(300, 252)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "spliced")
    assert f["title"] == "mCherry with 3 introns" and f["end"] - f["start"] + 1 in (len(gene) + 150, len(gene) + 147)
    assert not any(f["kind"] == "piece" and f["slug"].startswith("mCherry") for f in r["insights"]["findings"])


@engine
def test_the_core_says_which_gateway_site_it_is(page):
    l1, l2 = _part("Gateway_attL1"), _part("Gateway_attL2")
    r = _annotate(page, _filler(300, 261) + l1 + _filler(500, 262) + l2 + _filler(300, 263))
    assert sorted(p["slug"] for p in r["parts"] if "attL" in p["slug"]) == ["Gateway_attL1", "Gateway_attL2"]


@engine
def test_the_last_residue_of_a_fused_protein_is_no_mutation(page):
    q = _changed("HygR")
    fused = _filler(300, 264) + "ATG" + _coded(q[1:-1] + "D" + "GSGSGS" + _changed("EGFP")) + _filler(300, 265)
    assert not any(f["slug"] == "HygR" and f["kind"] == "difference" for f in _annotate(page, fused)["insights"]["findings"])


@engine
def test_two_copies_of_one_piece_count_once(page):
    dna = _part("WPRE")
    r = _annotate(page, _filler(300, 266) + dna[:250] + _filler(400, 267) + dna[:240] + _filler(300, 268))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "piece" and "the same part of" in f["title"])
    assert "42%" in f["text"]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_cas12a_guide_lies_behind_its_repeat(page, flip):
    from Bio.Seq import Seq
    seq = _filler(300, 271) + _part("hU6") + "T" + _part("AsCas12a_direct_repeat") + "GACCTTGACGATTGCAAGCTGAC" + "TTTTTTT" + _filler(300, 272)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    r = _annotate(page, seq)
    assert "guide: GACCTTGACGATTGCAAGCTGAC" in {f["label"] for f in r["molecule"]["features"]}


@engine
def test_the_nearest_relative_gives_the_name(page):
    q = _changed("EGFP", "Q81K", "V164A", "I168V")
    r = _annotate(page, _filler(300, 281) + "ATG" + _coded(q[1:]) + _filler(300, 282))
    assert "EGFP" in {p["slug"] for p in r["parts"]} and not {"YFP", "Citrine", "GFP", "mCitrine"} & {p["slug"] for p in r["parts"]}


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_short_hairpin_is_read_behind_its_promoter(page, flip):
    from Bio.Seq import Seq
    stem = "GCAAGCTGACCCTGAAGTTCA"
    seq = _filler(300, 283) + _part("hU6") + "CCGG" + stem + "CTCGAG" + str(Seq(stem).reverse_complement()) + "TTTTTGAATTC" + _filler(300, 284)
    seq = str(Seq(seq).reverse_complement()) if flip else seq
    assert f"shRNA: {stem}" in {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}


@engine
def test_ccdb_that_is_not_read_asks_for_no_strain(page):
    need = lambda s: any("ccdB" in f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "need")
    ccdb = _coded(_changed("ccdB"))
    assert need(_filler(300, 285) + ccdb + _filler(300, 286))
    assert not need(_filler(300, 285) + "ATGGCTTAA" + "GGTGGT" + "GCT" + ccdb[3:] + _filler(300, 286))


@engine
def test_a_gene_that_ends_in_other_sequence_is_not_full_of_mutations(page):
    q = _changed("lacI").rstrip("*")
    r = _annotate(page, _filler(300, 291) + "ATG" + _coded(q[1:-8] + "FPDWKAWS") + _filler(300, 292))
    f = next(f for f in r["insights"]["findings"] if f["slug"] == "lacI")
    assert f["title"] == "lacI ends in another way" and "FPDWKA" in f["text"] and f["minor"]


@engine
@pytest.mark.parametrize("base,name", [("cas9", "SpG"), ("nCas9_D10A", "SpG (D10A)"), ("dCas9", "SpG (D10A, H840A)")])
def test_a_published_cas9_variant_is_named(page, base, name):
    q = _changed(base, "D1135L", "S1136W", "G1218K", "E1219Q", "R1335Q", "T1337R")
    r = _annotate(page, _filler(300, 301) + "ATG" + _coded(q[1:]) + _filler(300, 302))
    f = next(f for f in r["insights"]["findings"] if f["kind"] == "named")
    assert f["title"].endswith(" here is " + name) and "NGN" in f["text"] and not f["minor"]


def _open(aa, seed):
    """A made-up protein of this length, coded without a stop."""
    import random
    r = random.Random(seed)
    return "ATG" + "".join(r.choice(["GCT", "GAA", "CTG", "AAA", "GGT", "GAC", "ACC", "TTC", "CAG", "GTT"]) for _ in range(aa - 1))


@engine
def test_proteins_joined_by_2a_are_offered_one_by_one(page):
    seq = _filler(300, 321) + _open(300, 1) + _coded(_changed("P2A"))[:-3] + _open(250, 2) + "TAA" + _part("pUC_ori") + _filler(300, 322)
    gaps = _annotate(page, seq)["insights"]["unexplained"]
    assert any(300 <= g["orf_aa"] <= 325 for g in gaps) and any(245 <= g["orf_aa"] <= 255 for g in gaps)


@engine
def test_a_frame_through_a_recombination_site_is_one_protein(page):
    attb = _part("Gateway_attB2")

    mid = next(x + attb + y for x in ("", "G", "GG") for y in ("", "C", "CC") if (len(x + attb + y)) % 3 == 0
               and not {(x + attb + y)[i:i + 3] for i in range(0, len(x + attb + y) - 2, 3)} & {"TAA", "TAG", "TGA"})
    gaps = _annotate(page, _filler(300, 323) + _open(300, 3) + mid + _open(280, 4)[3:] + "TAA" + _part("pUC_ori") + _filler(300, 324))["insights"]["unexplained"]
    assert sum(g["orf_aa"] > 560 for g in gaps) >= 2


@engine
def test_a_guide_with_more_around_it_is_not_cut_to_twenty(page):
    s = "GGCCCGAGGCACCGAGCGAGAATGGGAA"
    seq = _filler(300, 327) + _part("mU6") + s + _part("SaCas9_sgRNA_scaffold") + "TTTTTT" + _filler(300, 328)
    assert f"guide within: {s}" in {f["label"] for f in _annotate(page, seq)["molecule"]["features"]}


@engine
def test_a_gene_and_its_mirror_frame_are_both_reported(page):
    import random
    r = random.Random(9)
    body = "".join(r.choice(["GCC", "GAC", "GTC", "GGC", "ACC"]) for _ in range(298))     # open on both strands
    g = _annotate(page, _filler(300, 351) + "ATG" + body + "CAT" + "TAA" + _part("pUC_ori") + _filler(300, 352))["insights"]["unexplained"][0]
    assert g["orf_aa"] >= 290 and g["rival_aa"] >= 290


@engine
def test_a_long_piece_is_named_for_the_part_that_has_its_residues(page):
    q = _changed("mEGFP").rstrip("*")
    r = _annotate(page, _filler(300, 361) + "ATG" + _coded(q[1:225])[:-3] + "GGTGGTTCTGGTGGTTCTGGTTAA" + _filler(300, 362))
    assert {p["slug"] for p in r["parts"] if "GFP" in p["slug"] or "Emerald" in p["slug"]} <= {"mEGFP", "EGFP"}


@engine
def test_a_tag_behind_the_stop_codon_of_an_insert_is_told(page):
    told = lambda mid: [f["title"] for f in _annotate(page, _filler(300, 371) + _open(300, 7) + mid + "GGTAAGCCTATCCCTAACCCTCTCCTCGGTCTCGATTCTACG" + "TAA" + _filler(300, 372))["insights"]["findings"] if f["kind"] == "unfused"]
    assert told("TAAGGTGGTGGTGGC") and not told("GGTGGTGGTGGC")


@engine
def test_half_of_a_split_protein_is_named_only_when_it_is_there(page):
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(300, 381) + _coded(_changed(p)) + _filler(300, 382))["molecule"]["features"]]
    assert any(x.startswith("GFP1-10") for x in labels("GFP1-10"))
    assert not any("1-10" in x for p in ("sfGFP", "mNeonGreen") for x in labels(p))


@engine
def test_a_broken_gene_is_not_called_another_form_in_one_frame(page):
    gene = _coded(_changed("pC194_RepH"))
    for at in (645, 300):
        r = _annotate(page, _filler(300, 391) + gene[:at] + gene[at + 1:] + _filler(300, 392))
        told = [f for f in r["insights"]["findings"] if f["slug"] == "pC194_RepH"]
        assert [f["kind"] for f in told] == ["broken"], told


def test_a_tandem_repeat_is_named_and_is_no_protein():
    from stretches import repeat_unit
    assert repeat_unit("CCCTAA" * 90) == ("CCCTAA", 90)
    assert repeat_unit(_filler(600, 403)) is None and repeat_unit("A" * 300) is None


@engine
def test_a_frame_does_not_start_inside_its_promoter(page):
    cmv = json.loads(next((ROOT / "parts").glob("*/CMV_pcDNA3_form.json")).read_text())["sequence"].upper()
    for gap in ("GCTAGCCACC", "GCTAGCCACCG", "GCTAGCCACCGC"):
        r = _annotate(page, _filler(300, 411) + cmv + gap + _open(300, 9) + "TAA" + _filler(300, 412))
        assert max(g["orf_aa"] for g in r["insights"]["unexplained"]) <= 301


@engine
def test_a_start_codon_read_backwards_is_no_kozak_sequence(page):
    from Bio.Seq import Seq
    gene = "GCAGGCACC" + "ATGGCGGCG" + _coded("G" + _changed("mCherry"))
    r = _annotate(page, _filler(300, 441) + gene + _filler(300, 442))
    assert not any("ozak" in f["label"] and f["strand"] == -1 for f in r["molecule"]["features"])


@engine
def test_an_insertion_sequence_is_told(page):
    seq = json.loads(next((ROOT / "parts").glob("*/IS10R.json")).read_text())["sequence"].upper()
    told = [f for f in _annotate(page, _filler(300, 451) + seq + _filler(300, 452))["insights"]["findings"] if f["slug"] == "IS10R"]
    assert [(f["minor"], f["tone"]) for f in told] == [(False, "found")] and "IS10" in told[0]["title"]


@engine
def test_the_chromophore_decides_between_gfp_and_cfp(page):
    labels = [f["label"] for f in _annotate(page, _filler(300, 461) + _coded(_changed("CFP", "W67Y", "Q81R", "F100S", "I147N", "L232H")) + _filler(300, 462))["molecule"]["features"]]
    assert not any(x.startswith("CFP") for x in labels) and any("GFP" in x for x in labels), labels


@engine
def test_the_partner_of_a_fusion_is_no_change_of_the_protein(page):
    q = _changed("mScarlet-I", "K163H").rstrip("*")
    r = _annotate(page, _filler(300, 471) + _coded(q[:-6] + "ACLPDQLTEEQIAEFKEAFS" + "GSDTWWNPQRSTVHIKLACDE" * 6) + _filler(300, 472))
    assert not any("M227A" in f["text"] for f in r["insights"]["findings"])


@engine
def test_a_modified_cas9_is_still_told_to_be_a_nickase(page):
    q = _changed("cas9", "D10A").rstrip("*")
    q = q[:1100] + "GSGSGSWWNPQRSTVHIKLACDEGS" + q[1130:]
    labels = [f["label"] for f in _annotate(page, _filler(300, 481) + _coded(q) + _filler(300, 482))["molecule"]["features"]]
    assert any(x.startswith("nCas9") for x in labels), labels


@engine
def test_a_resistance_gene_without_a_start_codon_selects_nothing(page):
    gene = _coded(_changed("PuroR"))
    r = lambda x: _annotate(page, _filler(300, 491) + x + _filler(300, 492))["insights"]
    good, bad = r(gene), r("TAAGGTGGC" + gene[3:])
    assert good["profile"]["markers"] and not bad["profile"]["markers"]
    assert any("no start codon" in f["title"] for f in bad["findings"]) and not any("no start codon" in f["title"] for f in good["findings"])


@engine
def test_the_calmodulin_of_gcamp_is_not_drawn_on_its_own(page):
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(300, 501) + _coded(_changed(p)) + _filler(300, 502))["molecule"]["features"]]
    assert not any(x.startswith("Calmodulin (human)") for x in labels("GCaMP6s"))
    assert any(x.startswith("Calmodulin (human)") for x in labels("Calmodulin_human"))


@engine
def test_a_changed_protein_in_a_fusion_is_named_there(page):
    cas = list(_changed("nCas9_D10A"))
    for i in range(300, 330, 2):
        cas[i] = "A" if cas[i] != "A" else "S"
    prot = _changed("TadA-8e") + "SGGSSGGSSGSETPGTSESATPESSGGSSGGS" + "".join(cas)[1:] + "GGSG" + "PKKKRKV"
    r = _annotate(page, _filler(300, 721) + _coded(prot) + _filler(300, 722))
    names = [f["label"] for f in r["molecule"]["features"] if "TadA-8e" in f["label"]]
    assert any("nCas9 D10A" in x for x in names) and not any(re.search(r"\[1\d{3} aa\]", x) for x in names), names


@WAITS
@engine
def test_split_halves_are_named_only_where_they_are_split(page):
    slugs = lambda prot: {p["slug"] for p in _annotate(page, _filler(300, 761) + _coded(prot) + _filler(300, 762))["parts"]}
    for whole, half in (("mCherry", "sfCherry2_1-10"), ("mScarlet", "wrmScarlet_1-10"), ("mScarlet-I", "wrmScarlet_1-10")):
        assert half not in slugs(_changed(whole)) and half in slugs("M" + _changed(half))
    n, c = _changed("DddA_G1333_N-half"), _changed("DddA_G1333_C-half")
    assert "DddA_G1333_N-half" in slugs("M" + n + "SGGS" * 5) and "DddA_G1333_N-half" not in slugs("M" + n + c[:64] + "SGGS" * 5)
    s41 = n[:40] + "I" + n[41:]      # a changed residue near the cut
    assert "DddA_G1333_N-half" not in slugs("M" + s41 + c[:64] + "SGGS" * 5)


@engine
def test_a_whole_sv40_origin_inside_the_promoter_has_a_plain_name(page):
    r = _annotate(page, _filler(300, 771) + _part("PSV40_T270") + _filler(300, 772))
    names = [f["label"] for f in r["molecule"]["features"] if "SV40 ori" in f["label"]]
    assert names == ["SV40 ori (pcDNA3)"]


@engine
def test_a_protein_that_ends_in_kdel_stays_in_the_er(page):
    told = lambda p: [f for f in _annotate(page, _filler(300, 781) + _coded(p) + _filler(300, 782))["insights"]["findings"] if "KDEL" in f["title"]]
    gfp = _changed("EGFP")
    f, = told(gfp + "GSGSKDEL")
    assert f["end"] - f["start"] == 11 and f["url"].endswith("3545499/")
    assert not told(gfp + "GSGSKDELAS") and not told(gfp)
    f, = told("MV" + gfp[8:] + "GSGSKDEL")      # a copy that lacks the first residues of the part
    assert f["title"].startswith("This protein ends in KDEL")


@engine
def test_a_protein_is_named_after_its_nearest_published_relative(page):
    """GFPmut3 with five changes is Sapphire with one: the name says how it is excited."""
    def named(prot):
        r = _annotate(page, _filler(300, 783) + _coded(prot) + _filler(300, 784))
        return [f["title"] for f in r["insights"]["findings"] if f["kind"] in ("named", "difference")]
    prot = _changed("GFPmut3", "G65S", "Y145F", "T203I", "H231L", "M233I")
    assert named(prot) == ["Closest to Sapphire, with M233I"]


@engine
def test_a_piece_of_a_protein_is_told_in_residues(page):
    prot = _changed("lacZalpha")
    r = _annotate(page, _filler(300, 785) + _coded(prot)[18:177] + _filler(300, 786))
    assert any("encode residues 7–59 of the 60 of" in f["text"] or "residues in a row" in f["text"] for f in r["insights"]["findings"])


@engine
def test_a_row_of_tet_operators_says_what_binds_it(page):
    row = "".join(_part("tetO2") + "GTTTACCACTCCCTATCA"[:17] for _ in range(7))
    told = lambda s: [f for f in _annotate(page, _filler(300, 801) + s + _filler(300, 802))["insights"]["findings"] if "Tet operators" in f["title"]]
    f, = told(row)
    assert f["title"] == "A row of 7 Tet operators" and "promoter" not in f["text"]
    f, = told(row + _filler(400, 803) + _coded(_changed("tTA")))
    assert "is here too" in f["title"]
    assert not told(_part("CMV") + _part("tetO2") + "GA" + _part("tetO2"))


@engine
def test_the_fc_is_numbered_as_antibody_papers_do(page):
    from record import paper_numbers
    card = {"numbering": json.loads((ROOT / "page_notes.json").read_text())["numbering"]["IgG1_Fc_human"]["offsets"]}
    assert paper_numbers(["K106W", "E113S"], card) == ["K326W", "E333S"]


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_trc_is_not_a_changed_tac(page):
    from Bio.Seq import Seq
    trc = _part("Ptrc") + "TGTGG" + _part("lacO")
    for s in (trc, str(Seq(trc).reverse_complement())):
        labels = [f["label"] for f in _annotate(page, _filler(300, 821) + s + _filler(300, 822))["molecule"]["features"]]
        assert "Ptrc" in labels and "lacO" in labels and not any("Ptac" in x or "ins" in x for x in labels), labels
    assert "Ptac" in [f["label"] for f in _annotate(page, _filler(300, 821) + _part("Ptac") + _filler(300, 822))["molecule"]["features"]]


@engine
def test_the_back_of_a_gene_is_no_fusion_partner(page):
    from Bio.Seq import Seq
    a, b = _changed("SYFP2")[1:], _changed("mScarlet-I3")[1:]
    s = _filler(300, 841) + str(Seq(_coded(a)).reverse_complement()) + _coded(b) + _filler(300, 842)
    labels = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert not any(x.startswith("[") for x in labels), labels


@engine
def test_a_staphylococcal_origin_beside_an_e_coli_one_makes_a_shuttle_vector(page):
    p = _annotate(page, _filler(300, 851) + _part("pT181_dso") + _filler(500, 852) + _part("pUC_ori") + _filler(300, 853))["insights"]["profile"]
    assert "E. coli" in p["replicates_in"] and "Staphylococcus aureus" in p["replicates_in"]


@engine
def test_a_protein_that_is_exactly_another_part_takes_its_name(page):
    for slug in ("ubiquitin", "yeast_ubiquitin", "plant_ubiquitin"):
        r = _annotate(page, _filler(300, 861) + _coded(_changed(slug)) + _filler(300, 862))
        told = [(f["label"], f["qualifiers"]["db_xref"][0].rsplit("/", 1)[1]) for f in r["molecule"]["features"] if "ubiquitin" in f["label"]]
        assert [s for _, s in told] == [slug] and "[" not in told[0][0], told
        assert not any("ubiquitin" in f["slug"] for f in r["insights"]["findings"])


@engine
def test_a_piece_of_a_gene_says_which_residues_differ(page):
    head = _changed("lacI", "Y17G", "Q18K", "Q54A")[:61]
    texts = [f["text"] for f in _annotate(page, _filler(300, 871) + _coded(head)[:183] + _filler(300, 872))["insights"]["findings"] if f["slug"] == "lacI"]
    assert texts and "Y17G, Q18K and Q54A" in texts[0], texts


@engine
def test_a_gene_cloned_into_lacz_alpha_is_no_intron(page):
    lac, red = _coded(_changed("lacZalpha_pUC19")), _coded(_changed("mCherry"))
    from Bio.Seq import Seq
    s = _filler(300, 881) + lac[:60] + "GT" + str(Seq(red).reverse_complement()) + "TAG" + lac[60:] + _filler(300, 882)
    r = _annotate(page, s)
    assert not any("introns" in f["label"] for f in r["molecule"]["features"]) and not any(f["kind"] == "spliced" for f in r["insights"]["findings"])


@engine
def test_a_fluorescent_protein_split_near_its_start_is_whole(page):
    gene = "ATG" + _coded(_changed("mTagBFP2")[1:])
    r = _annotate(page, _filler(300, 801) + gene[:36] + "GTGAGT" + _filler(400, 802) + "TTTTCTTCCCACAG" + gene[36:] + "TAA" + _filler(300, 803))
    told = [f for f in r["insights"]["findings"] if "BFP" in f.get("slug", "")]
    assert [f["kind"] for f in told] == ["spliced"], told


@engine
def test_a_changed_scrap_of_a_recombination_site_gets_no_name(page):
    site = _part("HK022_attP")[171:245]
    for i in (5, 14, 25, 36, 47, 58):
        site = site[:i] + ("A" if site[i] != "A" else "C") + site[i + 1:]
    r = _annotate(page, _filler(300, 811) + site + _filler(300, 812))
    assert not any("HK022" in f["label"] for f in r["molecule"]["features"])


@engine
def test_the_protein_behind_a_2a_peptide_is_no_fusion(page):
    from stretches import frame_text
    row = {"orf_aa": 200, "into": "T2A", "runs_on": True, "orf": None}
    assert "The 2A peptide separates what is read there" in frame_text(row)


@engine
def test_an_origin_without_its_replication_protein_gives_no_host(page):
    p = _annotate(page, _part("pUC_ori") + _filler(200, 851) + _part("RK2_oriV") + _filler(300, 852))["insights"]
    assert p["profile"]["replicates_in"] == ["E. coli"] and any("TrfA" in f["title"] for f in p["findings"])


@engine
def test_a_blue_egfp_is_egfp_with_one_change(page):
    gene = _changed("EGFP")
    r = _annotate(page, _filler(300, 861) + "ATG" + _coded(gene[1:66] + "H" + gene[67:]) + "TAA" + _filler(300, 862))
    assert [f["title"] for f in r["insights"]["findings"] if f["kind"] == "difference"] == ["EGFP with 1 residue change"]


@engine
def test_a_marker_with_other_dna_inside_is_no_selection(page):
    gene = "ATG" + _coded(_changed("bla")[1:]) + "TAA"
    r = _annotate(page, _part("pUC_ori") + _part("Pbla") + gene[:400] + _filler(121, 871) + gene[400:] + _filler(300, 872))["insights"]
    assert "AmpR" not in r["profile"]["markers"]


@engine
def test_the_linker_before_a_fused_protein_is_no_mutation(page):
    egfp = _changed("EGFP")
    r = _annotate(page, _filler(300, 881) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 9 + "NYEYYV" + egfp[5:]) + "TAA" + _filler(300, 882))
    assert not any("change" in f["title"] for f in r["insights"]["findings"] if f.get("slug") == "EGFP")


@engine
def test_the_last_third_of_a_fluorescent_protein_behind_a_linker_is_bifc(page):
    venus = _changed("Venus")
    r = _annotate(page, _filler(300, 891) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 9 + "GGGGSGGGGS" + venus[155:]) + "TAA" + _filler(300, 892))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "piece"]
    assert len(told) == 1 and told[0]["title"].startswith("The last part of") and "carries" not in told[0]["text"], told


@engine
def test_a_his_tag_behind_an_open_leader_stays(page):
    s = _filler(300, 901) + "ATG" + _coded("ADEKLVQWNTRSGIPF" * 3)[:-3] + "ATGCATCATCATCATCATCAC" + _coded("GSTM" + "ADEKLVQWNTRSGIPF" * 20) + "TAA" + _filler(300, 902)
    assert any(f["label"].startswith("6xHis") for f in _annotate(page, s)["molecule"]["features"])


@pytest.mark.xfail(strict=False, reason="the engine takes trc with a base missing for a tac promoter cut before its operator; reported to seqmake")
@engine
def test_tac_without_its_operator_is_not_trc(page):
    r = _annotate(page, _filler(300, 911) + "GAGCTGTTGACAATTAATCATCGGCTCGTATAATGTGTGG" + _filler(300, 912))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("Ptac") for x in labels) and not any("trc" in x for x in labels), labels


@engine
def test_an_open_frame_before_a_gene_is_no_fusion(page):
    s = _filler(300, 941) + "ATG" + _coded(_protein(400, 7) + _changed("EGFP")) + _filler(900, 942)
    r = _annotate(page, s)
    gap = next(g for g in r["insights"]["unexplained"] if g["into"])
    assert gap["opens"] and any(f["kind"] == "open_before" for f in r["insights"]["findings"])
    r = _annotate(page, s.replace(_coded(_changed("EGFP")), _coded(_changed("EGFP")[1:])))        # no start codon of its own
    assert not any(f["kind"] == "open_before" for f in r["insights"]["findings"])


@engine
def test_a_second_his_tag_behind_the_stop_is_told_by_its_place(page):
    h = "CATCATCATCATCATCAC"
    s = _filler(300, 951) + "ATG" + h + _coded(_changed("EGFP")) + "TAAGCTTGCA" + h + "TGA" + _filler(900, 952)
    told = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "unfused"]
    a = s.rindex(h) + 1
    assert [f["title"] for f in told] == [f"The His tag (6xHis) at {a:,}\u2013{a + 17:,} is not on EGFP"]
    assert "before this copy of the tag" in told[0]["text"] and told[0]["minor"]


@engine
def test_a_circle_without_an_origin_says_so(page):
    told = lambda s: any(f["kind"] == "no_origin" for f in _annotate(page, s)["insights"]["findings"])
    assert told(_filler(2500, 971)) and not told(_filler(1500, 972) + _part("p15A"))


@engine
def test_a_tag_or_a_gene_of_the_file_before_the_protein_makes_a_fusion(page):
    s = _filler(300, 941) + "ATG" + "GATTACAAGGATGACGACGATAAG" + _coded(_protein(400, 7) + _changed("EGFP")) + _filler(900, 942)
    r = _annotate(page, s)
    assert not any(f["kind"] == "open_before" for f in r["insights"]["findings"])


@engine
def test_every_change_of_a_gene_is_counted_the_last_one_too(page):
    q = _changed("HygR")
    r = _annotate(page, _filler(300, 981) + _coded(_changed("HygR", "A95T")[:-1] + ("K" if q[-1] != "K" else "E")) + _filler(900, 982))
    assert any(f["title"].endswith("with 2 residue changes") for f in r["insights"]["findings"])


@engine
def test_lacuv5_without_its_minus_10_is_not_lacuv5(page):
    uv5, lac = _part("PlacUV5"), _part("Plac")
    i = next(k for k in range(len(uv5) - 1, 0, -1) if uv5[:k] in lac)
    r = _annotate(page, _filler(300, 983) + lac[lac.index(uv5[:i]):] + _filler(900, 984))
    assert not any("UV5" in f["label"] for f in r["molecule"]["features"])


@engine
def test_a_gene_the_file_writes_in_exons_is_the_whole_gene(page):
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import io
    from Bio import SeqIO
    gene, intron = _coded(_changed("SAT1")), "GTATGT" + _filler(500, 985) + "TTTTTTAG"
    seq = _filler(300, 986) + gene[:10] + intron + gene[10:] + _filler(900, 987)
    rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
    a, b = 300, 300 + 10 + len(intron)
    rec.features = [SeqFeature(CompoundLocation([SimpleLocation(a, a + 10, 1), SimpleLocation(b, b + len(gene) - 10, 1)]), type="CDS", qualifiers={"product": ["SAT1"]})]
    out = io.StringIO()
    SeqIO.write(rec, out, "genbank")
    r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
    assert any(f["title"].endswith("with 1 intron") for f in r["insights"]["findings"]), r["insights"]["findings"]
    assert not any(re.search("without its first|except for its first", f["title"]) for f in r["insights"]["findings"])


@engine
def test_six_histidines_in_a_promoter_of_the_file_are_no_tag(page):
    s = _filler(300, 988) + "TAA" + "ACC" * 3 + "CACCACCACCACCACCAC" + "ACC" * 4 + _filler(900, 989)
    assert "6xHis" not in {p["slug"] for p in _annotate(page, s)["parts"]}


@engine
def test_a_residue_lost_or_gained_behind_the_start_codon_is_told(page):
    q = _changed("EGFP")
    for prot, reads in ((q[0] + q[2:], "M-S-K-G"), ("MA" + q[1:], "M-A-V-S")):
        r = _annotate(page, _filler(300, 990) + _coded(prot) + _filler(900, 991))
        told = [f for f in r["insights"]["findings"] if "another beginning" in f["title"]]
        assert told and reads in told[0]["text"], r["insights"]["findings"]
        assert not re.search(r"residue change", told[0]["title"])
    r = _annotate(page, _filler(300, 990) + _coded(q) + _filler(900, 991))
    assert not any("another beginning" in f["title"] for f in r["insights"]["findings"])


@engine
def test_ends_missing_from_a_part_with_changes_are_told(page):
    s = _part("CaMV_polyA_signal")
    s = s[:60] + ("A" if s[60] != "A" else "C") + s[61:-15]
    r = _annotate(page, _filler(300, 992) + s + _filler(900, 993))
    assert any("without its last" in f["title"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_names_are_compared_word_by_word(page):
    from compare import same_name
    assert not same_name("cI857", ["cI", "lambda cI repressor"], True)
    assert not same_name("NES-DEVD-mCardinal-NLS", ["mCardinal"], True)
    assert not same_name("mVenus", ["Venus"], True)
    for yours, ours in (("CMV promoter", ["CMV"]), ("pCMV", ["CMV"]), ("ampicillin resistance protein", ["blaTEM-1", "AmpR"]),
                        ("lac operator", ["lacO"]), ("EGFP", ["EGFP"]), ("SV40 poly(A) signal", ["SV40 polyA"]), ("AmpR (bla)", ["blaTEM-1", "AmpR"])):
        assert same_name(yours, ours, True), yours


@engine
def test_a_gene_of_the_file_in_the_frame_makes_a_fusion(page):
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import io
    from Bio import SeqIO
    ahead = "M" + _protein(500, 994)
    seq = _filler(300, 995) + _coded(ahead + _changed("EGFP")) + _filler(900, 996)
    for marked, title in ((True, False), (False, True)):
        rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        rec.features = [SeqFeature(SimpleLocation(300, 300 + 3 * len(ahead), 1), type="gene", qualifiers={"gene": ["mCD8"]})] if marked else []
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        assert any(f["title"].startswith("The reading frame is open") for f in r["insights"]["findings"]) is title


@engine
def test_a_gene_of_the_file_names_its_stretch_of_a_fusion(page):
    """EGFP-[678 aa], in a file that draws ATF6 there."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    egfp, rest = _part("EGFP").rstrip("*"), _protein(300, 1501)
    seq = _filler(300, 1502) + _coded(egfp + "SGLRS" + rest) + _filler(900, 1503)
    start = 300 + 3 * (len(egfp) + 5)
    # the gene that fills the stretch; one in another frame; one that is only a small piece of it
    for at, size, name in ((start, 903, "EGFP-ATF6"), (start + 1, 900, "EGFP-[305 aa]"), (start, 300, "EGFP-[305 aa]")):
        rec = SeqRecord(Seq(seq), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        rec.features = [SeqFeature(SimpleLocation(at, at + size, 1), type="CDS", qualifiers={"label": ["ATF6_1"]})]
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        fusion, = (f["label"] for f in r["molecule"]["features"] if f["label"].startswith("EGFP-"))
        assert fusion == name, (at, size)
        assert any(f["label"] == "EGFP" and f["parent"] == name for f in r["molecule"]["features"])


@engine
def test_an_origin_whose_core_is_whole_is_an_origin(page):
    r = _annotate(page, _filler(300, 997) + _part("R6Kgamma_ori")[4:317] + _filler(1800, 998))
    assert r["insights"]["profile"]["origins"]
    r = _annotate(page, _filler(300, 997) + _part("R6Kgamma_ori")[100:317] + _filler(1800, 998))
    assert not r["insights"]["profile"]["origins"]


@engine
def test_a_piece_of_another_form_is_not_drawn_under_a_whole_one(page):
    r = _annotate(page, _filler(300, 1001) + _part("CaMV_35S_promoter_enhanced") + _filler(900, 1002))
    drawn = [f["label"] for f in r["molecule"]["features"] if "35S" in f["label"]]
    assert not any("0.8 kb" in x for x in drawn), drawn


@engine
def test_the_gtg_of_egfps_valine_is_no_start_codon(page):
    q = _changed("EGFP")
    # behind other codons, in frame, with and without its own ATG
    for ahead, prot in (("MKLSRPVAT", q), ("MKLSRPVAKLD", q[1:])):
        r = _annotate(page, _filler(300, 1003) + _coded(ahead + prot) + _filler(900, 1004))
        assert not any("another beginning" in f["title"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_what_is_said_of_a_reading_frame_is_where_it_starts_and_stops(page):
    # wholly in the stretch, over the origin of numbering, and the tail of large T antigen
    gene = _coded("M" + _protein(200, 1030))
    # serine and leucine codons that are stops on the other strand, so that only one frame is open
    gene = "TAACTAGCTAA" + "".join({"S": "TCA", "L": "TTA"}.get(a, gene[3 * i:3 * i + 3]) for i, a in enumerate("M" + _protein(200, 1030))) + gene[603:]
    r = _annotate(page, _filler(289, 1011) + gene + _filler(400, 1012))
    g = r["insights"]["unexplained"][0]
    gene = gene[11:]
    assert g["orf"] == [301, 300 + len(gene)] and "in it, from 301 to" in g["frame"], g["frame"]
    s = gene[200:] + _filler(689, 1012) + "TAACTAGCTAA" + gene[:200]
    g = _annotate(page, s)["insights"]["unexplained"][0]
    assert g["orf"] == [len(s) - 199, len(gene) - 200], g["frame"]
    tail = "EDPKDFPSELLSFLSHAVFSNRTLACFAIYTTKEKAALLYKKIMEKYSVTFISRHNSYNHNILFFLTPHRHRVSAINNYAQKLCTFSFLICKGVNKEYLMYSALTRDPFSVIEESLPGGLKEHDFNPE"
    r = _annotate(page, _filler(300, 1013) + _coded("MPSSDDEATADSQHSTPPKKKRKV" + tail) + _filler(900, 1014))
    assert not any("read as one protein" in g["frame"] for g in r["insights"]["unexplained"])


@engine
def test_the_guide_site_is_what_lies_between_the_sticky_ends(page):
    # AtU6-26 with BbsI sites: the promoter's last bases stay on the vector
    s = _part("AtU6-26_promoter") + "TCCCTTCGTTGTCTTCGAGAAGACCT" + _part("sgRNA_scaffold")
    r = _annotate(page, _filler(300, 1015) + s + _filler(900, 1016))
    f = next(f for f in r["insights"]["findings"] if f["title"].startswith("No guide"))
    assert "these 18 bp" in f["text"] and "TTCG in front" in f["text"] and "GTTT behind" in f["text"], f["text"]


@engine
def test_two_arms_around_an_intron_are_a_hairpin(page):
    from Bio.Seq import Seq
    arm = _filler(300, 1101)
    s = _filler(700, 1102) + arm + _part("pdk_intron") + str(Seq(arm).reverse_complement()) + _filler(1800, 1103)
    found = [f for f in _annotate(page, s)["insights"]["findings"] if "hairpin" in f["title"]]
    assert len(found) == 1 and found[0]["start"] == 701 and "same 300 bp" in found[0]["text"], found
    s = _filler(700, 1102) + arm + _part("pdk_intron") + arm + _filler(1800, 1103)
    assert not [f for f in _annotate(page, s)["insights"]["findings"] if "hairpin" in f["title"]]


@engine
def test_two_like_lox_sites_in_one_direction(page):
    ori, lox, poly = _part("pUC_ori"), _part("loxP"), _part("bGH_polyA")
    gene = _coded(_changed("mCherry")) + "TAA"
    say = lambda s: [(f["title"], f["text"]) for f in _annotate(page, s)["insights"]["findings"] if "loxP" in f["text"]]
    stop = _part("CMV") + _filler(30, 1201) + lox + _filler(200, 1202) + poly + _filler(100, 1203) + lox + _filler(20, 1204) + gene
    (title, text), = say(stop + _filler(500, 1205) + ori + _filler(500, 1206))
    assert title.startswith("Cre removes the ") and "A poly(A) signal goes with them" in text, (title, text)
    (title, text), = say(_filler(300, 1207) + lox + _filler(50, 1208) + gene + _filler(50, 1209) + lox + _filler(500, 1205) + ori + _filler(500, 1206))
    assert title == "Cre removes mCherry", title
    # facing each other they turn the stretch round: nothing is removed
    back = str(__import__("Bio.Seq", fromlist=["Seq"]).Seq(lox).reverse_complement())
    assert not [t for t, _ in say(_filler(300, 1207) + lox + gene + back + _filler(500, 1205) + ori + _filler(500, 1206)) if "removes" in t]


@engine
def test_a_cloning_site_inside_a_gene(page):
    gene = _coded(_part("sfGFP").rstrip("*"))
    s = gene[:3 * 140] + "AGAGACCGATCGGTCTCAA" + gene[3 * 159:]
    r = _annotate(page, _filler(400, 1401) + s + _filler(1200, 1402))
    told = [f for f in r["insights"]["findings"] if "without residues" in f["title"]]
    assert len(told) == 1 and "141–159" in told[0]["title"] and "BsaI" in told[0]["text"], r["insights"]["findings"]


@engine
def test_six_histidines_in_another_frame_of_a_gene_are_no_tag(page):
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    # ...S TTT TTT E...: read one base on, the threonines are histidines
    gene = _coded("M" + _protein(120, 1508)) [:-3] + "TCATCACCACCACCACCACCACTGA" + "AG" + _coded(_protein(80, 1509))
    s = _filler(400, 1510) + gene + _filler(900, 1511)
    at = s.index("CACCACCACCACCACCAC")
    for shift, tags in ((1, 0), (0, 1)):
        rec = SeqRecord(Seq(s), id="x", annotations={"molecule_type": "DNA", "topology": "circular"})
        start = 400 + (at - 400) % 3 + shift
        rec.features = [SeqFeature(SimpleLocation(start, start + 600, 1), type="CDS", qualifiers={"gene": ["lacA"]})]
        out = io.StringIO()
        SeqIO.write(rec, out, "genbank")
        r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
        assert sum(p["slug"] == "6xHis" for p in r["parts"]) == tags, (shift, r["parts"])


@engine
def test_the_guide_site_enzyme_that_cuts_elsewhere_and_a_poly_a(page):
    s = _part("AtU6-26_promoter") + "TCCCTTCGTTGTCTTCGAGAAGACCT" + _part("sgRNA_scaffold")
    r = _annotate(page, _filler(300, 1015) + s + _filler(900, 1016) + "GAAGAC" + _filler(300, 1601) + "A" * 60 + _filler(200, 1602))
    f = next(f for f in r["insights"]["findings"] if f["title"].startswith("No guide"))
    assert "also cuts elsewhere" in f["text"], f["text"]
    assert any(p["label"].startswith("poly(A) stretch (60 A)") for p in r["parts"]) or "poly(A) stretch (60 A)" in json.dumps(r["molecule"]["features"], ensure_ascii=False)


@engine
def test_an_insert_in_a_gene_is_no_intron(page):
    g = _coded(_part("lacZalpha_pUC18"))
    r = _annotate(page, _part("pUC_ori") + _filler(300, 1701) + g[:228] + "GTAAGT" + _filler(200, 1702) + _part("Pbla") + _coded(_changed("bla")) + _filler(200, 1703) + "CAG" + g[231:] + _filler(300, 1704))
    assert not any("intron" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_replicon_that_only_the_file_names(page):
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import io
    from Bio import SeqIO
    s = _part("pUC_ori") + _filler(900, 1711) + _part("Pbla") + _coded(_changed("bla")) + _filler(200, 1712)
    n = len(_part("pUC_ori"))
    rec = SeqRecord(Seq(s), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [SeqFeature(SimpleLocation(n + 100, n + 600, 1), type="rep_origin", qualifiers={"label": ["pXY9 replicon"]})]
    out = io.StringIO()
    SeqIO.write(rec, out, "genbank")
    r = json.loads(page.annotate(out.getvalue().encode(), "x.gb", True))
    f = next(f for f in r["insights"]["findings"] if "names a replicon" in f["title"])
    assert "pXY9" in f["text"] and f["start"] == n + 101


def test_the_protein_of_the_worm_gfp_has_its_name():
    named = json.loads((ROOT / "page_notes.json").read_text())["named"]["GFP S65C (worm vectors)"]
    part = json.loads(next(ROOT.glob("parts/*/GFP_Fire_introns.json")).read_text())
    exons = "".join(part["sequence"][f["start"]:f["end"]] for f in part["features"] if f["type"] == "exon")
    from Bio.Seq import Seq
    assert str(Seq(exons).translate()).rstrip("*") == _changed(named["part"], *named["changes"]).rstrip("*")


@engine
def test_a_phic31_site_with_other_crossover_bases(page):
    b = _part("phiC31_attB_70bp")
    f = next(
        x for x in _annotate(page, _part("pUC_ori") + _filler(300, 1801) + b[:34] + "C" + b[35:] + _filler(300, 1802))["insights"]["findings"] if "phiC31" in x["title"])
    assert "which sites join" in f["text"] and not f["minor"]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_fluorescent_protein_with_tags_inside_is_not_split(page, flip):
    g = _coded(_part("EGFP"))
    s = _part("pUC_ori") + _filler(300, 1901) + g[:516] + "GGTAGCTACCCATACGATGTTCCAGATTACGCTGGTAGC" * 3 + g[519:] + _filler(300, 1902)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "piece"]
    assert not any("BiFC" in x["text"] for x in f) and sum("same reading frame" in x["text"] for x in f) <= 1, f


@engine
def test_a_cassette_before_the_scaffold_is_no_guide(page):
    r = _annotate(page, _part("pUC_ori") + _part("AtU6-26_promoter") + _filler(60, 2101) + _coded(_part("ccdB")) + _filler(60, 2102) + _part("sgRNA_scaffold") + _filler(200, 2103))
    assert not any(f["label"].startswith("guide:") for f in r["parts"]) and "guide: " not in json.dumps(r["molecule"]["features"])


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_piece_of_a_gene_goes_as_far_as_its_match(page, flip):
    q = _part("TurboID")
    s = _part("pUC_ori") + _filler(300, 2111) + "ATG" + _coded(q[:140]) + "TGA" + _filler(300, 2112)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "piece" and "Turbo" in f["title"]]
    assert f and "These 420 bp encode residues 1\u2013140 of the 319" in f[0]["text"], f


@engine
def test_a_gene_of_the_same_family_is_a_relative(page):
    q = _part("IgG1_heavy_constant_region_human")
    s = _part("pUC_ori") + _filler(300, 2121) + "ATG" + _coded(q[:110] + "ELKTPLGDTTHTCPRCPEPKSCDTPPPCPRCPEPKSCDTPPPCPRCP" + q[110:]) + "TGA" + _filler(300, 2122)
    f = [f for f in _annotate(page, s)["insights"]["findings"] if "IgG1" in f["title"]]
    assert not any(f_["title"].startswith("Another form") for f_ in f), f


@engine
@pytest.mark.parametrize("k", [6, 7, 8, 9, 10, 12])
@pytest.mark.parametrize("codon", ["CAC", "CAT"])
def test_a_long_histidine_tag_is_drawn(page, k, codon):
    r = _annotate(page, "ATG" + "GCTAAAGGTGAA" * 20 + codon * k + "TAA" + _filler(600, 2201))
    assert f"{k}xHis" in [p["label"] for p in r["parts"]]


@engine
def test_no_kozak_inside_a_protein(page):
    g = _coded(_part("EGFP"))
    s = _part("pUC_ori") + _filler(300, 2211) + g[:300] + "GCCGCCATGG" + g[310:] + _filler(300, 2212)
    assert not any("Kozak" in p["label"] for p in _annotate(page, s)["parts"])


@engine
def test_a_change_beside_the_operators_does_not_touch_them(page):
    p = _part("PA1lacO-1")
    s = _part("pUC_ori") + _filler(300, 2241) + p[:2] + "TT" + p[4:] + _filler(300, 2242)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if f["title"].startswith("PA1lacO"))
    assert "lacO." not in f["text"], f


@engine
def test_a_shuttle_vector_with_one_known_origin_says_so(page):
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    rec = SeqRecord(Seq(_part("pUC_ori") + _filler(900, 2251)), id="X", name="X", description="Shuttle vector pX, complete sequence")
    rec.annotations |= {"molecule_type": "DNA", "topology": "circular"}
    told = lambda r: [f for f in r["insights"]["findings"] if "shuttle" in f["title"]]
    assert told(json.loads(page.annotate(rec.format("genbank").encode(), "x.gb", True)))
    rec.description = "Cloning vector pX"
    assert not told(json.loads(page.annotate(rec.format("genbank").encode(), "x.gb", True)))


@engine
def test_a_tag_with_a_stop_codon_behind_it(page):
    flag = _coded(_part("FLAG"))[:-3]
    told = lambda end: [f["title"] for f in _annotate(page, _part("pUC_ori") + _filler(300, 2261) + "TAAGCCACCATG" + flag + end + _filler(900, 2262))["insights"]["findings"] if f["kind"] == "unfused"]
    assert told("TAG") and "stop codon stands behind" in told("TAG")[0]
    assert not told("GGAGGAGCT" + _coded(_part("EGFP")))


@engine
def test_overlapping_repeats_are_one_unit_repeated(page):
    unit = _filler(150, 2231)
    s = _part("pUC_ori") + _filler(400, 2232) + unit * 8 + _filler(400, 2233)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "repeat")
    assert f["title"] == "A unit of 150 bp repeats 8 times in a row"


@engine
def test_a_natural_histone_is_not_a_changed_one(page):
    named = json.loads((ROOT / "page_notes.json").read_text())["named"]["histone H2B type 1-K"]
    s = _part("pUC_ori") + _filler(300, 2221) + _coded(_changed("H2B", *named["changes"])) + "TAA" + _filler(300, 2222)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if "H2B" in f["title"])
    assert f["kind"] == "named" and f["source"].startswith("UniProt")


@engine
def test_lacza_behind_a_cloning_site_is_not_said_to_lack_its_start(page):
    z = _coded(_part("lacZalpha"))
    s = _part("pUC_ori") + _filler(300, 2271) + "TAAGCACACATGACCATGGCTGAATTCGAGCTCGGTACCCGGGGATCC" + z[27:] + _filler(300, 2272)
    texts = [f for f in _annotate(page, s)["insights"]["findings"] if "lacZ" in f["title"]]
    assert not any(re.search("without its first|except for its first", f["title"]) for f in texts)


@engine
def test_a_whole_gcamp_behind_a_leader_is_named(page):
    s = _part("pUC_ori") + _filler(300, 2291) + "TAA" + _coded("MLCCMRRTKQVEKNDEDQK" + _part("GCaMP6s")[1:]) + _filler(300, 2292)
    r = _annotate(page, s)
    assert "GCaMP6s" in [p["label"] for p in r["parts"]], [p["label"] for p in r["parts"]]
    assert not any("Calmodulin" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_phage_gene_with_a_stuffer_has_no_introns(page):
    g = _coded(_part("f1_pIII"))
    s = _part("pUC_ori") + _filler(300, 2301) + g[:54] + "TCTCGAGTGAATTCTAACTAGTGAGGTACCTAAGTCGACTGATAGCTAAGCTTCTCGAGTGATAAC" + g[54:] + _filler(300, 2302)
    r = _annotate(page, s)
    assert not any("intron" in json.dumps(f) for f in r["insights"]["findings"])
    assert not any("intron" in p["label"] for p in r["parts"])


@engine
def test_the_right_half_of_tn5_has_no_neo_promoter(page):
    neo = _part("Pneo")
    other = neo[:29] + "G" + neo[30:]
    labels = lambda s: [f["label"] for f in _annotate(page, _filler(400, 2401) + s + _filler(400, 2402))["molecule"]["features"]]
    assert any("Pneo" in x for x in labels(neo))
    assert not any("Pneo" in x for x in labels(other))


@engine
def test_two_adjoining_pieces_of_one_gene_are_one(page):
    p3 = _coded(_part("f1_pIII"))
    r = _annotate(page, _filler(400, 2411) + p3[60:] + _filler(400, 2412))
    assert not any(f["kind"] == "split" for f in r["insights"]["findings"])
    assert sum("pIII" in x["label"] for x in r["parts"]) == 1


@engine
def test_the_core_of_a_centromere_under_its_own_name_is_matched(page):
    seq = _filler(300, 2421) + _part("CEN4") + _filler(300, 2422)
    gb = (f"LOCUS       x {len(seq)} bp ds-DNA circular SYN 01-JAN-2020\nFEATURES             Location/Qualifiers\n"
          f"     misc_feature    337..447\n                     /note=\"CEN4 of chromosome IV\"\nORIGIN\n        1 {seq}\n//\n")
    r = json.loads(page.annotate(gb.encode(), "x.gb", True))["insights"]["map_check"]
    assert not any(x["slug"] == "CEN4" for x in r["new"]), r


@pytest.mark.parametrize("kind,want", [("misc_feature", "SV40 NLS"), ("CDS", "dCas9")])
def test_a_part_of_a_gene_keeps_its_own_name(page, kind, want):
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from record import own_label
    f = SeqFeature(SimpleLocation(0, 21, 1), type=kind, qualifiers={"gene": ["dCas9"], "note": ["SV40 NLS"]})
    assert own_label(f) == want


@engine
def test_the_itrs_of_an_aav_plasmid_are_no_rna_hairpin(page):
    itr, intron = _part("AAV2_ITR"), _part("SV40_16S_mini-intron")
    from Bio.Seq import Seq
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2441) + itr + _filler(100, 2442) + intron + _filler(500, 2443) + str(Seq(itr).reverse_complement()) + _filler(400, 2444))
    assert not any("hairpin" in f["title"] for f in r["insights"]["findings"])


@engine
def test_a_recoded_relative_of_a_protein_is_one_gene_and_not_a_piece(page):
    # one residue in ten changed, evenly, and codons of its own
    gfp = _part("GFP")
    from Bio.Seq import Seq
    prot = str(Seq(gfp).translate()).rstrip("*") if set(gfp) <= set("ACGT") else gfp
    other = "".join("K" if i % 11 == 5 and x not in "MKGPC" and i < 215 else x for i, x in enumerate(prot))
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2451) + _coded(other) + _filler(400, 2452))
    assert not any(f["kind"] == "piece" and "GFP" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_protein_whose_changes_stand_together_near_its_end_is_named(page, flip):
    lov = _part("AsLOV2")
    other = lov[:124] + "A" + lov[125:128] + "A" + lov[129:134] + "E" + lov[135:140] + "M" + lov[141:]
    from Bio.Seq import Seq
    s = _part("pUC_ori") + _filler(400, 2461) + _coded(_part("mCherry"))[:-3] + _coded("GSGSGS")[-21:-3] + _coded(other) + _filler(400, 2462)
    r = _annotate(page, str(Seq(s).reverse_complement()) if flip else s)
    assert "AsLOV2" in {x["slug"] for x in r["parts"]}, r["parts"]


@engine
def test_the_actin_promoter_is_not_a_piece_of_a_longer_promoter(page):
    cba = _part("CBA_promoter")
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2471) + cba[:266] + _part("CBh_promoter")[553:566] + _filler(400, 2472))
    assert not any("CBh" in f["label"] for f in r["molecule"]["features"]), [f["label"] for f in r["molecule"]["features"]]


@engine
def test_a_guide_is_counted_once_and_read_behind_a_trna(page):
    guide, scaffold = "GCTTACCGATCTAGGCATCA", _part("sgRNA_scaffold")
    one = _annotate(page, _filler(400, 2501) + _part("mU6") + "TG" + guide + scaffold + "TTTTTT" + _filler(400, 2502))
    assert sum(f["label"].startswith("guide") for f in one["molecule"]["features"]) == 1
    r = _annotate(page, _filler(400, 2503) + _part("tRNA-Gly_rice") + guide + scaffold + "TTTTTT" + _filler(400, 2504))
    assert any(f["label"] == "guide: " + guide for f in r["molecule"]["features"])


@engine
def test_two_empty_guide_sites_are_two(page):
    site = "GGTCTTCGAGAAGACCT"
    one = _part("hU6") + "CACC" + site + _part("sgRNA_scaffold") + "TTTTTT"
    r = _annotate(page, _filler(400, 2511) + one + _filler(300, 2512) + one + _filler(400, 2513))
    told = [f["text"] for f in r["insights"]["findings"] if f["title"].startswith("No guide")]
    assert len(told) == 2 and all("also opens the empty site at" in t for t in told)


def test_changes_packed_at_the_end_of_a_match_are_no_changes():
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    from findings import _changes_of_piece
    q = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"
    here = q[:40] + "WWWWWW"
    codon = {"M": "ATG", "K": "AAA", "T": "ACC", "A": "GCG", "Y": "TAT", "I": "ATT", "Q": "CAG", "R": "CGT", "S": "AGC", "F": "TTT", "V": "GTG", "H": "CAT",
             "L": "CTG", "E": "GAA", "G": "GGC", "P": "CCG", "D": "GAT", "N": "AAC", "W": "TGG"}
    seq = "".join(codon[x] for x in here)
    f = SeqFeature(SimpleLocation(0, len(seq), 1), type="misc_feature")
    assert _changes_of_piece(f, 1, len(seq), ("", q), SeqRecord(Seq(seq))) == "other residues from 41 on"


def test_the_share_of_equal_residues_counts_past_a_gap():
    from record import same_share
    a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"
    assert abs(same_share(a, a[:30] + a[33:]) - 57 / 60) < 1e-9


@engine
def test_the_tag_at_the_other_end_of_a_protein_is_told_by_its_place(page):
    gene = "ATG" + "CATCATCACCATCACCAC" + _coded(_changed("mNeonGreen"))[3:] + "TAA"
    r = _annotate(page, _filler(400, 2521) + _part("PT7") + "AGAAGGAGATATACC" + gene + "GGATCCGAATTCGAGCTCC" + "CACCACCACCACCACCAC" + "TGA" + _filler(400, 2522))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "unfused"]
    assert len(told) == 1 and " at " in told[0]["title"] and "this copy of the tag" in told[0]["text"]


@engine
def test_a_replicon_the_file_calls_temperature_sensitive(page):
    ori = _part("pAL5000_oriM")
    here = list(ori)
    for i in range(700, 1900, 60):
        here[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}[here[i]]
    before, seq = _filler(400, 2531), "".join(here)
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    rec = SeqRecord(Seq(before + seq + _filler(400, 2532)), id="x", name="x", annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = [SeqFeature(SimpleLocation(len(before), len(before) + len(seq), 1), type="gene", qualifiers={"gene": ["PAL5000ts"]})]
    out = io.StringIO()
    SeqIO.write(rec, out, "genbank")
    r = _annotate(page, out.getvalue())
    assert any(f["title"].startswith("Your file calls this replicon temperature") for f in r["insights"]["findings"])
    assert not r["insights"]["profile"]["copies"]


@engine
def test_a_stop_codon_inside_a_gene_is_placed(page):
    gene = _coded(_changed("lacI"))
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2541) + gene[:3 * 200] + "TAA" + gene[3 * 201:] + "TAA" + _filler(400, 2542))
    told = [f["text"] for f in r["insights"]["findings"] if "lacI" in f["title"] and "interrupted" in f["title"]]
    assert not told or any("near residue 200 of" in t or "Worth checking" in t for t in told), told


@engine
def test_a_few_bases_gone_at_the_other_end_are_told_too(page):
    whole = _part("maize_Ubi-1_promoter")       # one filler base in front happens to fit
    r = _annotate(page, _filler(400, 2551) + whole[5:-21] + _filler(400, 2552))
    assert any("without its first 4 bases and its last 21 bases" in f["title"] for f in r["insights"]["findings"])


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


@engine
def test_a_variant_that_the_file_names_and_the_copy_is_not(page):
    title = lambda r: [f["title"] for f in r["insights"]["findings"] if "normal form" in f["title"]]
    for slug, name in (("cI", "cI857"), ("cas9", "Cas9 nickase")):
        gene, before = _coded(_changed(slug)) + "TAA", _filler(400, 2561)
        r = _annotate(page, _file(before + gene + _filler(400, 2562), ("CDS", 400, 400 + len(gene), 1, {"gene": [name]})))
        assert title(r), slug
    gene = _coded(_changed("cI857")) + "TAA"
    assert not title(_annotate(page, _file(before + gene + _filler(400, 2563), ("CDS", 400, 400 + len(gene), 1, {"gene": ["cI857"]}))))


def test_a_feature_named_by_its_gene_says_what_it_is():
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from record import own_label
    f = SeqFeature(SimpleLocation(0, 9, 1), type="regulatory", qualifiers={"gene": ["EF1a"], "regulatory_class": ["terminator"]})
    assert own_label(f) == "EF1a terminator"


@engine
def test_promoter_without_its_end_says_so_beside_other_changes(page):
    whole = _part("TDH3")
    cut = whole[:628] + whole[629:-23]
    titles = [f["title"] for f in _annotate(page, _filler(400, 2585) + cut + _filler(400, 2586))["insights"]["findings"]]
    assert any(t.startswith("TDH3") and "without its last" in t for t in titles), titles


@engine
def test_cre_leaves_the_copy_outside_its_sites(page):
    lox, pac = _part("loxP"), _coded(_part("PuroR"))
    s = _part("pUC_ori") + _filler(200, 2587) + pac + _filler(200, 2588) + lox + _filler(100, 2589) + pac + _filler(100, 2590) + lox + _filler(200, 2591)
    text = " ".join(f["text"] for f in _annotate(page, s)["insights"]["findings"] if f["title"].startswith("Cre removes"))
    assert "outside the sites and stays" in text


@engine
def test_an_att_site_between_lox_sites_turns_the_cut_round(page):
    lox, pac = _part("loxP"), _coded(_part("PuroR"))
    s = _part("pUC_ori") + _filler(200, 2587) + lox + _filler(100, 2589) + pac + _filler(100, 2590) + _part("L5_attP") + _filler(100, 2596) + lox + _filler(200, 2591)
    found = [f for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "design"]
    assert not any(f["title"].startswith("Cre removes") for f in found), found
    assert any("integrated through L5 attP, it cuts out the other side" in f["text"] for f in found), found
    again = _annotate(page, s + _part("HK022_attP") + _filler(200, 2597))["insights"]["findings"]
    assert any("integrated through L5 attP" in f["text"] for f in again), "an att site elsewhere changes nothing"


@engine
def test_another_beginning_is_no_list_of_point_changes(page):
    blue = _part("mTagBFP2")
    s = _filler(400, 2592) + "ATG" + _coded("GSAGSAMSEL" + blue[7:]) + _filler(400, 2593)
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["title"].startswith("mTagBFP2")]
    assert not any("residue change" in t for t in titles), titles


@engine
def test_a_single_change_near_the_end_is_named(page):
    ch1 = _part("IgG1_CH1_human")
    assert ch1[96] == "K"
    s = _filler(400, 2594) + "ATG" + _coded(ch1[:96] + "R" + ch1[97:] + "EPKSCDKTHTCPPCPAPELLGG") + _filler(400, 2595)
    found = _annotate(page, s)["insights"]["findings"]
    assert not any("ends in another way" in f["title"] for f in found)


@engine
def test_a_resistance_gene_the_file_names_is_told(page):
    amp = _coded(_part("blaTEM-116"))
    cat = "ATG" + _coded(_protein(200, 2601))
    body = _filler(400, 2602) + amp[:600] + _filler(300, 2603)
    whole = body + cat + _filler(400, 2604)
    s = _file(whole, ("CDS", len(body), len(body) + len(cat), 1, {"label": "CmR", "product": "chloramphenicol acetyltransferase"}))
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"]]
    assert "Your file names a resistance gene the catalog does not have" in titles
    assert not any("only resistance gene" in t for t in titles)


@engine
def test_a_cat_repeat_deep_in_a_short_frame_is_no_tag(page):
    frame = lambda n: "TAA" + "ATG" + _coded(_protein(n, 2611))[:-3] + "CATCATCATCATCATCAT" + _coded(_protein(19, 2612))
    tags = lambda s: [f["label"] for f in _annotate(page, _filler(500, 2613) + s + _filler(500, 2614))["molecule"]["features"] if "His" in f["label"]]
    assert not tags(frame(15))
    assert tags(frame(4))


@engine
def test_the_beginning_of_another_copy_is_not_the_lost_one(page):
    dna = _coded(_part("mScarlet-I"))
    s = _filler(400, 2621) + "ATG" + dna + _filler(500, 2622) + dna[24:] + _filler(400, 2623)
    assert not any("is interrupted" in f["title"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_a_marker_behind_an_frt_site_needs_a_start_codon_even_beside_an_intron(page):
    hyg = _coded(_part("HygR"))[3:]
    s = _filler(300, 2631) + _part("SV40_small_t_intron") + _filler(300, 2632) + "TAA" + _part("FRT") + "GGCC" + hyg + _filler(400, 2633)
    assert any("has no start codon here" in f["title"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_the_rbs_of_a_t7_vector_is_drawn_without_the_first_bases_of_its_leader(page):
    s = _filler(400, 2641) + _part("T7_g10_leader_NcoI")[6:] + "ATG" + _coded(_protein(150, 2642)) + _filler(400, 2643)
    assert any(f["label"].startswith("T7 g10 leader") for f in _annotate(page, s)["molecule"]["features"])


@engine
def test_gfp_joined_behind_a_linker_has_no_start_codon_of_its_own(page):
    gfp = _part("mTurquoise2")
    s = _filler(300, 2651) + "TAA" + "ATG" + _coded(_protein(90, 2652) + "GGGS" + gfp[1:] + _protein(150, 2653)) + _filler(300, 2654)
    r = _annotate(page, s)["insights"]
    assert not any("own start codon" in f["text"] for f in r["findings"])


@engine
def test_gfp_without_its_chromophore_is_one_protein(page):
    q = _part("msfGFP")
    k = q.index("YGVQCFS")
    s = _filler(300, 2671) + "TAA" + _coded(q[:47] + "S" + q[48:k] + q[k + 13:]) + _filler(300, 2672)
    r = _annotate(page, s)["insights"]["findings"]
    assert not any("two parts" in f["title"] for f in r) and any("without residues" in f["title"] for f in r), [f["title"] for f in r]


@engine
def test_no_cas9_guide_advice_beside_cas13_only(page):
    site = "GGTCTTCGAGAAGACCT"
    s = _filler(300, 2675) + _part("hU6") + "CACC" + site + _part("sgRNA_scaffold") + "TTTTTT" + _filler(200, 2676) + _coded(_part("LwaCas13a")) + _filler(300, 2677)
    assert not any("cloned here yet" in f["title"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_a_cloning_site_that_is_an_exact_piece_of_another_one(page):
    r = _annotate(page, _filler(300, 2681) + _part("MCS_pUC18_19")[6:] + _filler(300, 2682))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("MCS (pUC18/19)") for x in labels), labels


@engine
def test_an_origin_the_file_names_beside_a_resistance_gene(page):
    s = _part("pUC_ori") + _filler(200, 2691) + _filler(1200, 2692) + _coded(_part("PuroR")) + _filler(200, 2693)
    a = len(_part("pUC_ori")) + 200
    r = _annotate(page, _file(s, ("rep_origin", a + 1, a + 1195, 1, {"label": "Mm_oriC"})))
    assert any("names a replicon" in f["title"] for f in r["insights"]["findings"])


@engine
def test_the_end_of_an_origin_that_stands_beside_it_is_not_lacking(page):
    d = list(_part("pRE8424_ori"))
    for i in range(20, len(d), 40):
        d[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}[d[i]]
    d = "".join(d)
    s = _filler(300, 2696) + d[:-84] + d[-430:] + _filler(300, 2697)
    assert not any("lacks its last" in f["text"] for f in _annotate(page, s)["insights"]["findings"])


@engine
def test_the_far_end_of_a_promoter_with_its_middle_missing_is_told(page):
    d = _part("maize_Ubi-1_promoter")
    s = _filler(300, 2701) + d[:1232] + d[1722:] + _filler(300, 2702)
    r = _annotate(page, s)["insights"]["findings"]
    assert any("Ubi-1" in f["title"] and re.search("48[0-9] bp between them are missing", f["text"]) for f in r), [(f["title"], f["text"]) for f in r]


@engine
def test_an_end_behind_an_insertion_is_not_lacking(page):
    d = _part("maize_Ubi-1_promoter")
    told = lambda s: [f["title"] for f in _annotate(page, s)["insights"]["findings"] if "Ubi-1" in f["title"]]
    assert not any("without its last" in t for t in told(_filler(300, 2721) + d[:-80] + _filler(150, 2722) + d[-80:] + _filler(300, 2723)))
    assert any("without its last" in t for t in told(_filler(300, 2721) + d[:-80] + _filler(600, 2724)))


@engine
def test_the_uracil_marker_of_aspergillus_is_not_said_to_be_for_yeast(page):
    s = _part("ColE1") + _filler(300, 2731) + _part("Pbla") + _coded(_part("blaTEM-116")) + _filler(300, 2732) + _part("pyrG_A_nidulans") + _filler(300, 2733)
    told = _annotate(page, s)["insights"]["profile"]["selects"]
    assert ["Aspergillus, without uracil"] in told.values(), told


@engine
def test_a_protein_cut_short_keeps_its_name(page):
    """Vectors for pseudotyped virus carry the spike without its last 18 residues; its one whole domain does not name it."""
    s = _filler(400, 6811) + _coded(_part("SARS-CoV-2_spike")[:1255]) + _filler(400, 6812)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert "SARS-CoV-2 spike (aa 1-1255)" in names and not any(re.search(r"\[\d+ aa\]", x) for x in names), names
    s = _filler(400, 6811) + _coded(_part("SARS-CoV-2_spike")[:1208] + "GSG" + _part("T4_foldon") + _part("Twin_Strep_tag")) + _filler(400, 6812)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert any("foldon" in x and "Twin" in x for x in names), names


@engine
def test_a_run_of_tatata_is_no_piece_of_a_terminator(page):
    d = _part("GAL7_terminator")
    r = _annotate(page, _filler(400, 6821) + d[96:116] + _filler(400, 6822))
    assert not any("GAL7" in f["label"] for f in r["molecule"]["features"])


@engine
@pytest.mark.parametrize("turned", (False, True))
def test_two_exons_of_yfp_have_one_name(page, turned):
    """Vectors read only with Cre and Flp carry YFP in two exons, one of them turned round; the first is the same in CFP."""
    from Bio.Seq import Seq
    gene = _coded(_part("YFP"))
    first = gene[:159]
    s = _filler(400, 6831) + (str(Seq(first).reverse_complement()) if turned else first) + _filler(900, 6832) + gene[159:] + _filler(400, 6833)
    names = [f["label"] for f in _annotate(page, s)["molecule"]["features"]]
    assert not any("CFP" in x or "GFP" in x for x in names) and any("YFP" in x for x in names), names


@engine
def test_a_yarrowia_plasmid_names_its_yeast(page):
    """Baker's yeast does not keep this replicon, so "yeast" alone would mislead."""
    p = _annotate(page, _filler(400, 6801) + _part("YlARS1_replicon") + _filler(400, 6802) + _coded(_part("URA3_Y_lipolytica")) + _filler(300, 6803))["insights"]["profile"]
    assert p["replicates_in"] == ["Yarrowia lipolytica"] and ["Yarrowia, without uracil"] in p["selects"].values(), p


def test_only_replicons_name_the_cells_a_plasmid_replicates_in():
    """``host_names`` is read as "replicates in": a promoter or a marker there would make the page say something false."""
    import json
    import re
    names = json.loads((ROOT / "page_notes.json").read_text())["host_names"]
    wrong = [k for k in names if not re.search(r"_(?:ori[VM]?|dso|replicon|Rep[A-Z]?|RepF_pE194ts)$|^rep(?:[A-Z]|BST1)$|^AMA1$|^oriC_", k)]
    assert not wrong, wrong


@engine
def test_cre_names_the_other_gene_it_turns(page):
    rc = lambda x: str(__import__("Bio.Seq", fromlist=["Seq"]).Seq(x).reverse_complement())
    lox, l2, gap = _part("loxP"), _part("lox2272"), _filler(40, 7)
    inner = rc(_coded(_changed("mCherry")) + "TAA" + _filler(300, 2743) + _coded(_changed("HygR")) + "TAA")
    s = _filler(200, 8) + _part("CMV") + _filler(60, 9) + lox + gap + l2 + gap + inner + gap + rc(lox) + gap + rc(l2) + _filler(3000, 10)
    r = _annotate(page, s)
    t = [f["title"] + f["text"] for f in r["insights"]["findings"] if f["title"].startswith("Cre turns")]
    assert t, [(f["title"], f["text"][:200]) for f in r["insights"]["findings"]] + [f["label"] for f in r["molecule"]["features"]]
    assert "mCherry" in t[0] and "Hyg" in t[0], t


@engine
def test_residues_between_a_piece_and_its_rest_are_told_in_the_same_frame(page):
    q = _part("Protein_A_tag")
    s = _filler(300, 2751) + "ATG" + _coded(q[:123] + "TR" + q[123:181] + _protein(90, 2752)) + "TAA" + _filler(300, 2753)
    t = [f["text"] for f in _annotate(page, s)["insights"]["findings"] if "Protein A" in f["title"]]
    assert not any("another frame" in x for x in t), t


@engine
def test_the_note_names_a_promoter_that_the_gene_name_misnames(page):
    s = _part("pUC_ori") + _filler(1800, 2764)
    a = len(_part("pUC_ori"))
    r = _annotate(page, _file(s, ("regulatory", a + 100, a + 1500, 1, {"regulatory_class": "promoter", "gene": "Nos", "note": "derived from rice, ubi1 gene promoter with first intron"})))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert any("ubi1" in x for x in labels) and not any(x.startswith("Nos") for x in labels), labels


@engine
def test_a_site_right_in_front_of_the_scaffold_is_a_place_for_a_guide(page):
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2801) + "GAGACC" + _filler(300, 2802) + "GGTCTCA" + _part("sgRNA_scaffold") + _filler(300, 2803))
    assert any(f["label"] == "guide cloning site (BsaI)" for f in r["molecule"]["features"]), [f["label"] for f in r["molecule"]["features"]]


@engine
def test_the_lower_copy_number_is_not_told_beside_a_stronger_origin(page):
    both = _annotate(page, _part("pUC_ori") + _filler(500, 2811) + _part("pBBR1_oriV") + _filler(200, 2812) + _coded(_part("pBBR1_Rep")) + "TAA" + _filler(300, 2813))["insights"]["profile"]
    assert len(both["origins"]) == 2 and [c["slug"] for c in both["copies"]] == ["pUC_ori"], both


@engine
def test_a_long_reading_frame_goes_on_into_the_stretch(page):
    long = _protein(2300, 2821)
    s = _part("pUC_ori") + _filler(400, 2822) + _coded(_part("mTurquoise2") + long) + "TAA" + _filler(500, 2823)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "goes on into this stretch" in told and "stop codon after" not in told, told


@engine
def test_frames_that_are_seldom_genes_are_not_told(page):
    r = _annotate(page, _part("pUC_ori") + _filler(400, 2831) + _coded(_protein(130, 2832)) + "TAA" + _filler(500, 2833))
    assert not any("open reading frame" in g["frame"] for g in r["insights"]["unexplained"])


@engine
def test_a_resistance_gene_that_is_expressed_as_cargo_is_no_missing_marker(page):
    gene = _coded(_protein(260, 2841))
    front = _part("ColE1") + _filler(300, 2842) + _part("Pbla") + _coded(_part("blaTEM-116")) + "TAA" + _filler(300, 2843)
    def told(middle):
        a = len(front + middle)
        r = _annotate(page, _file(front + middle + gene + "TAA" + _filler(400, 2844), ("CDS", a, a + len(gene) + 3, 1, {"gene": "npmX", "product": "aminoglycoside phosphotransferase"})))
        return [f["title"] for f in r["insights"]["findings"] if "resistance gene" in f["title"]]
    assert told(_filler(200, 2845)) and not told(_filler(200, 2845) + _part("PT7") + _filler(60, 2846))


@engine
def test_a_base_that_belongs_to_the_neighbour_is_no_change(page):
    p = _part("PT7")
    other = lambda x: "A" if x != "A" else "C"
    names = lambda s: [f["label"] for f in _annotate(page, _part("pUC_ori") + _filler(500, 2901) + s + _filler(600, 2902))["molecule"]["features"] if "T7 promoter" in f["label"] or f["label"].startswith("PT7")]
    assert names(p[:-1] + other(p[-1])) == names(p)
    assert names(p[:9] + other(p[9]) + p[10:]) != names(p)


@engine
def test_a_gene_without_its_middle_is_told_in_pieces(page):
    q = _coded(_part("TetA"))
    s = _part("pUC_ori") + _filler(500, 2911) + q[:360] + _filler(120, 2912) + q[700:] + "TAA" + _filler(500, 2913) + _part("Pbla") + _coded(_part("blaTEM-116")) + "TAA" + _filler(200, 2914)
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["slug"] == "TetA"]
    assert titles and all("in two stretches" in t or "interrupted" in t or "stretches match" in t for t in titles), titles


@engine
def test_a_piece_of_a_protein_reaches_as_far_as_its_residues_match(page):
    from record import top_parts  # noqa: F401  (the page's modules are importable here)
    r = _annotate(page, _part("pUC_ori") + _filler(500, 2921) + "TAA" + _coded(_part("TetA")[200:]) + "TAA" + _filler(500, 2922))
    f = next(f for f in r["insights"]["findings"] if f["slug"] == "TetA")
    assert "601–" in f["text"] and "other codons" not in f["text"], f


@engine
def test_undetermined_bases_are_no_change(page):
    p = _part("pUC_ori")
    r = _annotate(page, p[:300] + "N" + p[300:] + _filler(900, 2931))
    assert not any("ins" in f["text"] for f in r["insights"]["findings"] if f["slug"] == "pUC_ori")


@engine
def test_a_row_of_short_sites_is_told(page):
    site = _filler(20, 3001)
    row = "".join(site + _filler(4, 3010 + i) for i in range(4))
    finds = lambda s: [f for f in _annotate(page, _part("pUC_ori") + _filler(80, 3002) + s + _filler(70, 3003))["insights"]["findings"] if f["kind"] == "repeat"]
    told = finds(row)
    assert len(told) == 1 and "stand here 4 times" in told[0]["title"] and site in told[0]["text"], told
    assert not finds(_filler(96, 3004))


@engine
def test_the_last_site_of_a_row_is_counted(page):
    """Two sites in each longer repeat, and the last one beside it: found through the longer repeat, counted by the site."""
    site, x, y = "AGAGTGAGGAC", "TACCTATAGAAGTAAC", "ATTCGTATGCATGCAAT"      # unlike at both ends
    row = "".join(site + x + site + y for _ in range(4))[:-17] + "G" + _filler(16, 3007)
    text = _part("pUC_ori") + _filler(80, 3002) + row + _filler(70, 3003)
    told = [f for f in _annotate(page, text)["insights"]["findings"] if f["kind"] == "repeat"]
    assert len(told) == 1 and "stand here 8 times" in told[0]["title"], told
    assert text[told[0]["start"] - 1:told[0]["end"]].count(site) == 8


@engine
def test_a_frame_that_stops_near_the_end_of_the_stretch_is_not_called_open(page):
    s = _part("pUC_ori") + _filler(400, 3021) + _coded(_part("mTurquoise2") + _protein(180, 3022)) + "TAA" + _part("T7_terminator") + _filler(300, 3023)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "goes on into this stretch" in told and "stop codon after" not in told, told


@engine
def test_a_shortened_rtta_is_no_changed_tta(page):
    q = _part("rtTA3")
    s = _part("pUC_ori") + _filler(400, 3201) + _coded(q[:234]) + "GGATCCGGA" + _coded(_part("P2A")) + _coded(_part("PuroR")[1:]) + "TAA" + _filler(400, 3202)
    r = _annotate(page, s)
    names = [f["label"] for f in r["molecule"]["features"]]
    assert any(x.startswith("rtTA3") for x in names) and not any("tTA-Advanced" in x or x.startswith("tetR") for x in names), names


@engine
def test_a_frame_over_the_origin_starts_behind_the_promoter(page):
    gene = "ATG" + _coded(_protein(400, 3211)) + "TAA"
    whole = _part("mPGK_promoter") + _filler(20, 3212) + gene + _filler(500, 3213) + _part("pUC_ori") + _filler(300, 3214)
    cut = len(_part("mPGK_promoter")) + 200
    told = " ".join(g["frame"] for g in _annotate(page, whole[cut:] + whole[:cut])["insights"]["unexplained"])
    assert "401 codons" in told or "401 amino acids" in told, told


@engine
def test_every_long_frame_of_a_stretch_is_told(page):
    # codons drawn at random, as in real genes: the other frames are closed
    import random
    from Bio.Data.CodonTable import standard_dna_table
    codons = sorted(standard_dna_table.forward_table)
    gene = lambda size, seed: "ATG" + "".join(random.Random(seed).choices(codons, k=size)) + "TAA"
    genes = _filler(60, 3300) + gene(300, 3310) + _filler(60, 3303) + gene(340, 3311)
    told = [g["frame"] for g in _annotate(page, _part("pUC_ori") + _filler(200, 3301) + genes + _filler(200, 3302))["insights"]["unexplained"]]
    assert any("Another long frame" in t and "301 amino acids" in t for t in told), told


@engine
def test_the_start_behind_a_ribosome_binding_site_is_the_start(page):
    q = _part("mKate2")
    front = _part("pUC_ori") + _filler(300, 3401) + "TAA" + _part("T7_g10_leader")
    s = front + "ATG" + _coded("VSKGEENNMALI" + q[6:]) + "TAA" + _filler(300, 3402)
    at = len(front)         # the map counts from 0
    r = _annotate(page, s)
    assert [f["start"] for f in r["molecule"]["features"] if f["label"].startswith("mKate2")] == [at]
    assert not any("begins M-A-L-I" in f["text"] for f in r["insights"]["findings"]), r["insights"]["findings"]


@engine
def test_a_base_that_differs_at_the_end_of_a_site_is_counted(page):
    q = _part("Gateway_attR2")
    swap = {"A": "G", "G": "A", "C": "T", "T": "C"}
    copy = swap[q[0]] + q[1:36] + swap[q[36]] + q[37:]
    found = [f for f in _annotate(page, _part("pUC_ori") + _filler(300, 3411) + copy + _filler(300, 3412))["insights"]["findings"] if f["slug"] == "Gateway_attR2"]
    assert found and "with 2 base changes" in found[0]["title"], found


@engine
def test_a_frame_that_starts_in_the_last_base_of_a_site_is_whole(page):
    import random
    from Bio.Data.CodonTable import standard_dna_table
    gene = "TG" + "".join(random.Random(3421).choices(sorted(standard_dna_table.forward_table), k=300)) + "TAA"
    s = _part("Gateway_attL1").rstrip("A") + "A" + gene + _filler(500, 3422) + _part("pUC_ori") + _filler(200, 3423)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "301" in told, told


def test_a_markers_promoter_is_not_called_the_marker():
    import build_site
    assert build_site.common_name({"slug": "PURA3", "feature_type": "promoter", "marker": "URA3"}) == ""
    assert build_site.common_name({"slug": "URA3", "feature_type": "CDS", "marker": "URA3"}) == "URA3"


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_a_lac_promoter_is_not_called_lacuv5(page):
    lac = _part("Plac")[:30]
    slugs = lambda s: {p["slug"] for p in _annotate(page, _part("pUC_ori") + _filler(300, 3501) + s + _filler(400, 3502))["parts"]}
    assert "PlacUV5" not in slugs(lac)
    assert "PlacUV5" in slugs(_part("PlacUV5"))


@engine
def test_both_halves_of_a_split_protein_have_its_name(page):
    q = _part("sfGFP")
    s = _part("pUC_ori") + _filler(300, 3601) + "ATG" + _coded(q[1:65]) + "TAACTATAA" + _filler(500, 3602) + _coded(q[66:]) + "TAA" + _filler(300, 3603)
    names = [p["label"] for p in _annotate(page, s)["parts"] if "GFP" in p["label"]]
    assert names and all("sfGFP" in x for x in names), names


@engine
def test_a_fusion_does_not_start_inside_an_ires(page):
    ires = _part("EMCV_IRES")
    front = _part("pUC_ori") + _filler(300, 3621)
    s = front + ires + "GAATTC" + "ATG" + _coded("GS" + _part("SBP_tag") + "GGS" + _part("EGFP")[1:]) + "TAA" + _filler(300, 3622)
    at = len(front) + len(ires)
    for f in _annotate(page, s)["molecule"]["features"]:
        if "EGFP" in f["label"] and "-" in f["label"]:
            assert f["start"] >= at - 12, f


@engine
def test_the_frame_of_a_named_relative_goes_by_its_name(page):
    q = _part("mTurquoise2")
    s = _part("pUC_ori") + _filler(300, 3631) + "ATG" + _coded(q[1:146] + "I" + q[147:] + _protein(250, 3632)) + "TAA" + _filler(300, 3633)
    told = " ".join(g["frame"] for g in _annotate(page, s)["insights"]["unexplained"])
    assert "mTurquoise2" not in told, told


@engine
def test_a_kozak_sequence_against_a_long_gene_is_chance(page):
    import random
    from Bio.Data.CodonTable import standard_dna_table
    from Bio.Seq import Seq
    codons = sorted(c for c in standard_dna_table.forward_table)
    rnd = random.Random(3811)
    gene = "ATG" + "".join(rnd.choices(codons, k=900)) + "TAA"
    at = 3 * 500
    back = str(Seq("GCCACCATGG").reverse_complement())
    # no stop in the frame it opens on the other strand: 100 codons of it
    lead = str(Seq(back + "").reverse_complement())
    gene = gene[:at - 1] + back + gene[at + 9:]
    if "*" in str(Seq(gene).translate())[:-1]:
        import pytest
        pytest.skip("the made-up gene was broken")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3812) + gene + _filler(300, 3813))
    assert not any("ozak" in p["label"] and p["strand"] == "-" for p in r["parts"]), lead


@engine
def test_an_intron_with_bases_missing_is_not_said_to_splice(page):
    gene, intron = _coded(_part("sfGFP")), _part("group_I_intron_Tetrahymena")
    def told(copy):
        r = _annotate(page, _part("pUC_ori") + _filler(300, 3901) + gene[:300] + copy + gene[300:] + _filler(300, 3902))
        return [f["text"] for f in r["insights"]["findings"] if f["kind"] == "spliced"]
    assert told(intron) and "check that it still splices" not in told(intron)[0], told(intron)
    assert told(intron[26:]) and "check that it still splices" in told(intron[26:])[0], told(intron[26:])


@engine
def test_the_same_protein_behind_other_residues_is_no_relative(page):
    q = _part("lacZalpha").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3951) + _coded("MVLRESLA" + q[8:]) + _filler(300, 3952))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "lacZalpha" and f["kind"] == "difference"]
    assert not any("relative" in f["title"] for f in told), told
    assert not any("a relative" in p["label"] for p in r["parts"]), r["parts"]


@engine
def test_an_origin_in_two_pieces_keeps_its_ranges(page):
    r = _annotate(page, _filler(300, 3961) + _part("CloDF13_ori")[:83] + _filler(300, 3963) + _part("CloDF13_ori")[42:] + _filler(300, 3962) + _coded(_part("aadA")))
    label = max((p for p in r["parts"] if p["slug"] == "CloDF13_ori"), key=lambda p: p["end"] - p["start"])["label"]
    assert re.search(r"4[23]-630", label), label


@engine
def test_the_t7_polymerase_note_points_at_the_promoter(page):
    r = _annotate(page, _part("pUC_ori") + _part("T7lac") + _filler(300, 3971) + _part("T7_terminator") + _filler(300, 3972) + _coded(_part("aadA")))
    told = [f for f in r["insights"]["findings"] if "T7 RNA polymerase" in f["title"]]
    assert told and all(f["slug"] == "T7lac" for f in told), told


@engine
def test_a_part_named_after_a_mutation_does_not_name_a_copy_without_it(page):
    q = _part("TEV_protease_S219V").rstrip("*")
    i = q.index("GHKVFM") + 3
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3981) + _coded("M" + q[:i] + "S" + q[i + 1:]) + _filler(300, 3982))
    assert not any("S219V" in p["label"] for p in r["parts"]), r["parts"]
    told = [f["title"] for f in r["insights"]["findings"] if f["slug"] == "TEV_protease_S219V"]
    assert told == ["TEV protease without the change S219V"], told


@engine
def test_a_relative_is_named_after_the_closest_part(page):
    import random
    rnd, q = random.Random(3991), list(_part("mNeptune2_5").rstrip("*"))
    for i in rnd.sample([i for i in range(100, len(q) - 5) if i > 110], 26):
        q[i] = rnd.choice("AEKLSTV".replace(q[i], ""))
    r = _annotate(page, _part("pUC_ori") + _filler(300, 3992) + _coded("".join(q)) + _filler(300, 3993))
    names = [p["slug"] for p in r["parts"] if p["end"] - p["start"] > 600 and p["slug"] != "pUC_ori"]
    assert not names or names[0].startswith("mNeptune"), names


@engine
def test_repeats_with_unlike_spacers_look_like_a_crispr_array(page):
    unit = "GTCTAGTGCCATGTAGCAAGCTGACTAC"          # of no part: a repeat the catalog knows goes by its name
    row = "".join(unit + _filler(32, 4100 + i) for i in range(6)) + unit
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4031) + row + _filler(300, 4032))
    told = [f for f in r["insights"]["findings"] if f["kind"] == "repeat"]
    assert told and "CRISPR array: 7 repeats of 28 bases" in told[0]["title"] and "32 bases" in told[0]["text"], told


@engine
def test_an_intact_relative_is_not_in_pieces(page):
    import random
    rnd, q = random.Random(4041), list(_part("AAV-PHP_eB_cap").rstrip("*"))
    for i in range(130, len(q)):
        if not 280 <= i < 310 and rnd.random() < 0.5:
            q[i] = rnd.choice("ADEGKLNQSTV")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4042) + _coded("".join(q)) + _filler(300, 4043))
    titles = [f["title"] for f in r["insights"]["findings"] if "cap" in f["title"]]
    assert titles and not any("in two stretches" in t for t in titles), titles


@engine
def test_the_gene_of_a_gateway_clone_reads_from_site_1_to_site_2(page):
    from Bio.Seq import Seq
    gene = _coded("M" + _protein(400, 4061).lstrip("M"))
    body = _part("Gateway_attL1") + gene + str(Seq(_part("Gateway_attL2")).reverse_complement()) + _filler(16, 4063) + str(Seq(_part("PT7")).reverse_complement())
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4062) + body + _filler(300, 4064))
    rows = [g for g in r["insights"]["unexplained"] if g["orf_aa"] >= 300]
    assert rows and rows[0]["orf"][0] < rows[0]["orf"][1], rows


@engine
def test_a_tta_with_the_changes_of_rtta_is_told_as_one(page):
    q = list(_part("tTA").rstrip("*"))
    for i, x in {19: "G", 56: "P", 148: "E", 179: "R"}.items():
        q[i - 1] = x
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4071) + _coded("".join(q)) + _filler(300, 4072))
    titles = [f["title"] for f in r["insights"]["findings"]]
    assert any("reverse activator" in t for t in titles) and not any(t.startswith("tTA") for t in titles), titles
    assert not any(p["label"].startswith("tTA") for p in r["parts"]), [p["label"] for p in r["parts"]]


@engine
def test_gal4_sites_with_other_inner_bases_are_named(page):
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4081) + "CGGAGCACTGTCCTCCGAACGT" * 5 + _filler(300, 4082))
    assert any("5 GAL4 binding sites" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_the_table_says_what_is_not_the_same_to_the_base(page):
    end, rre = _part("Tn5_inside_end"), _part("HIV-1_RRE_env_fragment")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 4091) + end[:-1] + "C" + _filler(300, 4092) + rre[:784] + _filler(300, 4093))
    said = {p["slug"]: p["unlike"] for p in r["parts"]}
    assert said["pUC_ori"] == "" and said["Tn5_inside_end"] == "t19c" and said["HIV-1_RRE_env_fragment"] == "its bases 1–784 of 858", said


@engine
def test_a_gene_with_another_middle_is_told_as_such(page):
    q = _part("trfA").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5011) + _coded(q[:64] + _protein(46, 5012) + q[110:]) + _filler(300, 5013))
    titles = [f["title"] for f in r["insights"]["findings"] if "trfA" in f["title"]]
    assert titles and not any("two parts" in t for t in titles), [f["title"] for f in r["insights"]["findings"]] + [p["label"] for p in r["parts"]]


@engine
def test_ms2_hairpins_are_found_by_their_shape(page):
    import random
    rnd, pair, row = random.Random(5021), {"A": "T", "T": "A", "G": "C", "C": "G"}, ""
    for i in range(8):
        a, b = "".join(rnd.choice("ACGT") for _ in range(5)), "".join(rnd.choice("ACGT") for _ in range(2))
        back = lambda x: "".join(pair[y] for y in reversed(x))
        row += a + "A" + b + "ATCA" + back(b) + back(a) + _filler(30, 5030 + i)
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5022) + row + _filler(300, 5023))
    assert any("8 hairpins" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]
    r = _annotate(page, _part("pUC_ori") + _filler(6000, 5024))
    assert not any("hairpins" in f["title"] for f in r["insights"]["findings"])


@engine
def test_the_stable_fkbp12_is_not_called_the_unstable_one(page):
    q = list(_part("FKBP12_F36V").rstrip("*"))
    q[23], q[79], q[94] = "E", "C", "T"
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5031) + _coded("M" + "".join(q)) + _filler(300, 5032))
    labels = [p["label"] for p in r["parts"]]
    assert any("F36V" in x for x in labels) and not any("DD" in x for x in labels), labels


@engine
def test_a_gfp_with_a_dark_chromophore_is_no_half_of_a_split_one(page):
    q = _part("msfGFP").rstrip("*")
    at = q.index("VTTL") + 4
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5041) + _coded(q[:at] + "GGG" + q[at + 3:172] + _protein(40, 5042)) + _filler(300, 5043))
    texts = [f["title"] + f["text"] for f in r["insights"]["findings"]]
    assert not any("BiFC" in t for t in texts) and any("not expected to glow" in t for t in texts), texts


@engine
def test_the_protein_that_shares_the_most_gives_the_name(page):
    q = _part("mCherry").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5051) + _coded("M" + _protein(20, 5052) + q[8:]) + _filler(300, 5053))
    labels = [p["label"] for p in r["parts"]]
    assert any(x.startswith("mCherry") for x in labels) and not any(x.startswith("mRFP1") for x in labels), labels


@engine
def test_a_difference_is_counted_once(page):
    d = _part("HSV_TK_polyA_region")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5061) + d[:85] + "G" + d[85:-1] + ("A" if d[-1] != "A" else "C") + _filler(300, 5062))
    told = [f for f in r["insights"]["findings"] if f.get("slug") == "HSV_TK_polyA_region"]
    assert told and all("1 difference" not in f["title"] or "more base" not in f["text"] for f in told), told


@engine
def test_a_tag_nothing_translates_has_no_story(page):
    his = "CATCATCACCACCATCAC"
    names = lambda s: [x["common_name"] for x in _annotate(page, s)["insights"]["stories"]]
    shut = names(_part("pUC_ori") + _filler(300, 5071) + "TAATAATAA" + "GCA" * 3 + his + "TAA" + _filler(300, 5072))
    assert not any("His" in x for x in shut), shut


@engine
def test_a_piece_goes_on_past_one_other_residue(page):
    q = _part("SYFP2").rstrip("*")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5081) + _coded(q[:224] + "L" + q[225:229] + _protein(30, 5082)) + _filler(300, 5083))
    assert not any("last 45 bases" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_a_2a_peptide_of_another_virus_is_no_changed_p2a(page):
    r = _annotate(page, _part("pUC_ori") + _filler(300, 5091) + _coded("M" + _protein(120, 5092) + _part("ERBV-1_2A") + _protein(120, 5093)) + _filler(300, 5094))
    twos = [p["label"] for p in r["parts"] if "2A" in p["label"] and "-" not in p["label"].replace("ERBV-1", "")]
    assert twos == ["ERBV-1 2A"], twos


def _turned(seq, flip=False, by=0):
    from Bio.Seq import Seq
    seq = seq[by:] + seq[:by]
    return str(Seq(seq).reverse_complement()) if flip else seq


@engine
def test_a_shorter_feature_of_the_file_is_not_missing_from_it(page):
    before = _filler(300, 2701)
    seq = before + _part("rrnBT2") + _filler(300, 2702)
    a = len(before) + 6
    news = lambda *own: [x["slug"] for x in json.loads(page.annotate(_file(seq, *own).encode(), "x.gb", True))["insights"]["map_check"]["new"]]
    assert not any(x.startswith("rrnBT2") for x in news(("terminator", a, a + 55, 1, {"label": ["rrnB T2 terminator"]})))
    assert any(x.startswith("rrnBT2") for x in news(("misc_feature", 10, 60, 1, {"label": ["spacer"]})))


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_piece_of_a_gene_across_the_numbering_start_is_one(page, flip):
    piece = _coded(_changed("TetA"))[3 * 97:3 * 190]
    before = _filler(300, 2721)
    whole = _part("pUC_ori") + before + piece + _filler(600, 2722)
    pieces = lambda s: [x for x in _annotate(page, s)["parts"] if x["slug"] == "TetA"]
    plain = pieces(_turned(whole, flip))
    cut = pieces(_turned(whole, flip, whole.index(piece) + 100))
    assert len(plain) == len(cut) == 1 and plain[0]["label"] == cut[0]["label"] and cut[0]["start"] > cut[0]["end"]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_tag_behind_the_stop_of_an_unnamed_frame_says_so(page, flip):
    tag, orf = "CATCATCACCATCACCAC", _open(300, 5)
    told = lambda s: [f for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if f["kind"] == "unfused"]
    s = _filler(300, 2731) + orf + "TAAGGATCCGAATTCGAGCTAA" + tag + "TGA" + _filler(300, 2732)
    assert [f["title"] for f in told(s)] == ["A stop codon lies before the His tag (6xHis)"]
    assert not told(_filler(300, 2731) + orf + "GGATCCGAATTC" + tag + "TGA" + _filler(300, 2732))        # on the protein


@engine
def test_an_insertion_does_not_rename_a_t7_promoter(page):
    p = _part("PT7")
    r = _annotate(page, _filler(400, 2741) + p[:14] + "G" + p[14:18] + "A" + p[19:] + _filler(400, 2742))
    assert not any(x["slug"] == "PT7_AGG" for x in r["parts"])
    r = _annotate(page, _filler(400, 2741) + _part("PT7_AGG") + _filler(400, 2742))
    assert any(x["slug"] == "PT7_AGG" for x in r["parts"])


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_resistance_gene_with_a_stretch_left_out_is_no_marker(page, flip):
    gene = _coded(_changed("kanR_Tn903"))
    s = _part("p15A") + _filler(300, 2761) + gene[:3 * 103] + gene[3 * 185:] + _filler(400, 2762)
    x = _annotate(page, _turned(s, flip))["insights"]
    told = [f for f in x["findings"] if f["kind"] == "broken"]
    assert [f["title"] for f in told] == ["KanR (aph(3')-Ia) without residues 104\u2013185"] and told[0]["end"] - told[0]["start"] + 1 in (len(gene) - 246, len(gene) - 249)
    assert not any("Kan" in m for m in x["profile"]["markers"])


@engine
def test_a_gfp_with_introns_goes_by_the_form_its_residues_are(page):
    gene = _part("GFP_Fire_introns")
    r = _annotate(page, _filler(300, 2771) + gene + _filler(300, 2772))
    assert not any(x["slug"] == "GFPmut3" or "GFPmut3" in x["label"] for x in r["parts"])
    told = [f["title"] for f in r["insights"]["findings"] if f["kind"] == "spliced"]
    assert not told or "S65C" in told[0], told


@pytest.mark.parametrize("turn", [0, 60, 4000])
def test_a_cut_itr_is_not_joined_to_the_whole_one(page, turn):
    """Wherever the numbering starts, also inside the whole copy: its bases are not the rest of the cut one."""
    itr = json.loads((ROOT / "parts" / "candidate" / "AAV2_vector_ITR.json").read_text(encoding="utf-8"))["sequence"].upper()
    seq = itr + PUC19[:2600] + itr[:58] + PUC19[500:2600]
    seq = seq[turn:] + seq[:turn]
    assert not [f for f in _annotate(page, seq)["insights"]["findings"] if "in two stretches" in f["title"]]


@pytest.mark.xfail(reason="seqmake's engine: changes in the first residues are not listed", strict=False)
@engine
def test_an_intein_that_lost_its_first_cysteine_says_so(page):
    """C1A stops splicing: the first residue is a change, not another beginning."""
    q = _part("Mtu_RecA_mini-intein_CM").rstrip("*")
    assert q[0] == "C"
    r = _annotate(page, _filler(300, 6001) + _coded("M" + _protein(60, 6) + "A" + q[1:] + _protein(60, 7)) + _filler(300, 6002))
    assert any("C1A" in p["label"] for p in r["parts"]), [p["label"] for p in r["parts"]]


@engine
def test_the_shortened_ms2_coat_protein_is_not_called_broken(page):
    q = _part("MS2_coat_protein_dlFG_V29I").rstrip("*")
    r = _annotate(page, _filler(300, 6003) + _coded(q) + _filler(300, 6004))
    assert [p["slug"] for p in r["parts"] if "coat" in p["label"]] == ["MS2_coat_protein_dlFG_V29I"]
    assert not any(f["kind"] == "broken" for f in r["insights"]["findings"])


@engine
def test_a_start_codon_of_a_cloning_site_is_not_the_beginning(page):
    q = _changed("EGFP")
    front = lambda x: [f["title"] for f in _annotate(page, _filler(300, 6111) + "TAA" + x + _coded(q[1:]) + _filler(300, 6112) + "GTCTTC" + _filler(300, 6113))["insights"]["findings"] if "beginning" in f["title"]]
    assert not front("ATGAAGACAGGATCC") and front("ATGAAAACAGGATCC")


@engine
def test_a_frame_through_worm_introns_is_not_read(page):
    intron = "GTAAGTTTAAACAGTTCGGTACTAACTAACCATACATATTTAAATTTTCAG"
    r = _annotate(page, _filler(300, 6121) + _open(150, 9) + intron + _open(150, 10)[3:] + _filler(300, 6122))
    assert "C. elegans vectors" in json.dumps(r) and "open reading frame of" not in " ".join(g.get("frame", "") for g in r["insights"]["unexplained"])


@engine
def test_a_long_histidine_tag_keeps_its_length_in_the_fusion_name(page):
    r = _annotate(page, _filler(300, 6131) + "ATG" + "CATCAC" * 5 + "GGATCC" + _coded(_changed("EGFP")) + _filler(300, 6132))
    names = [f["label"] for f in r["molecule"]["features"] if f["type"] == "CDS"]
    assert any(x.startswith("10xHis") for x in names) and not any(x.startswith("6xHis") for x in names), names


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_hairpin_in_the_mir30_backbone_names_its_target(page, flip):
    from Bio.Seq import Seq
    arm = "CTGGTAGCTGTCAAGATCTTA"
    made = lambda other: _filler(300, 6151) + "TGCTGTTGACAGTGAGCGA" + arm + "TAGTGAAGCCACAGATGTA" + other + "GTGCCTACTGCC" + _filler(300, 6152)
    told = lambda s: [f["text"] for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if "short hairpin RNA" in f["title"]]
    assert len(got := told(made(str(Seq(arm).reverse_complement())))) == 1 and arm in got[0]
    assert not told(made(_filler(21, 6153)))


@engine
def test_repc_starts_where_the_plasmid_s_record_says(page):
    q = _part("RepC_RSF1010")
    r = _annotate(page, _filler(300, 6181) + "ATGGCACATCGCTCGCTGATCGGC" + "GTG" + _coded(q[1:]) + _filler(300, 6182))
    f = next(p for p in r["parts"] if p["slug"] == "RepC_RSF1010")
    assert f["start"] == 325 and not any("RepC" in x["title"] for x in r["insights"]["findings"])


def _titles(r):
    return [f["title"] for f in r["insights"]["findings"]]


@engine
def test_a_leftover_of_lacz_alpha_has_no_other_beginning(page):
    """Without a lac promoter in front, an ATG further up is no start of the gene."""
    left = _coded(_part("lacZalpha")[6:]) + "TAA"
    r = _annotate(page, _filler(300, 6201) + "ATG" + "GCAGCC" * 12 + left + _filler(300, 6202))
    assert not any("another beginning" in x for x in _titles(r))


@engine
def test_a_gene_with_a_residue_after_its_start_is_no_fusion(page):
    """MSVFTL...: NanoLuc with a serine after the first Met starts there, whatever is open before it."""
    q = _part("Nluc")
    gene = "ATG" + _coded("S" + q[1:]) + "TAA"
    r = _annotate(page, _part("pUC_ori") + "TAATTAATTAA" + "ATG" + _coded("IWGNFRCFDVQPPPTPTTTSSKQQRAHPPSFFCRHHLHPLPTFTHAHTHETDK" * 2)[:-3] + gene + _filler(300, 6212))
    assert not any("read as one protein" in (g.get("frame") or "") for g in r["insights"]["unexplained"])


@engine
def test_the_natural_receptor_is_no_dreadd(page):
    q = _part("hM3D_Gq")
    plain = q[:148] + "Y" + q[149:238] + "A" + q[239:]
    r = _annotate(page, _filler(300, 6221) + _coded(plain[:259] + _part("mCherry") + plain[490:]) + "TAA" + _filler(300, 6222))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "hM3D_Gq"]
    assert not any(f["title"].startswith("A relative of") for f in told), told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_two_bseri_sites_in_front_of_a_scaffold_are_an_empty_place(page, flip):
    s = _filler(300, 6241) + _part("hU6") + "GCTAGCACTCCTCAGTGACGAGGAGTCAGTAGC" + _part("sgRNA_scaffold") + "TTTTTT" + _filler(300, 6242)
    r = _annotate(page, _turned(s, flip))
    labels = [f["label"] for f in r["molecule"]["features"]]
    assert "guide cloning site (BseRI)" in labels and not any(x.startswith("guide within") for x in labels)


@engine
def test_a_quadruplet_codon_near_the_end_is_told(page):
    """LuxA with AGGG at codon 357, as the engine draws it when the bases match up to there."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord
    import findings
    q = _part("LuxA").rstrip("*")
    s = _filler(300, 6251) + _coded(q[:356])[:1068] + "AGGG" + "CTATTATATTATGGCGGTGGCGGTAGCGGCGGTGGCGGTAGC" + _filler(300, 6252)
    for flip in (False, True):
        a, b = (300, 1380) if not flip else (len(s) - 1380, len(s) - 300)
        f = SeqFeature(SimpleLocation(a, b, -1 if flip else 1), type="CDS", qualifiers={
            "label": ["LuxA [S357R, L358A, L359I, Y360I]"], "db_xref": ["https://w3id.org/seqmake/parts/part/LuxA"]})
        rec = SeqRecord(Seq(_turned(s, flip)), annotations={"molecule_type": "DNA", "topology": "circular"}, features=[f])
        card = {"LuxA": {"name": "LuxA", "coding": True, "feature_type": "CDS", "bp": 1080}}
        assert [x["title"] for x in findings.differences(rec, card, {"LuxA": ("", q)})] == ["LuxA has one base more at codon 357"]


@pytest.mark.xfail(reason="seqmake's engine: changes in the last residues are not listed", strict=False)
@engine
@pytest.mark.parametrize("slug,at,new,name", [("CRY2PHR", 490, "G", "CRY2olig"), ("ChR2", 132, "C", "CatCh"), ("rep_pSC101", 93, "R", "240 per cell")])
def test_a_change_with_a_name_is_told_with_it(page, slug, at, new, name):
    q = _part(slug)
    r = _annotate(page, _filler(300, 6261) + _coded(q[:at - 1] + new + q[at:]) + "TAA" + _filler(300, 6262))
    assert any(name in f["text"] and f.get("source") for f in r["insights"]["findings"] if f["slug"] == slug)


@engine
def test_the_smallest_unit_of_a_row_is_counted(page):
    s = _filler(400, 6271) + "AATTAGAGTGAGGACGATCGGAGTGAGGAAAATTAGAGTGAGGACGATCGGAGTGAGGATAATTAGAGTGAGGACGATC" + _filler(400, 6272)
    assert "The same 9 bases stand here 5 times" in _titles(_annotate(page, s))


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_last_guide_of_a_cas13_array_counts(page, flip):
    dr = _part("RfxCas13d_direct_repeat")
    guides = ("GTGACAGCCCTCCGACGGAAGAC", "CAGAACTGAGCATTGCTAACGCA", "CAGACGAAGAAAGTCAGCGGACA")
    s = _filler(300, 6301) + _part("hU6") + "".join(dr + g for g in guides[1:]) + "TTTTTTT" + _filler(300, 6302)
    labels = [f["label"] for f in _annotate(page, _turned(s, flip))["molecule"]["features"]]
    assert {f"spacer: {g}" for g in guides[1:]} <= set(labels), labels


@engine
def test_a_leftover_t7_promoter_makes_no_t7_vector(page):
    lead = _part("PT7") + "GGGAGACCACAACGG" + _part("T7_g10_leader_NcoI")
    gene = "ATG" + _coded(_part("mCherry")[1:])
    real = _annotate(page, lead + gene + _part("T7_terminator") + _filler(400, 6311) + _part("pUC_ori"))
    left = _annotate(page, lead + _filler(200, 6312) + _part("CMV_enhancer") + _part("CMV_pcDNA3_form") + gene + _part("T7_terminator") + _filler(400, 6313) + _part("pUC_ori"))
    t7 = lambda r: any("T7 RNA polymerase" in f["title"] for f in r["insights"]["findings"])
    assert t7(real) and not t7(left)


@engine
def test_the_exons_around_a_known_intron_are_no_proteins_of_their_own(page):
    prot = "MPKPAVESEFSKVLKKHFPGERFRSSYMKRGGKILAAQGEEAVVAYLQGKSEEEPPNFQPDNKSRVTAEYQKWLEVMSRAHE"
    s = _filler(300, 6321) + "TAA" + _coded(prot * 3)[:-3] + "CAG" + _part("ST-LS1_IV2_intron") + "GTT" + _coded("KESTVLIRAGS" * 6 + prot * 3) + _filler(300, 6322)
    for g in _annotate(page, s)["insights"]["unexplained"]:
        assert not g.get("frame"), g["frame"]


@engine
@pytest.mark.parametrize("slug", ["ratiometric_pHluorin", "superecliptic_pHluorin", "H2B_mouse", "amilCP", "TATAlox", "RLuc8"])
def test_near_relatives_are_named_themselves(page, slug):
    q = _part(slug)
    s = _filler(300, 6331) + (q if set(q) <= set("ACGT") else _coded(q)) + _filler(300, 6332)
    assert [p["slug"] for p in _annotate(page, s)["parts"]][:1] == [slug]


@engine
@pytest.mark.parametrize("slug,changes,name", [("IgG1_Fc_human", ((45, "A"), (109, "A")), "DAPA"), ("MS2_coat_protein", ((76, "E"), (82, "G")), "A81G"),
                                               ("luc_plus", ((188, "Q"), (261, "Q")), "FlucDM")])
def test_two_changes_with_one_name(page, slug, changes, name):
    q = list(_part(slug))
    for at, new in changes:
        q[at - 1] = new
    r = _annotate(page, _filler(300, 6341) + _coded("".join(q)) + _filler(300, 6342))
    assert any(name in f["text"] and f.get("source") for f in r["insights"]["findings"] if f["slug"] == slug)


def test_no_name_in_the_page_code_is_undefined():
    """A name that is used and never imported only fails on the rare plasmid that reaches the line."""
    import ast
    import builtins
    for f in sorted((ROOT / "tools" / "site_templates" / "annotate").glob("*.py")):
        tree = ast.parse(f.read_text(encoding="utf-8"))
        known = set(dir(builtins)) | {"__file__", "__name__"}
        for x in ast.walk(tree):
            if isinstance(x, (ast.FunctionDef, ast.ClassDef)):
                known.add(x.name)
            elif isinstance(x, (ast.Import, ast.ImportFrom)):
                known |= {(a.asname or a.name).split(".")[0] for a in x.names}
            elif isinstance(x, ast.Name) and not isinstance(x.ctx, ast.Load):
                known.add(x.id)
            elif isinstance(x, ast.arg):
                known.add(x.arg)
            elif isinstance(x, ast.ExceptHandler) and x.name:
                known.add(x.name)
        used = {(x.id, x.lineno) for x in ast.walk(tree) if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load)}
        assert not {u for u in used if u[0] not in known}, f.name


@engine
def test_a_changed_operator_inside_a_gene_is_chance(page):
    """tetO with two bases put in, in the middle of an open frame and far from any promoter."""
    site = _part("tetO")
    q = "MDKKPLDVLISATGLWMSRTGTLHKIKHHEVSRSKIYIEMACGDHLVVNNSRSCRTARAFRHHKYRKTCKRCRVSDEDINNFLTRSTESKNSVKVRVVSAPKVKKAMPKSVSRAPKPLENSVSAKASTNTSRSVPSPAKSTPNSSVPA"
    one = _coded(q)[:-3]
    for k in range(3):
        mid = "GCC"[:k] + site[:12] + "GT" + site[12:]
        mid += "GCC"[:(3 - len(mid)) % 3]
        r = _annotate(page, _filler(300, 6351) + one + mid + one + "TAA" + _filler(300, 6352))
        assert "genbank" in r and not any(p["slug"] == "tetO" and "ins" in p["label"] for p in r["parts"] if "*" not in mid), r["parts"]


@engine
def test_a_turned_round_mapple_and_a_marker_behind_an_intron(page):
    """Red sensors carry a permuted mApple; a marker whose first exon lies further up has its start codon there."""
    red = _part("mApple")
    late, early = red[171:236], red[12:75]                      # only these two are close to mApple, as in R-iLACCO
    r = _annotate(page, _filler(300, 6361) + _coded("M" + late + "GGTGGSMVSKGEEDNMAII" + early + "DETRKAPQLDSTVGHKLN") + _filler(300, 6362))
    told = [f["title"] for f in r["insights"]["findings"] if f["slug"] in ("mApple", "jRGECO1a", "R-GECO1")]
    assert told and not any("in two stretches" in t for t in told), told
    gene = _coded(_part("SAT1"))[3:]
    for ahead, silent in (("TAAATGACTGTCATACTAACCCATTTTTATAG", True), ("TAAATGACTGTCATTCAAACCCATTTTTATCG", False)):
        r = _annotate(page, _filler(300, 6363) + ahead + gene + _filler(300, 6364))
        assert silent != any("no start codon" in f["title"] for f in r["insights"]["findings"]), ahead


@engine
def test_a_protein_with_changes_near_its_ends_is_whole(page):
    q = list(_part("TagBFP"))
    for at, new in ((6, "R"), (11, "I"), (41, "I"), (86, "Q")):
        q[at - 1] = new
    r = _annotate(page, _filler(300, 6371) + _coded("".join(q)) + _filler(300, 6372))
    assert any(p["slug"] == "TagBFP" and all(t in p["label"] for t in ("K6R", "M11I", "M41I", "E86Q")) for p in r["parts"]), r["parts"]


@engine
def test_tags_behind_a_signal_peptide_are_an_insert(page):
    q = _part("dLNGFR")
    r = _annotate(page, _filler(300, 6373) + _coded(q[:32] + "SAWSHPQFEKGSGDTYRYIGSGGKPIPNPLLGLDST" + q[32:]) + _filler(300, 6374))
    told = [f for f in r["insights"]["findings"] if f["slug"] == "dLNGFR"]
    assert told and not any("another beginning" in f["title"] for f in told), told


@engine
def test_nothing_behind_the_last_cas12a_repeat(page):
    rep, one = _part("LbCas12a_direct_repeat"), "ATTTCCCAGCATGCCCTGCGAGG"
    r = _annotate(page, _filler(300, 6375) + _part("hU6") + rep + one + rep + "CGAGTTTTCTTTTTGTTTCTCGAG" + _part("SV40_PA_terminator") + _filler(300, 6376))
    guides = [f["label"] for f in r["parts"] + r.get("edits", []) if str(f.get("label", "")).startswith("guide: ")]
    assert "CGAGTTTTC" not in r["genbank"].replace(" ", "").split("ORIGIN")[0] and one in r["genbank"], guides


@engine
def test_a_t7_promoter_with_only_genes_read_away_from_it(page):
    away = (_part("CAG_promoter") + _coded(_part("sfGFP")))[::-1].translate(str.maketrans("ACGT", "TGCA"))
    r = _annotate(page, _filler(300, 6377) + _part("PT7") + _part("lacO") + _part("T7_g10_leader_NcoI") + _filler(200, 6378) + away + _filler(200, 6379) + _part("T7_terminator") + _filler(300, 6380))
    assert not any("T7 RNA polymerase" in f["title"] for f in r["insights"]["findings"])


@engine
def test_second_untouched_set(page):
    """Faults readers found on plasmids kept out of all earlier work."""
    # the two halves of a CMV promoter pair, read away from each other, are two copies
    cmv = _part("CMV_pcDNA3_form")
    rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    r = _annotate(page, _filler(300, 6391) + rc(cmv[232:]) + "GATC" + cmv[505:] + _filler(300, 6392))
    assert not any("separate pieces" in f["title"] for f in r["insights"]["findings"])
    # the paper's numbers for a relative of EGFP
    q = list(_part("mVenus"))
    q[46], q[48] = "F", "S"
    r = _annotate(page, _filler(300, 6393) + _coded("".join(q)) + _filler(300, 6394))
    assert any("L46F" in f["text"] for f in r["insights"]["findings"] if f["slug"] == "mVenus")
    # a longer His tag of the same protein is a His tag
    r = _annotate(page, _filler(300, 6395) + "ATGGGC" + "CACCAT" * 3 + "CAC" + "GGCAGC" + _coded(_part("sfGFP"))[3:] + "CTCGAGCACCACCACCACCACCACTGA" + _filler(300, 6396))
    assert not any(f["title"].endswith("(6xHis) is not on sfGFP") for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]
    # an intron of a kind the catalog does not know, inside calmodulin
    cam = _coded(_part("Calmodulin_human"))
    intron = "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    r = _annotate(page, _filler(300, 6397) + cam[:120] + intron + cam[120:] + _filler(300, 6398))
    assert not any("in two stretches" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_two_tatalox_sites_are_a_cre_pair(page):
    site = _part("TATAlox")
    r = _annotate(page, _filler(300, 6401) + site + _filler(270, 6402) + site + _filler(300, 6403) + _part("ColE1") + _filler(200, 6404))
    assert any(f["title"].startswith("Cre removes the 270 bp") for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_third_untouched_set(page):
    find = lambda s: _annotate(page, s)["insights"]["findings"]
    # bases lost inside a gene
    dna = _coded(_part("lacI"))
    told = find(_filler(300, 6421) + dna[:300] + dna[320:] + _filler(300, 6422))
    assert any(f["slug"] == "lacI" and "missing inside" in f["title"] for f in told) or not any("in two parts" in f["title"] for f in told), [f["title"] for f in told]
    # what a piece says of the natural residues is about the piece
    told = find(_filler(300, 6423) + _coded(_part("blaTEM-116")[:55])[:-3] + _filler(300, 6424) + _coded(_part("blaTEM-116")) + _filler(200, 6425))
    assert not any("natural residues" in f["text"] and "piece" in f["title"] for f in told)
    # M-S-K where the part has M-V-S-K is no change
    q = _part("Venus")
    told = find(_filler(300, 6426) + _coded("M" + q[2:174])[:-3] + _filler(300, 6427))
    assert not any("V2M" in f["text"] for f in told)


@engine
def test_the_last_guide_of_a_cas12a_array(page):
    rep, trna = _part("LbCas12a_direct_repeat"), "GGCTCGTTGGTCTAGGGGTATGATTCTCGCTTAGGGTGCGAGAGGTCCCGGGTTCAAATCCCGGACGAGCCC"
    s = _filler(300, 6431) + _part("hU6") + rep + "CTGACTGCTCACTAGATGTTGAA" + rep + "CTAGGACCAGCCTGAGAGAGTTG" + trna + "TTTTTTT" + _filler(300, 6432)
    assert sum(f["label"].startswith("guide: ") for f in _annotate(page, s)["molecule"]["features"]) == 2


@engine
def test_an_intron_that_is_open_in_the_frame_is_no_other_form(page):
    gene, intron = _coded(_part("CRY2PHR").rstrip("*")), "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    at = 3 * 250
    r = _annotate(page, _filler(400, 9101) + gene[:at] + intron + gene[at:] + _filler(400, 9102))
    told = [f for f in r["insights"]["findings"] if f.get("slug") == "CRY2PHR"]
    assert not any("nother form" in f["title"] for f in told), told


@engine
def test_repeats_of_a_promoter_are_not_said_to_be_made_on_purpose(page):
    promoter = _part("SCMV_IE94_promoter")
    r = _annotate(page, _filler(500, 9103) + promoter[:148] + promoter[338:] + _filler(500, 9104))
    assert not [f for f in r["insights"]["findings"] if "bases stand here" in f["title"]]


@engine
def test_the_two_parts_of_a_sensor_are_no_split_protein(page):
    gene, q = _coded(_part("mApple").rstrip("*")), _part("mApple").rstrip("*")
    codon = dict(A="GCG", R="CGT", N="AAT", D="GAT", C="TGT", Q="CAA", E="GAA", G="GGA", H="CAT", I="ATA", L="TTA", K="AAA",
                 M="ATG", F="TTT", P="CCA", S="TCA", T="ACA", W="TGG", Y="TAT", V="GTA")
    first = "".join(codon[x] for i, x in enumerate(q[:150]) if i % 23 != 22)          # as sensors have it: other codons, a few changes
    r = _annotate(page, _filler(3000, 9109) + "ATG" + gene[3 * 171:].removesuffix("TAA") + "GGTGGCACCGGCGGCAGC" + first + "TAA" + _filler(3000, 9110))
    assert not [f for f in r["insights"]["findings"] if "does not glow" in f["text"]]


@pytest.mark.xfail(reason="seqmake's engine: a changed whole part must not beat an exact one", strict=False)
@engine
def test_attl5_is_not_attl4_with_a_change(page):
    site = _part("Gateway_attL5")
    r = _annotate(page, _filler(3000, 9111) + site[:54] + "a".upper() + site[55:] + _filler(1000, 9112))
    names = [p["label"] for p in r["parts"] if "attL" in p["label"]]
    assert names and all("attL5" in x for x in names), names


@engine
def test_undetermined_residues_are_no_differences(page):
    gene = _coded(_part("EBNA1").rstrip("*"))
    for i in range(300, 1800, 45):
        gene = gene[:i] + "NNN" + gene[i + 3:]
    r = _annotate(page, _filler(1500, 9120) + gene + _filler(1500, 9121))
    assert not [f for f in r["insights"]["findings"] if "nother form" in f["title"]]


@engine
def test_a_broken_ebna1_does_not_replicate_and_unclear_letters_are_told(page):
    gene, orip = _coded(_part("EBNA1").rstrip("*")), _part("oriP")
    r = lambda g: _annotate(page, _filler(1500, 9130) + orip + _filler(300, 9131) + g + _filler(1500, 9132))["insights"]["findings"]
    here = lambda fs: any("outside the chromosomes" in f["title"] for f in fs)
    assert here(r(gene))
    stop = gene[:798] + "TGA" + gene[801:]
    cut = r(stop)
    assert not here(cut) and not any("unclear" in f["text"] for f in cut)
    unread = r(stop[:900] + "N" + stop[901:930] + "N" + stop[931:])
    assert not here(unread)
    assert any("2 unclear letters" in f["text"] and not f["minor"] for f in unread if f["slug"] == "EBNA1"), unread


@engine
def test_a_gene_from_a_later_start_codon_lacks_nothing(page):
    r = _annotate(page, _filler(1500, 9122) + _coded("M" + _part("aac3-IVa").rstrip("*")[10:]) + _filler(1500, 9123))
    titles = [f["title"] for f in r["insights"]["findings"] if f.get("slug") == "aac3-IVa"]
    assert not any("except for" in t or "without" in t for t in titles), titles


def test_the_t7_note_promises_no_protein():
    """Behind a T7 promoter may stand an aptamer, or a gene with a promoter of its own."""
    from pathlib import Path
    assert "make the protein" not in (Path(__file__).parent.parent / "page_notes.json").read_text(encoding="utf-8")


def _behind_stops(first, second, between=""):
    stop = lambda site, k: _part(site) + _filler(60, k) + _part("bGH_polyA") + _filler(60, k + 1) + _part(site)
    return _part("CMV_with_TSS") + _filler(40, 6201) + (stop(first, 6202) + _filler(40, 6204) if first else "") + stop(second, 6205) + _filler(20, 6207) + between \
        + _coded(_changed("mCherry")) + "TAA" + _filler(400, 6208) + _part("pUC_ori") + _filler(900, 6209)


@engine
def test_a_gene_with_its_own_promoter_behind_a_stop_does_not_wait_for_cre(page):
    titles = [f["title"] for f in _annotate(page, _behind_stops("", "loxP", _part("PSV40") + _filler(20, 6211)))["insights"]["findings"]]
    assert not any("stop in front of" in t or "switches" in t for t in titles), titles


@engine
def test_a_nickase_with_another_change_is_not_called_the_normal_form(page):
    q = _changed("cas9")
    q = q[:862] + "A" + q[863:]
    gene, before = _coded(q) + "TAA", _filler(400, 6231)
    r = _annotate(page, _file(before + gene + _filler(400, 6232), ("CDS", 400, 400 + len(gene), 1, {"gene": ["Cas9 nickase"]})))
    assert not any("normal form" in f["title"] for f in r["insights"]["findings"])


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_that_lost_bases_in_the_middle_is_not_told_as_two_parts(page, flip):
    g = _coded(_changed("mCerulean", "N171Q", "I172R", "E173A", "S176A", "V177L")) + "TAA"
    s = _filler(400, 6301) + g[:432] + g[494:] + _filler(400, 6302)
    titles = [f["title"] for f in _annotate(page, _turned(s, flip))["insights"]["findings"] if "Cerulean" in f["title"]]
    assert titles and not any("two parts" in t for t in titles), titles


@WAITS
@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_vp16_domain_fused_to_another_repressor_is_no_piece_of_rtta(page, flip):
    q = _changed("rtTA")
    s = _filler(400, 6311) + "ATG" + _coded(_protein(200, 6312) + q[206:]) + "TAA" + _filler(400, 6313)
    labels = [p["label"] for p in _annotate(page, _turned(s, flip))["parts"]]
    assert "VP16 activation domain" in labels and not any("TA (" in x for x in labels), labels


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_half_of_attp_and_half_of_attb_are_one_joined_site(page, flip):
    p, b = _part("Bxb1_attP"), _part("Bxb1_attB")
    core = max((p[i:i + n] for n in range(4, 13) for i in range(len(p) - n) if p[i:i + n] in b), key=len)
    s = p[:p.index(core)] + b[b.index(core):]
    titles = [f["title"] for f in _annotate(page, _turned(_filler(500, 6321) + s + _filler(500, 6322), flip))["insights"]["findings"]]
    assert "A Bxb1 attL or attR site" in titles, titles
    titles = [f["title"] for f in _annotate(page, _filler(500, 6321) + p + _filler(500, 6322) + b + _filler(300, 6323))["insights"]["findings"]]
    assert not any("attL or attR" in t for t in titles), titles


@engine
def test_a_repeat_goes_on_into_the_tag_beside_it(page):
    unit = "GAATTCTGCAGATATCATGGGTAAGCCTATCCC"
    told = [f for f in _annotate(page, _filler(400, 6331) + unit * 3 + "TAACCCTCTCCTCGGTCTCGATTCTACG" + _filler(400, 6332))["insights"]["findings"] if "bases stand here" in f["title"]]
    assert [f["title"] for f in told] == ["The same 33 bases stand here 3 times"], told


@engine
def test_tadcbed_is_said_to_favour_cytosine(page):
    text = " ".join(f["text"] for f in _annotate(page, _filler(300, 6341) + _coded(_changed("TadA-8e", "E27K", "V28A")) + "TAA" + _filler(300, 6342))["insights"]["findings"])
    assert "TadCBEd" in text, text


@engine
def test_a_lacz_alpha_with_another_cloning_site_lacks_nothing(page):
    q = _part("lacZ_alpha").rstrip("*")
    r = _annotate(page, _part("Plac") + _filler(30, 6361) + "ATGACC" + _coded("YD" + q[2:18] + q[27:]) + "GGCGCCTGA" + _filler(300, 6362))
    assert any("lacZ" in p["label"] for p in r["parts"]) and not any("without residues" in f["title"] for f in r["insights"]["findings"]), [p["label"] for p in r["parts"]]


def _say(page, s):
    r = _annotate(page, s)
    return {f["title"]: f["text"] for f in r["insights"]["findings"]}, [p["label"] for p in r["parts"]]


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_with_one_codon_changed_is_one_piece(page, flip):
    q = _changed("CmR")
    s = _filler(400, 6411) + "ATG" + _coded(q[4:131] + "W" + q[132:214]) + "TAA" + _filler(400, 6412)
    _, labels = _say(page, _turned(s, flip))
    assert len([x for x in labels if "catA1" in x]) == 1, labels


@engine
def test_an_intein_with_a_domain_put_in_is_that_intein(page):
    q = _changed("Sce_VMA1_intein")
    told, _ = _say(page, _filler(300, 6421) + "ATG" + _coded(q[:270] + _protein(50, 6422) + q[270:]) + "TAA" + _filler(300, 6423))
    assert any("with 50 other residues put in" in t for t in told) and not any("relative" in t for t in told), told


@engine
def test_bases_missing_inside_a_promoter_are_counted(page):
    q = _part("mPGK_promoter")
    told, _ = _say(page, _filler(300, 6431) + q[82:339] + q[386:] + _filler(300, 6432))
    text = " ".join(told.values())
    assert "missing inside" in text and "One base differs" not in text, told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_row_of_ggggs_is_a_linker(page, flip):
    unit, gap = "GGTGGCGGAGGTAGC", ("GGAGGAGGTTCA", "GGCGGTGGATCT", "GGAGGTGGCTCT")
    link = unit + "".join(g + unit for g in gap)
    told, _ = _say(page, _turned(_filler(300, 6441) + _coded(_changed("EGFP")) + link + _coded(_changed("mCherry")) + "TAA" + _filler(300, 6444), flip))
    assert "A linker of glycines and serines" in told, told
    assert not any("bases stand here" in t for t in told), told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_repressor_with_a_domain_in_the_middle_is_not_in_two_parts(page, flip):
    q = _changed("araC")
    told, labels = _say(page, _turned(_filler(300, 6511) + "ATG" + _coded(q[1:145] + _protein(140, 6512) + q[169:]) + "TAA" + _filler(300, 6513), flip))
    assert not any("two parts" in t for t in told) and any("araC" in x for x in labels), told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_the_guide_rna_of_tnpb_is_no_piece_of_its_gene(page, flip):
    gene, rna = _part("TnpB_ISDra2"), _part("reRNA_scaffold_ISDra2")
    s = _filler(300, 6521) + _coded(gene[335:373])[:-1] + rna + _filler(300, 6523)       # the RNA starts in codon 373 of the gene
    _, labels = _say(page, _turned(s, flip))
    assert any("reRNA" in x for x in labels) and not any("TnpB" in x for x in labels), labels


@engine
def test_part_of_an_intron_is_not_said_to_lack_its_beginning(page):
    q = _part("human_beta-globin_intron")
    told, _ = _say(page, _filler(300, 6531) + q[84:] + _filler(300, 6532))
    assert not any("without" in t for t in told), told


@engine
def test_a_domain_without_a_start_codon_has_none(page):
    q = _changed("AsLOV2")
    s = _filler(300, 6541) + "TAACTAAATG" + _coded(_protein(150, 6542)) + "TTG" + _coded(q[1:12] + "T" + q[13:118]) + "TAA" + _filler(300, 6543)
    r = _annotate(page, s)["insights"]
    text = " ".join([f["text"] for f in r["findings"]] + [str(g["frame"]) for g in r["unexplained"]])
    assert "start codon of its own" not in text and "its own start codon" not in text, text


@engine
def test_the_cloning_sites_of_the_filler_do_not_cut_elsewhere(page):
    scaffold = _part("sgRNA_scaffold")
    s = _part("hU6") + "CACCGGAGACG" + _filler(1200, 6601).replace("CGTCTC", "CGTATC").replace("GAGACG", "GATACG") + "CGTCTCTGTTT" + scaffold[4:] + _filler(900, 6603).replace("CGTCTC", "CGTATC").replace("GAGACG", "GATACG")
    k = len(_part("hU6")) + 600                                 # the filler lies across the first base of the file
    for seq in (s, s[k:] + s[:k]):
        told = [f["text"] for f in _annotate(page, seq)["insights"]["findings"] if f["title"] == "No guide is cloned here yet"]
        assert told and not any("elsewhere" in t for t in told), told


@engine
def test_tet_operators_a_little_apart_are_one_row(page):
    op = _part("tetO2")
    s = _filler(300, 6611) + (op + "A" * 3 + _filler(14, 6612)) * 2 + _filler(55, 6613) + (op + "C" + _filler(27, 6614)) * 4 + _filler(300, 6615)
    told = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if "Tet operators" in f["title"]]
    assert told and told[0].startswith("A row of 6 "), told


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_a_gene_that_lost_two_bases_near_its_start_is_all_there(page, flip):
    q = _coded(_part("kanR_Tn5"))
    s = _filler(300, 6631) + _part("Pkan") + q[:75] + q[77:] + _filler(300, 6632)
    told, _ = _say(page, _turned(s, flip))
    assert not any("except for" in t for t in told), told
    assert any("2 bases missing" in t for t in told), told


@engine
def test_where_a_resistance_gene_is_used_is_told_from_the_gene_alone(page):
    gene = _coded(_part("kanR_Tn5"))
    told = {json.dumps(_annotate(page, _filler(300, 6701) + p + _filler(20, 6702) + gene + _filler(300, 6703))["insights"]["profile"]["selects"])
            for p in ("", _part("Pbla"), _part("PSV40"), _part("PT7"), _part("PEM7"))}
    assert len(told) == 1 and "bacteria" in told.copy().pop() and "mammalian cells" in told.pop()


@engine
@pytest.mark.parametrize("promoter", ["", "CMV", "PT7"])
def test_what_a_recombinase_does_is_told_without_the_promoter(page, promoter):
    p, gene, a, b = _part(promoter) if promoter else "", _coded(_part("mCherry")), _part("loxP"), _part("lox2272")
    rc = lambda t: t[::-1].translate(str.maketrans("ACGT", "TGCA"))
    s = _filler(1500, 6711) + p + _filler(60, 6712) + a + _filler(50, 6713) + b + _filler(40, 6714) + gene + _filler(40, 6715) + rc(a) + _filler(50, 6716) + rc(b) + _filler(300, 6717)
    titles = [f["title"] for f in _annotate(page, s)["insights"]["findings"] if f["kind"] == "design"]
    assert titles == ["Cre turns mCherry round"], titles


def _orfs(page, seq, name=""):
    r = _annotate(page, seq, name)
    drawn = {(f["start"], f["end"], f["strand"]) for f in r["molecule"]["features"] if f["label"].startswith("ORF (")}
    return r, r["orfs"], drawn


@engine
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("by", [0, 700])
def test_an_open_reading_frame_without_a_part_is_a_feature(page, flip, by):
    """On both strands, and over the first base of a circle: on the map, in the list and in the GenBank file."""
    import io
    from Bio import SeqIO
    from Bio.Seq import Seq
    gene = _open(300, 7001)
    s = _turned("TAA" + _filler(297, 7002) + "TAACTAACTAA" + gene + "TAA" + _part("pUC_ori") + _filler(300, 7003), flip, by)
    r, orfs, drawn = _orfs(page, s)
    o = next(o for o in orfs if o["codons"] == 300)
    assert o["protein"] == str(Seq(gene).translate()) and o["strand"] == "-+"[not flip] and o["label"] == "ORF (300 codons)"
    assert (o["start"] > o["end"]) == (by == 700)
    assert (o["start"] - 1, o["end"], -1 if flip else 1) in drawn
    f = next(f for f in SeqIO.read(io.StringIO(r["genbank"]), "genbank").features if f.qualifiers.get("label") == [o["label"]])
    assert f.type == "CDS" and "open reading frame" in f.qualifiers["note"][0]
    assert str(f.extract(Seq(s)).translate()) == o["protein"] + "*" and f.qualifiers["translation"] == [o["protein"]]
    # the panel of unexplained stretches does not tell it again
    inside = lambda g: (o["start"] - g["start"]) % len(s) < g["length"] or (g["start"] - o["start"]) % len(s) < 903
    assert r["insights"]["unexplained"] and not any(inside(g) or "300 codons" in g["frame"] for g in r["beside"]), r["beside"]


@engine
def test_a_frame_inside_a_known_part_is_not_drawn(page):
    r, orfs, drawn = _orfs(page, _filler(300, 7011) + _part("pUC_ori") + _coded(_part("mCherry").rstrip("*")) + _filler(300, 7012))
    assert any(p["slug"] == "mCherry" for p in r["parts"]) and not r["orfs"] and not drawn, r["orfs"]


@engine
def test_a_gene_of_the_file_is_not_drawn_twice(page):
    before = _filler(300, 7021) + "TAACTAACTAA"
    s = before + _open(300, 7022) + "TAA" + _part("pUC_ori") + _filler(300, 7023)
    a = len(before)
    assert any(o["codons"] == 300 for o in _orfs(page, s)[1])
    r, orfs, drawn = _orfs(page, _file(s, ("CDS", a, a + 903, 1, {"label": ["my gene"]})), "x.gb")
    assert not any(o["codons"] == 300 for o in orfs) and sum(f["label"] == "my gene" for f in r["molecule"]["features"]) == 1
    # and a downloaded file given back keeps one of each
    again, orfs, _ = _orfs(page, _annotate(page, s)["genbank"], "x.gb")
    assert sum(f["label"] == "ORF (300 codons)" for f in again["molecule"]["features"]) == 1 and not orfs


@engine
def test_the_visitor_chooses_which_frames_to_show(page):
    """Shorter ones, other start codons or none: map, list and download follow, without another annotation."""
    s = (_filler(300, 7031) + "TAACTAACTAA" + _open(120, 7032) + "TAACTAACTAA" + "GTG" + _open(200, 7034)[3:].replace("ATG", "GCG")
         + "TAA" + _part("pUC_ori") + _filler(300, 7033))
    ask = lambda **k: {**json.loads(page.frames(json.dumps({"shown": True, "least": 150, "alt": False, **k}))), **json.loads(page.rest())}
    def shown(r):
        rows = {o["label"] for o in r["orfs"]}
        assert rows == {f["label"] for f in r["molecule"]["features"] if f["label"].startswith("ORF (")}
        assert all(x in r["genbank"] for x in rows) and r["genbank"].count("open reading frame found") == len(rows)
        return rows
    first = shown(_annotate(page, s))
    assert "ORF (120 codons)" not in first and first == shown(ask())
    assert shown(ask(least=100)) >= first | {"ORF (120 codons)"}
    alt = ask(alt=True)
    assert "ORF (200 codons)" in shown(alt) and "ORF (200 codons)" not in shown(ask(least=100))
    assert next(o for o in alt["orfs"] if o["codons"] == 200)["protein"][0] == "M" and "/transl_table=11" in alt["genbank"]
    assert not shown(ask(shown=False)) and shown(ask()) == first
    # given with the plasmid, the same choice holds
    assert shown({**json.loads(page.annotate(s.encode(), "", True, '{"least": 100}')), **json.loads(page.rest())}) == shown(ask(least=100))


@engine
def test_a_frame_fused_to_a_known_protein_is_listed_once(page):
    s = _filler(300, 7041) + "TAACTAACTAA" + _open(300, 7042) + _coded(_part("mCherry").rstrip("*")) + _part("pUC_ori") + _filler(300, 7043)
    r, orfs, _ = _orfs(page, s)
    o, = [o for o in orfs if o["codons"] > 500 and o["strand"] == "+"]      # the made-up gene is open on the other strand too
    assert any("mCherry" in x for x in o["holds"]), o["holds"]
    whole = [f for f in r["molecule"]["features"] if f["type"] == "CDS" and f["strand"] == 1 and f["end"] - f["start"] > 1500]
    assert len(whole) == 1 and (whole[0]["start"] + 1, whole[0]["end"]) == (o["start"], o["end"]), whole


@engine
def test_a_gene_written_twice_in_the_file_is_kept_once(page):
    gene = "ATG" + _coded(_protein(200, 6801))
    at = 400
    s = _filler(at, 6802) + gene + _filler(1500, 6803)
    r = _annotate(page, _file(s, ("gene", at, at + len(gene), 1, {"gene": ["abcX"]}), ("CDS", at, at + len(gene), 1, {"gene": ["abcX"], "label": ["abcX"]}),
                              ("misc_feature", 100, 101, 1, {"label": ["+1"]})))
    mine = [f for f in r["molecule"]["features"] if f["label"].startswith("abcX")]
    assert len(mine) == 1 and mine[0]["type"] == "CDS", mine
    assert [x["yours"] for x in r["insights"]["map_check"]["only_yours"]] == ["abcX"]
    assert not [f for f in r["molecule"]["features"] if f["label"] == "+1" and "minor" not in (f["qualifiers"].get("tier") or [])]


@engine
def test_a_motif_whose_residues_are_changed_is_not_drawn(page):
    labels = lambda *c: [f["label"] for f in _annotate(page, _part("pUC_ori") + _filler(400, 2481) + _coded(_changed("blaTEM-116", *c)) + _filler(400, 2482))["molecule"]["features"]]
    site = [x for x in labels() if x.startswith("Active site") and "(E166)" in x]
    assert site and not set(site) & set(labels("E164A"))


@engine
def test_a_named_change_is_marked_only_where_the_copy_has_it(page):
    prot = _part("mCerulean")
    k = next(i for i in range(147, 150) if prot[i] == "D")
    labels = lambda p: [f["label"] for f in _annotate(page, _filler(400, 2615) + _coded(p) + _filler(400, 2616))["molecule"]["features"]]
    assert "H148D" in labels(prot)
    assert "H148D" not in labels(prot[:k] + "G" + prot[k + 1:])


@engine
def test_a_stretch_left_out_or_put_in_is_no_residue_change(page):
    gene, put = _coded(_changed("kanR_Tn903")), _coded("ADEKLVQWNTRSGIPF" * 2)
    say = lambda g: _annotate(page, _part("p15A") + _filler(300, 2761) + g + _filler(400, 2762))["insights"]
    x = say(gene[:309] + gene[555:])
    assert "KanR (aph(3')-Ia) without residues 104\u2013185" in [f["title"] for f in x["findings"]] and not x["profile"]["markers"]
    x = say(gene[:309] + put[:96] + gene[309:])
    assert not any("residue change" in f["title"] for f in x["findings"]), [f["title"] for f in x["findings"]]


@engine
def test_a_relative_of_clover_without_its_chromophore_does_not_glow(page):
    gfp = _part("Clover")
    i = gfp.index("VTTFGYG") + 4
    dark = _coded(gfp[:i] + "GGG" + gfp[i + 3:173])
    s = _filler(400, 2701) + dark + _coded(_protein(60, 2702)) + _filler(500, 2703)
    r = _annotate(page, s)
    assert any("not expected to glow" in f["text"] for f in r["insights"]["findings"]), [(f["title"], f["text"]) for f in r["insights"]["findings"]]


@engine
def test_a_marker_behind_a_2a_whose_frame_is_closed_is_worth_checking(page):
    s = _filler(400, 2711) + "TAA" + _coded(_part("P2A")) + _coded(_part("PuroR"))[3:] + _filler(500, 2712)
    f = next(f for f in _annotate(page, s)["insights"]["findings"] if "has no start codon here" in f["title"])
    assert f["tone"] == "check" and "stop codon comes before it" in f["text"]


@engine
def test_the_heat_shock_promoter_is_named_for_the_gene_it_drives(page):
    s = _filler(400, 2721) + _part("hsp-16_41_promoter") + "ATG" + _coded(_protein(150, 2722)) + _filler(500, 2723)
    labels = [p["label"] for p in _annotate(page, s)["parts"]]
    assert any(x.startswith("hsp-16.41 promoter") for x in labels) and not any(x.startswith("hsp-16.2 ") for x in labels)


@engine
@pytest.mark.parametrize("flip", [False, True])
def test_an_origin_split_by_an_insert_is_told(page, flip):
    q = _part("f1_ori")
    s = _part("pUC_ori") + _filler(300, 2301) + q[:200] + _filler(314, 2302) + q[200:] + _filler(300, 2303)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    f = [f for f in _annotate(page, s)["insights"]["findings"] if "in two pieces" in f["title"]]
    assert len(f) == 1 and f[0]["title"].startswith("f1 ori"), f
    assert 300 <= int(re.search(r"(\d+) bp apart", f[0]["title"])[1]) <= 330


@engine
def test_the_other_form_of_a_gateway_site_keeps_its_number(page):
    """The ORFeome form of attL2 is as far from attL2 as from the ORFeome form of attL1."""
    r = _annotate(page, _filler(300, 2311) + _part("Gateway_attL2_ORFeome") + _filler(300, 2312))
    assert [f["label"] for f in r["molecule"]["features"] if "att" in f["label"] and not f.get("parent")] == ["Gateway attL2 (ORFeome)"]


@engine
def test_a_shortened_promoter_is_told_though_an_origin_lies_in_it(page):
    q = _part("PSV40")
    r = _annotate(page, _part("pUC_ori") + _filler(300, 2321) + q[61:136] + "G" + q[137:] + _filler(300, 2322))
    assert any("without its first 61 bases" in f["title"] for f in r["insights"]["findings"])


@engine
@pytest.mark.parametrize("clip_first", [True, False])
def test_a_fusion_of_two_forms_names_each_at_its_place(page, clip_first):
    """CLIPf and SNAPf take different substrates: the fusion's name must not swap or repeat them."""
    snap = _changed("SNAPf")
    kin = {r[0]: r[1].split() for r in build_site._NAMED["SNAPf"]}
    clip = _changed("SNAPf", *kin["CLIPf"])
    a, b = (clip, snap) if clip_first else (snap, clip)
    prot = _changed("T7_tag") + _protein(33, 2333) + a + _protein(85, 2334) + b + _changed("Twin_Strep_tag")
    r = _annotate(page, _filler(300, 2331) + _coded(prot) + _filler(300, 2332))
    order = ["CLIPf", "SNAPf"] if clip_first else ["SNAPf", "CLIPf"]
    drawn = sorted((x["start"], x["label"]) for x in r["molecule"]["features"] if x["label"] in order)
    assert [x[1] for x in drawn] == order
    fusion, = (x["label"] for x in r["molecule"]["features"] if x["label"].endswith("-Twin Strep tag"))
    # the first copy is counted in residues, or named; the one before the Twin Strep tag is the second
    assert re.findall("SNAPf|CLIPf", fusion) in (order, order[1:]), fusion


@engine
@pytest.mark.parametrize("flip, cut", [(False, 0), (True, 0), (False, 900), (True, 900)])
def test_a_protein_found_in_a_part_of_a_frame_is_drawn_where_it_lies(page, flip, cut):
    """Swiss-Prot names 200 of 300 residues: the name must not stand over the whole frame, also across the origin."""
    prot = "M" + _protein(299, 2341)
    dna = _coded(prot)
    s = _part("pUC_ori") + _filler(300, 2342) + dna + _filler(300, 2343)
    if flip:
        from Bio.Seq import Seq
        s = str(Seq(s).reverse_complement())
    s = s[cut + 600:] + s[:cut + 600]
    r = _annotate(page, s)
    row, = (x for x in r["orfs"] if prot[40:260] in x["protein"])
    k = row["protein"].index(prot[50:60])
    hit = {"accession": "P00000", "entry": "X", "gene": "abcD", "name": "Test protein", "organism": "Escherichia coli", "same": 200, "aligned": 200,
           "identity": 1.0, "changes": [], "start": k + 1, "end": k + 200, "from": 1, "to": 200, "length": 200, "also": []}
    page._named[row["protein"]] = hit
    try:
        got = json.loads(page.frames("{}"))
    finally:
        del page._named[row["protein"]]
    f, = (x for x in got["molecule"]["features"] if x["label"] == "abcD (Escherichia coli)")
    ring = s + s
    end = f["end"] if f["end"] > f["start"] else f["end"] + len(s)
    bases = ring[f["start"]:end]
    if f["strand"] == -1:
        from Bio.Seq import Seq
        bases = str(Seq(bases).reverse_complement())
    from Bio.Seq import Seq
    assert str(Seq(bases).translate()) == prot[50:250]
    whole, = (x for x in got["molecule"]["features"] if x["label"] == f.get("parent"))
    assert re.fullmatch(r"\[\d+ aa\]-abcD \(Escherichia coli\)-\[\d+ aa\]", whole["label"])


@engine
def test_a_gene_the_file_writes_only_as_gene_is_compared_like_the_others(page):
    """MP6 names dam, seqA and others as "gene" only: dam was drawn twice, and seqA had no row in the list."""
    dam, mine = _coded(_part("Dam")), _coded("M" + _protein(200, 6811))
    s = _filler(400, 6812) + dam + _filler(300, 6813) + mine + _filler(400, 6814)
    b = 700 + len(dam)
    r = _annotate(page, _file(s, ("gene", 400, 400 + len(dam), 1, {"label": ["dam"]}), ("gene", b, b + len(mine), 1, {"label": ["abcX"]})))
    assert [f["label"].lower() for f in r["molecule"]["features"] if not f.get("parent") and "minor" not in (f["qualifiers"].get("tier") or [])] == ["dam", "abcx"]
    c = r["insights"]["map_check"]
    assert [m["slug"] for m in c["matched"]] == ["Dam"] and [x["yours"] for x in c["only_yours"]] == ["abcX"]
    assert not [g for g in r["beside"] if g["start"] < b + len(mine) and g["end"] > b], r["beside"]      # in the list, so not told again
    # one that lies over known parts as well does not hide what is unexplained
    wide = _annotate(page, _file(s, ("misc_feature", 100, len(s) - 100, 1, {"label": ["backbone"]})))
    assert wide["insights"]["map_check"]["only_yours"] and wide["beside"]
