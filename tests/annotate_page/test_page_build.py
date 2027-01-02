"""Vendored engine wheel, site build, Pyodide closure, I/O formats, and downloads."""

import gzip
import hashlib
import io
import json
import pickle
import re
import sys
import zipfile
from pathlib import Path

import pytest

from helpers import _IUPAC_RE, EXAMPLE, PUC19, ROOT, SIDECAR, WHEEL_DIR, _annotate, _coded, _filler, _part, engine
from plasmidpedia import paths
from plasmidpedia.parts import genbank_file, part_files
from plasmidpedia.paths import BUILT
from plasmidpedia.website import annotate, layout
from plasmidpedia.website.fetch_pyodide import closure


def test_wheel_sidecar_has_provenance_and_matches_the_wheel():
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    for k in ("source", "wheel", "version", "commit", "built", "sha256"):
        assert meta.get(k), f"sidecar is missing '{k}'"
    wheel = WHEEL_DIR / meta["wheel"]
    assert hashlib.sha256(wheel.read_bytes()).hexdigest() == meta["sha256"], (
        "the vendored wheel does not match its sidecar: re-run plasmidpedia/maintain/vendor_engine.py")
    assert sorted(p.name for p in WHEEL_DIR.glob("*.whl")) == [meta["wheel"]]


@engine
def test_the_installed_engine_is_the_one_the_page_ships():
    """These tests mean nothing on another engine: pip install --force-reinstall --no-deps website/assets/annotate/*.whl"""
    import seqmake.annotate as installed
    root = Path(installed.__file__).parents[2]
    with zipfile.ZipFile(next(WHEEL_DIR.glob("*.whl"))) as z:
        other = [n for n in z.namelist() if n.endswith(".py") and (not (root / n).exists() or (root / n).read_bytes() != z.read(n))]
    assert not other, other


def test_build_annotate_writes_a_complete_page(tmp_path):
    manifest = json.loads((BUILT / "catalog.json").read_text(encoding="utf-8"))
    n = annotate.build_annotate(tmp_path, manifest)
    d = tmp_path / "annotate"
    cfg = json.loads((d / "config.json").read_text(encoding="utf-8"))
    assert (d / cfg["wheel"]).exists() and cfg["pyodide_dir"] == "../pyodide/"
    # cache-safe URLs: the wheel's names its commit, the bundle's its content
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    assert cfg["wheel"] == f"wheels/{meta['commit'][:12]}/{meta['wheel']}"
    assert re.fullmatch(r"catalog-[0-9a-f]{12}\.json", cfg["catalog"])
    bundle = json.loads((d / cfg["catalog"]).read_text(encoding="utf-8"))
    assert len(bundle["parts"]) == n == manifest["n_parts"] and "files" not in bundle
    # the parts, ready to use, and the page's compiled Python: also named by their content
    assert re.fullmatch(r"parts-[0-9a-f]{12}\.gz", cfg["parts"]) and re.fullmatch(r"page-[0-9a-f]{12}\.zip", cfg["code"])
    code = set(zipfile.ZipFile(d / cfg["code"]).namelist())
    assert code == {f.name + "c" for f in paths.ANNOTATE.glob("*.py")} and "annotate_page.pyc" in code
    page = (d / "index.html").read_text(encoding="utf-8")
    assert "{{" not in page and f"{n:,} parts" in page
    for f in ("worker.js", "sw.js", "example-pUC19.fasta"):
        assert (d / f).exists()
    # every module of the page is served, and kept for a visit without a connection
    worker = (d / "sw.js").read_text(encoding="utf-8")
    script = re.search(r'<script type="module" src="(page/[0-9a-f]{12})/main\.js">', page)
    assert "{{" not in worker and script
    for f in (paths.ANNOTATE / "page").glob("*.js"):
        assert (d / script[1] / f.name).exists() and f"{script[1]}/{f.name}" in worker
    assert 'href="../annotate/"' in page   # the masthead links the page from the site root
    # every request stays on the site: no http(s) script, stylesheet or font
    assert "googleapis" not in page and "cdn." not in page
    assert "cdn." not in (d / "worker.js").read_text(encoding="utf-8")


def test_index_and_part_pages_link_the_annotate_page():
    assert 'href="annotate/">Annotate</a>' in layout.header("", home=True)
    assert 'href="../../annotate/">Annotate</a>' in layout.header("../../")


def test_pyodide_closure_follows_dependencies():
    lock = {"packages": {
        "biopython": {"depends": ["numpy"]}, "numpy": {"depends": []},
        "pydantic": {"depends": ["typing-extensions"]},
        "typing-extensions": {"depends": []}, "micropip": {"depends": []}}}
    assert closure(lock) == ["biopython", "numpy"]            # the page needs no more than these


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
def test_read_input_decodes_utf16_with_bom_and_refuses_other_null_bytes(page):
    fasta = ">utf16_demo\r\nACGTACGT\r\n"
    for enc in ("utf-16", "utf-16-le", "utf-16-be"):
        raw = fasta.encode(enc) if enc == "utf-16" else ("\ufeff" + fasta).encode(enc)
        assert b"\x00" in raw
        rec, notes, known = page.read_input(raw, "saved_from_windows.fasta")
        assert str(rec.seq) == "ACGTACGT" and not known and not notes

    gb_utf16 = (
        "LOCUS       demo          8 bp    DNA     circular SYN 01-JAN-2026\r\n"
        "ORIGIN\r\n        1 acgtacgt\r\n//\r\n"
    ).encode("utf-16")
    rec_gb, _, known_gb = page.read_input(gb_utf16, "demo.gb")
    assert known_gb and str(rec_gb.seq) == "ACGTACGT"

    for bad_binary in (
        b"ACGT\x00ACGT",
        b">no_bom_utf16\x00\n\x00A\x00C\x00G\x00T\x00",
        b"\xff\xfe\x00\x00A\x00\x00\x00",  # UTF-32 LE starts with FF FE 00 00
        b"\xff\xfeA",  # truncated odd-byte UTF-16
    ):
        with pytest.raises(page.InputError, match="not a sequence file"):
            page.read_input(bad_binary, "binary.dat")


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


@engine
def test_the_prepared_catalog_is_the_catalog(page):
    """What the browser reads back is what the engine reads from the part files, to the last field."""
    files = annotate.catalog_bundle(json.loads((BUILT / "catalog.json").read_text(encoding="utf-8")))["files"]
    meta = json.loads(SIDECAR.read_text(encoding="utf-8"))
    parts = pickle.loads(gzip.decompress(annotate.prepared(files, SIDECAR.parent / meta["wheel"])))
    assert parts == page._catalog and len(parts) == len(files)


@engine
def test_puc19_restriction_sites(page):
    """The page passes the engine's scan to the widget, less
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
def test_fasta_is_read_without_biopythons_file_formats(page):
    """They take a while to load in the browser, and most visitors bring FASTA or bare bases."""
    r = lambda t: page.read_input(t.encode(), "")
    rec, notes, _ = r(">one of two\r\nACGT acgt\r\nNN\n\n>two\nGG\n")
    assert str(rec.seq) == "ACGTACGTNN" and rec.name == "one" and "2 sequences" in notes[0]
    with pytest.raises(page.InputError, match="empty"):
        r(">nothing here\n")
    assert not re.search(r"(?m)^(from Bio import SeqIO|import Bio.SeqIO)", (ROOT / "website/annotate/annotate_page.py").read_text(encoding="utf-8"))


@engine
def test_download_carries_common_names(page):
    r = _annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)
    import io

    from Bio import SeqIO
    rec = SeqIO.read(io.StringIO(r["genbank"]), "genbank")
    pbla = next(f for f in rec.features if f.qualifiers.get("label") == ["Pbla"])
    assert "AmpR promoter" in pbla.qualifiers.get("synonym", [])


@engine
def test_the_download_says_that_a_piece_of_a_gene_is_a_piece(page):
    """A reader of the file alone took a leftover of a resistance gene, listed with all its names, for a working one."""
    end = ("GATCTTCCTTCAGGTTATGACCATCTGTGCCAGTTCGTAATGTCTGGTCAACTTTCCGACTCTGAGAAACTTCTGGAATCG"
           "CTAGAGAATTTCTGGAATGGGATTCAGGAGTGGACAGAACGACACGGATATATAGTGGATGTGTCAAAACGCATACCATTT")      # the last 162 bases of aadD1
    r = _annotate(page, (">x\n" + "ACGGTTCATG" * 20 + end + "GGATTCACCA" * 20).encode(), "x.fasta")
    import io

    from Bio import SeqIO
    f = next(f for f in SeqIO.read(io.StringIO(r["genbank"]), "genbank").features if f.qualifiers["label"][0].startswith("aadD1"))
    assert f.qualifiers["note"] == ["Fragment of aadD1: positions 598-759 of 759. Not the whole part."]
    assert "synonym" not in f.qualifiers


@engine
def test_the_download_says_what_a_whole_part_is(page):
    """In one sentence, for a person or an agent with the file alone; never on a changed part."""
    import io

    from Bio import SeqIO
    fs = list(SeqIO.read(io.StringIO(_annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)["genbank"]), "genbank").features)
    pbla = next(f for f in fs if f.qualifiers["label"][0] == "Pbla")
    assert " ".join(pbla.qualifiers["note"][0].split()) == page._cards["Pbla"]["about"]
    gene = next(f for f in fs if f.qualifiers["label"][0] == "blaTEM-116")
    assert page._cards["blaTEM-116"]["about"] in " ".join(gene.qualifiers["note"]).replace("  ", " ")
    from Bio.Seq import Seq
    start = "ATGAGTATTCAACATTTCCG"
    s = PUC19 if start in PUC19 * 2 else str(Seq(PUC19).reverse_complement())
    s = (s * 2)[(s * 2).index(start) - 100:][:len(s)]
    assert s[100 + 3 * 163:][:3] in ("GAA", "GAG")
    changed = s[:100 + 3 * 163] + "AAA" + s[103 + 3 * 163:]
    fs = SeqIO.read(io.StringIO(_annotate(page, changed)["genbank"]), "genbank").features
    gene = next(f for f in fs if f.qualifiers["label"][0].startswith("blaTEM") and f.type == "CDS")
    assert gene.qualifiers["label"][0] != "blaTEM-116"
    assert page._cards["blaTEM-116"]["about"] not in " ".join(gene.qualifiers.get("note", []))


@engine
def test_view_features_carry_common_names_for_the_hover_card(page):
    r = _annotate(page, EXAMPLE.read_bytes(), EXAMPLE.name)
    pbla = next(f for f in r["molecule"]["features"] if f["label"] == "Pbla")
    assert "AmpR promoter" in pbla["qualifiers"]["synonym"]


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

    from plasmidpedia.website.fetch_pyodide import UNUSED
    code = ("import sys, json; sys.path.insert(0, sys.argv[1]); import annotate_page as A; "
            "A.init(sys.argv[2]); A.annotate(open(sys.argv[3], 'rb').read(), 'a.fasta'); "
            "A.annotate(b'\\x09bad', 'a.dna'); print(json.dumps(sorted(sys.modules)))")
    d = Path(page._catalog[0].path).parent if hasattr(page._catalog[0], "path") else None
    if d is None:
        import tempfile
        d = Path(tempfile.mkdtemp())
        src = genbank_file("PT7")
        (d / "PT7.gb").write_text(src.read_text(encoding="utf-8"), encoding="utf-8")
    out = subprocess.run([sys.executable, "-W", "ignore", "-c", code,
                          str(ROOT / "website" / "annotate"), str(d), str(EXAMPLE)],
                         capture_output=True, text=True, check=True).stdout
    loaded = {m.replace(".", "/") + "/" for m in json.loads(out.splitlines()[-1])}
    third_party = tuple(u for u in UNUSED if u.startswith(("Bio", "numpy", "pydantic")) and u.endswith("/"))
    assert not [m for m in loaded if m.startswith(third_party)]


def test_compiled_archives_are_deterministic_and_keep_the_modules():
    import io
    import zipfile

    from plasmidpedia.website.fetch_pyodide import compile_archive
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


def test_page_notes_name_parts_and_sources_that_exist():
    notes = json.loads((ROOT / "data" / "page_notes.json").read_text(encoding="utf-8"))
    slugs = {f.stem for f in part_files()}
    assert set(notes["forms"]) <= slugs


def test_no_name_in_the_page_code_is_undefined():
    """A name that is used and never imported only fails on the rare plasmid that reaches the line."""
    import ast
    import builtins
    for f in sorted((ROOT / "website" / "annotate").glob("*.py")):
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
def test_copies_pieces_tags_and_introns_are_told_apart(page):
    # the two halves of a CMV promoter pair, read away from each other, are two copies
    cmv = _part("CMV_pcDNA3_form")
    rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    r = _annotate(page, _filler(300, 6391) + rc(cmv[232:]) + "GATC" + cmv[505:] + _filler(300, 6392))
    assert [f["title"] for f in r["insights"]["findings"]] == ["CMV promoter (CMV (pcDNA3 form)) without its first 231 bases",
                                                               "Matches part of CMV promoter (CMV (pcDNA3 form))"]
    # the paper's numbers for a relative of EGFP
    q = list(_part("mVenus"))
    q[46], q[48] = "F", "S"
    r = _annotate(page, _filler(300, 6393) + _coded("".join(q)) + _filler(300, 6394))
    assert any("L47F" in f["text"] for f in r["insights"]["findings"] if f["slug"] == "mVenus")
    # a longer His tag of the same protein is a His tag
    r = _annotate(page, _filler(300, 6395) + "ATGGGC" + "CACCAT" * 3 + "CAC" + "GGCAGC" + _coded(_part("sfGFP"))[3:] + "CTCGAGCACCACCACCACCACCACTGA" + _filler(300, 6396))
    assert not any(f["title"].endswith("(6xHis) is not on sfGFP") for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]
    # an intron of a kind the catalog does not know, inside calmodulin
    cam = _coded(_part("Calmodulin_human"))
    intron = "GTAAGTTTAAACATATATATACTAACTAACCCTGATTATTTAAATTTTCAG"
    r = _annotate(page, _filler(300, 6397) + cam[:120] + intron + cam[120:] + _filler(300, 6398))
    assert not any("in two stretches" in f["title"] for f in r["insights"]["findings"]), [f["title"] for f in r["insights"]["findings"]]


@engine
def test_losses_and_starts_of_genes_are_told_as_what_they_are(page):
    find = lambda s: _annotate(page, s)["insights"]["findings"]
    # bases lost inside a gene
    dna = _coded(_part("lacI"))
    told = find(_filler(300, 6421) + dna[:300] + dna[320:] + _filler(300, 6422))
    assert any(f["slug"] == "lacI" and "missing inside" in f["title"] for f in told) or not any("in two parts" in f["title"] for f in told), [f["title"] for f in told]
    # M-S-K where the part has M-V-S-K is no change
    q = _part("Venus")
    told = find(_filler(300, 6426) + _coded("M" + q[2:174])[:-3] + _filler(300, 6427))
    assert not any("V2M" in f["text"] for f in told)


def test_the_page_infers_no_function(page):
    """It lists features and measures them. What a recombinase would do, which strain or host a plasmid needs and
    what selects for it are not said, though every part for it is here."""
    lox = _part("loxP")
    s = (_filler(300, 9501) + lox + _coded(_part("mCherry")) + lox + _filler(200, 9502) + _part("R6Kgamma_ori") + _filler(200, 9503) + _part("pSa_ori")
         + _filler(200, 9504) + _coded(_part("ccdB")) + _filler(200, 9505) + _part("PT7") + _filler(300, 9506) + _part("T7_terminator") + _coded(_part("kanR_Tn5"))
         + _filler(200, 9507) + _part("hU6") + "GGGTCTTCGAGAAGACCT" + _part("sgRNA_scaffold") + _filler(300, 9508))
    r = _annotate(page, s)["insights"]
    assert set(r["profile"]) == {"origins", "copies", "markers"}
    said = " ".join(f"{f['title']} {f['text']}" for f in r["findings"])
    assert not re.search(r"Cre |removes|strain|pSoup|pir\+|Replicates|[Ww]orth checking|[Gg]row|is cloned", said), said
