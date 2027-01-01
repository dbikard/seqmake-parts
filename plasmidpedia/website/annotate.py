"""The annotation page: its scripts, the engine and the parts it compares a plasmid with, ready for the browser."""
from __future__ import annotations

import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from plasmidpedia.model import residue_numbering
from plasmidpedia.model.part_format import as_list, is_protein
from plasmidpedia.model.part_types import HOSTS
from plasmidpedia.parts import genbank_file, read_part
from plasmidpedia.paths import ANNOTATE, ASSETS, DATA
from plasmidpedia.website import fetch_pyodide
from plasmidpedia.website.fetch_proteins import VERSION as PROTEINS_VERSION
from plasmidpedia.website.fetch_pyodide import VERSION as PYODIDE_VERSION
from plasmidpedia.website.fetch_pyodide import compile_archive
from plasmidpedia.website.layout import E, page, tlabel
from plasmidpedia.website.statements import copy_numbers
from plasmidpedia.website.stories import common_name, load_stories, public_story

ENGINE = ASSETS / "annotate"        # the annotation engine, a wheel seqmake publishes (plasmidpedia vendor-engine)


def catalog_bundle(manifest: dict) -> dict:
    """The catalog the page annotates against: every part's GenBank file (stored
    ready to use, :func:`prepared`), and what the page says of each part."""
    files = {}
    for p in manifest["parts"]:
        gb = genbank_file(p["slug"])
        files[gb.name] = gb.read_text(encoding="utf-8")
    rel = manifest.get("release") or {}
    return {"release": rel.get("version") if isinstance(rel, dict) else rel, "files": files,
            "parts": {p["slug"]: part_card(p) for p in manifest["parts"]},
            "stories": [public_story(s) for s in load_stories()]}


def prepared(files: dict[str, str], wheel: Path) -> bytes:
    """The parts as the engine in ``wheel`` holds them (plasmidpedia/website/prepare_catalog.py),
    made in a process of its own: the wheel is the one the page runs, whatever is installed here."""
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in files.items():
            Path(tmp, name).write_text(text, encoding="utf-8")
        done, engine = Path(tmp, "parts.gz"), Path(tmp, "engine")
        zipfile.ZipFile(wheel).extractall(engine)       # a wheel is not importable as it is: Python would quietly take an installed engine
        subprocess.run([sys.executable, "-W", "ignore", str(Path(__file__).with_name("prepare_catalog.py")), tmp, str(done)],
                       check=True, env={**os.environ, "PYTHONPATH": str(engine)})
        return done.read_bytes()


def first_sentence(text: str, limit: int = 220) -> str:
    text = " ".join((text or "").split())
    # a full stop after an abbreviation or an initial does not end a sentence
    m = re.match(r"(.+?(?<!et al)(?<!\be\.g)(?<!\bi\.e)(?<!\bvs)(?<!\bcf)(?<!\bca)(?<!\b[A-Z])[.!?])(\s|$)", text)
    s = m.group(1) if m else text
    return s if len(s) <= limit else s[:limit - 1].rsplit(" ", 1)[0] + "…"


def subfeature_notes(records: list[dict]) -> dict[str, dict[str, str]]:
    """What each part says of its sub-features, for the annotate page: part -> name -> note. A name that
    stands for several copies with different notes is left out: the page could not tell them apart."""
    out: dict[str, dict[str, str]] = {}
    for part in records:
        notes: dict[str, set[str]] = {}
        for x in part.get("features", []):
            said = " ".join(as_list(x.get("note")))
            notes.setdefault(x["name"], set()).add(f"{said} {residue_numbering.missing(part, x['name'], x['start'], x['end'], said)}".strip())
        for x in part.get("uniprot_features", []):
            notes.setdefault(x["name"], set()).add(residue_numbering.explained(part, x["name"], x["start"], x["end"]))
        if kept := {k: next(iter(v)) for k, v in notes.items() if len(v) == 1 and any(v)}:
            out[part["slug"]] = kept
    return out


def page_notes(slug: str) -> dict:
    """What data/page_notes.json holds on a part: its known forms."""
    if not _NOTES:
        _NOTES.update(json.loads((DATA / "page_notes.json").read_text(encoding="utf-8")))
    found = {"forms": _NOTES["forms"].get(slug),
             "lacks": _NOTES["auxotrophs"].get(slug)}
    if not _NAMED:
        for name, p in json.loads((DATA / "named_proteins.json").read_text(encoding="utf-8"))["proteins"].items():
            _NAMED.setdefault(p["part"], []).append([name, " ".join(p["changes"]), p["url"]])
        for name, p in _NOTES["named"].items():
            name, what = p.get("name", name), p.get("what", "")
            _NAMED.setdefault(p["part"], []).append([name, " ".join(p["changes"]), p["url"], what])
            if p["part"] == "cas9":     # the same variant as a nickase or without any cut
                for base, dead in (("nCas9_D10A", "D10A"), ("nCas9_H840A", "H840A"), ("dCas9", "D10A, H840A")):
                    _NAMED.setdefault(base, []).append([f"{name} ({dead})", " ".join(p["changes"]), p["url"], what if "PAM" in what else ""])
    found["relatives"] = _NAMED.get(slug)
    if counted := residue_numbering.ranges(part := read_part(slug)):
        found["numbering"], found["scheme"] = [[a, b, -o] for a, b, o in counted], residue_numbering.scheme(part)
    found["met"] = is_protein(part) and part["sequence"][0] == "M"
    return {k: v for k, v in found.items() if v}


_NOTES: dict = {}
_NAMED: dict = {}


def part_card(p: dict) -> dict:
    """What the annotate page shows when a visitor points at a part: its common
    names and the facts that say what it is."""
    syn = [s for s in (p.get("synonyms") or []) if s != p["name"]]
    length = p["length"]
    coding = p["genbank_type"] in ("CDS", "protein_domain")
    return {"name": p["name"], "synonyms": syn[:6], "all_names": syn, "type": tlabel(p),
            "bp": length * (3 if is_protein(p) else 1),
            "genbank_type": p["genbank_type"], "coding": coding,
            "part_type": p["type"], "mcs": p["role"] == "SO:0001954" or p["slug"].startswith("MCS_"),
            "marker": p.get("marker") or "", **page_notes(p["slug"]),
            "common": common_name(p), "hosts": annotate_hosts(p.get("hosts") or []),
            "copies": copy_numbers(p),
            "about": first_sentence(p.get("description", ""))}


def annotate_hosts(hosts: list[str]) -> list[str]:
    """``hosts`` as the annotation page reasons with them: E. coli and the top groups.
    A narrower bacterial group (Pseudomonas, Bacillus...) counts as its broader one."""
    vocab = HOSTS
    return list(dict.fromkeys(
        "bacteria" if h != "e_coli" and (vocab.get(h) or {}).get("broader") == "bacteria" else h
        for h in hosts))


def build_annotate(out: Path, manifest: dict) -> int:
    """Write site/annotate/: the page, its script and worker, the engine wheel, the
    catalog bundle and the example. Returns the number of parts in the bundle."""
    meta = json.loads((ENGINE / "seqmake-annotate.version.json").read_text(encoding="utf-8"))
    d = out / "annotate"
    d.mkdir(parents=True)
    for name in ("worker.js", "sw.js", "example-pUC19.fasta"):
        shutil.copyfile(ANNOTATE / name, d / name)
    # the modules of the page name each other, so they are served together, in a folder named by what they hold
    modules = sorted((ANNOTATE / "page").glob("*.js"))
    page_dir = f"page/{hashlib.sha256(b''.join(f.read_bytes() for f in modules)).hexdigest()[:12]}"
    (d / page_dir).mkdir(parents=True)
    for f in modules:
        shutil.copyfile(f, d / page_dir / f.name)
    # The wheel's version moves only at a seqmake release, so its URL names the
    # commit it was built from, and the bundle's names its content: a new build
    # never reaches a visitor as a stale cached copy under the same URL.
    wheel_rel = f"wheels/{meta['commit'][:12]}/{meta['wheel']}"
    (d / wheel_rel).parent.mkdir(parents=True)
    # served compiled: the browser would otherwise compile the source at every visit
    (d / wheel_rel).write_bytes(compile_archive((ENGINE / meta["wheel"]).read_bytes()))
    bundle = catalog_bundle(manifest)
    files, named = bundle.pop("files"), lambda stem, body, ext: f"{stem}-{hashlib.sha256(body).hexdigest()[:12]}.{ext}"
    text = json.dumps(bundle, separators=(",", ":")).encode()
    bundle_rel = named("catalog", text, "json")
    (d / bundle_rel).write_bytes(text)
    parts = prepared(files, ENGINE / meta["wheel"])
    parts_rel = named("parts", parts, "gz")
    (d / parts_rel).write_bytes(parts)
    # the page's own Python, compiled, in one file
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for f in sorted(ANNOTATE.glob("*.py")):
            z.writestr(zipfile.ZipInfo(f.name, (1980, 1, 1, 0, 0, 0)), f.read_bytes())
    code = compile_archive(buf.getvalue())
    code_rel = named("page", code, "zip")
    (d / code_rel).write_bytes(code)
    (d / "config.json").write_text(json.dumps({
        "pyodide_dir": "../pyodide/", "wheel": wheel_rel, "bytes": 22_000_000,
        "proteins": f"../proteins/{PROTEINS_VERSION}/", "catalog": bundle_rel, "parts": parts_rel, "code": code_rel}, indent=1) + "\n", encoding="utf-8")
    # the offline cache is per build: anything that changes what it holds renames it
    own = [*modules, d / "worker.js", d / "sw.js", *sorted((out / "assets").glob("*.*"))]
    build = hashlib.sha256(b"".join(f.read_bytes() for f in own) + (d / "config.json").read_bytes() + Path(fetch_pyodide.__file__).read_bytes()
                           + PYODIDE_VERSION.encode()).hexdigest()[:12]
    sw = (d / "sw.js").read_text(encoding="utf-8")
    sw = sw.replace("{{BUILD}}", build).replace("{{PYODIDE}}", PYODIDE_VERSION)
    (d / "sw.js").write_text(sw.replace("{{PAGE_FILES}}", " ".join(f"{page_dir}/{f.name}" for f in modules)), encoding="utf-8")
    rel = bundle["release"]
    engine_version = meta["wheel"].split("-")[1]
    body = (ANNOTATE / "index.html").read_text(encoding="utf-8")
    for k, v in {
        "{{N_PARTS}}": str(len(files)),
        "{{PAGE_SCRIPT}}": f"{page_dir}/main.js",
        "{{WHEEL}}": E(wheel_rel),
        "{{ENGINE_VERSION}}": E(engine_version),
        "{{ENGINE_COMMIT}}": E(meta["commit"][:8]),
        "{{CATALOG_VERSION}}": E(f"release {rel}" if rel else "as of this build"),
        "{{PYODIDE_VERSION}}": PYODIDE_VERSION,
    }.items():
        body = body.replace(k, v)
    if "{{" in body:
        raise SystemExit("annotate/index.html: unfilled placeholder " + body[body.index("{{"):][:40])
    (d / "index.html").write_text(page(
        "Annotate a plasmid", "Annotate your own plasmid in the browser: a map of its parts, what they do and where they came from. "
        "The sequence stays on your computer.", body, "../", here="annotate"), encoding="utf-8")
    return len(files)
