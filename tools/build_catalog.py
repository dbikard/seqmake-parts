#!/usr/bin/env python3
"""Build the catalog manifest (catalog.json), the agent layer projected from it
(index.json, llms.txt) and the per-part downloads from the GenBank parts in
``parts/``. The website itself is built from these by ``build_site.py``.

The manifest is built with BioPython alone; the per-part RDF download uses
``rdflib`` via ``build_rdf`` (lazy-imported).
A part is one ``.gb`` file (a single main feature with no ``/parent`` qualifier,
plus optional sub-features carrying ``/parent``) and an optional sibling
``<stem>.md`` documentation page.

Usage:
    python tools/build_catalog.py            # writes catalog.json, index.json, llms.txt, docs/parts/files/
"""
from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from part_types import PART_TYPES  # noqa: E402
from part_json import is_sourced  # noqa: E402
from so_terms import SO_NAMES, so_for  # noqa: E402

SCHEMA_VERSION = "1.0"

ROOT = Path(__file__).resolve().parent.parent
PARTS_DIR = ROOT / "parts"
# Parts are split by curation status: ``validated`` parts carry a ``.md``
# documentation page; ``candidate`` parts await one. Both are published to the
# website.
VALIDATED_DIR = PARTS_DIR / "validated"
CANDIDATE_DIR = PARTS_DIR / "candidate"
# The per-part downloads (.gb / .json / .fasta / .ttl), which build_site.py
# copies into the site.
FILES_DIR = ROOT / "docs" / "parts" / "files"
# Collections group RELATED parts across types. Membership is self-declared on
# each part via a /collection qualifier on its main feature; collections.json
# supplies each collection's display name, source and references only.
COLLECTIONS_FILE = ROOT / "collections.json"
# Retired parts: a part's IRI is permanent, so a part taken out of the catalog
# is listed here, and tools/build_site.py serves a page at its old address.
RETIRED_FILE = ROOT / "retired.json"
# The host vocabulary of a part's optional ``hosts`` field (schema/hosts.json).
HOSTS_FILE = ROOT / "schema" / "hosts.json"
REPO_URL = "https://github.com/plasmidpedia/plasmidpedia.github.io"
SITE_URL = "https://plasmidpedia.github.io"   # GitHub Pages: bytes served here
BASE_IRI = "https://w3id.org/seqmake/parts"            # stable, host-independent IRIs

# SO accession -> name, for reverse lookup when a feature carries an explicit
# /db_xref="SO:...". The type/qualifier -> SO mapping itself lives in so_terms
# (shared with publish_part so the read and write sides can't drift), which
# also names the explicit-only terms (TSS, Shine-Dalgarno, att/lox/FRT sites).
_SO_NAMES = SO_NAMES


def _so_term(feature):
    """(SO accession, SO name) for a feature: an explicit /db_xref="SO:..." wins,
    else derive from the feature type / regulatory_class / label."""
    for x in feature.qualifiers.get("db_xref", []):
        if str(x).startswith("SO:"):
            return str(x), _SO_NAMES.get(str(x), "")
    return so_for(feature.type, qualifiers=feature.qualifiers) or (None, None)


def _pmid_url(pmid: str) -> str:
    return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"


def _ref_url(ref: dict) -> str | None:
    if ref.get("pmid"):
        return _pmid_url(ref["pmid"])
    if ref.get("doi"):
        return f"https://doi.org/{ref['doi']}"
    return None


def _parse_references(record) -> list[dict]:
    """Turn BioPython REFERENCE blocks into citation dicts (1-based order)."""
    out = []
    for r in record.annotations.get("references", []):
        doi = ""
        m = re.search(r"doi:\s*(\S+)", getattr(r, "comment", "") or "", re.I)
        if m:
            doi = m.group(1).rstrip(".")
        pmid = (getattr(r, "pubmed_id", "") or "").strip()
        ref = {"authors": r.authors or "", "title": r.title or "",
               "journal": r.journal or "", "pmid": pmid, "doi": doi}
        ref["url"] = _ref_url(ref)
        out.append(ref)
    return out


def _citation_indices(qualifiers) -> list[int]:
    """`/citation=['[1]', '[2]']` -> [1, 2] (1-based reference indices)."""
    idx = []
    for c in qualifiers.get("citation", []):
        m = re.search(r"\d+", str(c))
        if m:
            idx.append(int(m.group()))
    return idx


def parse_part(gb_path: Path) -> dict | None:
    record = SeqIO.read(str(gb_path), "genbank")
    seq = str(record.seq).upper()
    main = next((f for f in record.features if "parent" not in f.qualifiers), None)
    if main is None:
        return None
    q = main.qualifiers
    name = (q.get("label") or [record.name or gb_path.stem])[0]
    # A protein-only coding part stores its amino-acid sequence directly; its
    # sub-feature coords are residues, and length is reported in aa.
    is_protein = bool(seq) and bool(set(seq) - set("ACGTUN"))
    source_accession = next(
        (str(x) for x in q.get("db_xref", []) if not str(x).startswith("SO:")), None)
    refs = _parse_references(record)
    children = []
    for f in record.features:
        if "parent" not in f.qualifiers:
            continue
        so_id, so_name = _so_term(f)
        children.append({
            "label": (f.qualifiers.get("label") or [""])[0],
            "feature_type": f.type,
            "so_term": so_id,
            "so_name": so_name,
            "start": int(f.location.start),
            "end": int(f.location.end),
            "strand": 1 if f.location.strand in (None, 1) else -1,
            "citations": _citation_indices(f.qualifiers),
        })
    md_path = gb_path.with_suffix(".md")
    documented = md_path.exists()
    main_so_id, main_so_name = _so_term(main)
    # The organisms the part is meant to work in live in the canonical JSON only
    # (the .gb has no place for them).
    json_path = gb_path.with_suffix(".json")
    canon = json.loads(json_path.read_text(encoding="utf-8")) if json_path.exists() else {}
    hosts = canon.get("hosts") or []
    # A selectable-marker gene keeps its specific name (blaTEM-116); displays
    # append the short phenotype it confers: "blaTEM-116 (AmpR)".
    marker = canon.get("marker")
    return {
        "name": name,
        "display_name": f"{name} ({marker})" if marker else name,
        "marker": marker,
        "slug": gb_path.stem,
        "feature_type": main.type,
        "kind": "protein" if is_protein else "dna",
        "source_accession": source_accession,
        "so_term": main_so_id,
        "so_name": main_so_name,
        # What a bench biologist calls it (schema/part_types.json).
        "part_type": canon.get("part_type"),
        "hosts": list(hosts),
        "synonyms": list(q.get("synonym", [])),
        # Collection membership is self-declared on the part's main feature
        # (one /collection per family it belongs to); prose comes from
        # collections.json.
        "collections": [str(x) for x in q.get("collection", [])],
        "description": canon.get("description") or (q.get("note") or [""])[0],
        "length": len(seq),
        "protein_length_aa": len(seq) if is_protein else None,
        # Cognate regulator(s): a promoter names the TF part(s) that control it
        # via /regulated_by; build_catalog resolves these + derives the inverse
        # ("regulates") on the TF's entry. Raw names here; resolved in main().
        "regulated_by": list(q.get("regulated_by", [])),
        "regulates": [],
        # What it only works together with (/cognate: a transposon end and its
        # transposase, an att site and its integrase); resolved, both ways, in main().
        "works_with": list(q.get("cognate", [])),
        "documented": documented,
        "status": "validated" if documented else "candidate",
        "children": children,
        "references": refs,
        "main_citations": _citation_indices(q),
        "_seq": seq,  # stripped before serialising the manifest
    }


# --------------------------------------------------------------------------
# Downloads and the viewer's molecule record
# --------------------------------------------------------------------------

def _fasta(name: str, seq: str) -> str:
    body = "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70))
    return f">{name}\n{body}\n"


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def build_molecule_json(gb_path: Path) -> dict:
    """Serialize a part's GenBank record into the viewer's ``MoleculeInfo``
    shape — the contract the embedded part-view widget renders (sequence +
    features in feature coordinates). A protein part carries ``kind:
    'protein'`` and no crick strand; a DNA part gets the reverse-complement
    crick. Feature colors are omitted (the widget derives them from the type).
    """
    record = SeqIO.read(str(gb_path), "genbank")
    seq = str(record.seq).upper()
    is_protein = bool(seq) and bool(set(seq) - set("ACGTUN"))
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
        "name": main["label"] if main else (record.name or gb_path.stem),
        "kind": "protein" if is_protein else "dna",
        "topology": "linear",
        "watson": seq,
        "crick": "" if is_protein else _revcomp(seq),
        "length_bp": len(seq),
        "strand_state": "single" if is_protein else "double",
        "features": features,
    }


def _crosslink_parts(parts: list[dict]) -> None:
    """Resolve each part's /regulated_by names to catalog parts and derive the
    inverse ("regulates") on the named regulator. Modifies parts in place; an
    unresolved name is kept (rendered as plain text, not a link)."""
    by_name: dict[str, dict] = {}
    for p in parts:
        by_name.setdefault(p["name"].lower(), p)
        for s in p["synonyms"]:
            by_name.setdefault(s.lower(), p)
    for p in parts:
        resolved = []
        for tf in p["regulated_by"]:
            t = by_name.get(tf.lower())
            resolved.append({"name": tf, "slug": t["slug"] if t else None,
                             "documented": bool(t and t["documented"])})
            if t:
                t["regulates"].append({"name": p["name"], "slug": p["slug"],
                                       "documented": p["documented"]})
        p["regulated_by"] = resolved

    # Partners: declared on either side, shown on both.
    by_slug = {p["slug"]: p for p in parts}
    declared = {p["slug"]: p["works_with"] for p in parts}
    partners: dict[str, dict[str, dict]] = {s: {} for s in by_slug}
    for slug, wanted in declared.items():
        for name in wanted:
            t = by_slug.get(name) or by_name.get(name.lower())
            if t is None:
                partners[slug].setdefault(name, {"name": name, "slug": None})
                continue
            partners[slug][t["slug"]] = {"name": t["name"], "slug": t["slug"]}
            partners[t["slug"]][slug] = {"name": by_slug[slug]["name"], "slug": slug}
    for p in parts:
        p["works_with"] = sorted(partners[p["slug"]].values(), key=lambda r: r["name"].lower())


def _latest_release() -> dict | None:
    """{version, date} of the last entry of releases.json, or None."""
    f = ROOT / "releases.json"
    rel = json.loads(f.read_text(encoding="utf-8")) if f.exists() else []
    return {"version": rel[-1]["version"], "date": rel[-1]["date"]} if rel else None


def load_retired() -> dict:
    """``retired.json``: slug -> {name, retired (ISO date), replaced_by (an
    active slug or null), reason}. Empty if the file is absent."""
    if not RETIRED_FILE.exists():
        return {}
    return json.loads(RETIRED_FILE.read_text(encoding="utf-8"))


def retired_entries(retired: dict) -> list[dict]:
    """The manifest's ``retired`` list: one entry per retired slug, sorted, with
    its permanent IRI."""
    return [{"slug": slug, "name": m["name"], "retired": m["retired"],
             "replaced_by": m.get("replaced_by"), "reason": m["reason"],
             "iri": f"{BASE_IRI}/part/{slug}"}
            for slug, m in sorted(retired.items())]


def part_types_summary(parts: list[dict]) -> list[dict]:
    """The part types (schema/part_types.json) in display order, with counts."""
    return [{"id": tid, "label": t["label"], "definition": t["definition"],
             "n_parts": sum(p.get("part_type") == tid for p in parts)} for tid, t in PART_TYPES.items()]


def load_hosts() -> dict[str, dict]:
    """The host vocabulary: id -> {label, broader, definition}."""
    return json.loads(HOSTS_FILE.read_text(encoding="utf-8"))["hosts"]


def hosts_summary(parts: list[dict]) -> list[dict]:
    """The host vocabulary in its file order: id, label, broader group, and the
    number of parts listing the value itself."""
    return [{"id": hid, "label": h["label"], "broader": h.get("broader"),
             "n_parts": sum(hid in (p.get("hosts") or []) for p in parts)}
            for hid, h in load_hosts().items()]


def build_agent_index(manifest: dict) -> dict:
    """A compact, one-line-per-part discovery index for agents -- enough to FIND
    and filter (slug, name, synonyms, type, SO role, part type, hosts, status, claim count,
    cognate TFs), not the full detail. An agent narrows here, then fetches each
    part's ``record`` (canonical JSON) or the whole ``catalog`` for sub-features,
    functional claims, and references. Projected from the manifest, so it can
    never disagree with catalog.json."""
    parts = []
    for p in manifest["parts"]:
        entry = {
            "slug": p["slug"],
            "name": p["name"],
            "display_name": p["display_name"],
            "feature_type": p["feature_type"],
            "kind": p["kind"],
            "so_term": p["so_term"],
            "so_name": p["so_name"],
            "part_type": p.get("part_type"),
            "status": p["status"],
            "sourced": p["sourced"],
            "n_claims": sum(not c.get("superseded_by") for c in p.get("functional_claims", [])),
        }
        if p.get("hosts"):
            entry["hosts"] = p["hosts"]
        if p.get("synonyms"):
            entry["synonyms"] = p["synonyms"]
        if p.get("regulated_by"):
            entry["regulated_by"] = p["regulated_by"]
        if p.get("works_with"):
            entry["works_with"] = p["works_with"]
        parts.append(entry)
    return {
        "schema_version": manifest["schema_version"],
        "release": manifest.get("release"),
        "title": "Plasmidpedia -- agent discovery index",
        "description": (
            "One compact line per part: enough to find and filter. Fetch full "
            "detail from each part's `record` URL (canonical JSON: sequence, "
            "located sub-features, functional claims with source/confidence/"
            "usefulness/analysis_status, references) or the whole `catalog` at "
            "once. A claim's analysis_status says whether a second agent confirmed "
            "it against the cited paper ('verified'), corrected or doubted it "
            "('flagged'), could not read the paper ('sources-pending') or has not "
            "checked it yet ('pending'); prefer 'verified' claims and always "
            "verify against the cited primary literature before relying on one."),
        "base_iri": BASE_IRI,
        "site": SITE_URL,
        "catalog": f"{SITE_URL}/catalog.json",
        "rdf": f"{SITE_URL}/catalog.ttl",
        "schema": f"{BASE_IRI}/schema/part.schema.json",
        "queries": f"{REPO_URL}/blob/main/QUERIES.md",
        "url_templates": {
            "iri": f"{BASE_IRI}/part/{{slug}}",
            "page": f"{SITE_URL}/parts/{{slug}}/",
            "record": f"{SITE_URL}/parts/files/{{slug}}.json",
            "genbank": f"{SITE_URL}/parts/files/{{slug}}.gb",
            "fasta": f"{SITE_URL}/parts/files/{{slug}}.fasta",
            "rdf": f"{SITE_URL}/parts/files/{{slug}}.ttl",
        },
        "n_parts": manifest["n_parts"],
        "n_validated": manifest["n_validated"],
        "n_candidate": manifest["n_candidate"],
        "n_functional_claims": manifest["n_functional_claims"],
        "parts": parts,
        "collections": [
            {"id": c["id"], "name": c["name"], "n_parts": c["n_parts"]}
            for c in manifest["collections"]],
        "part_types": manifest.get("part_types", []),
        "hosts": manifest.get("hosts", []),
        "retired": [{"slug": r["slug"], "name": r["name"], "replaced_by": r["replaced_by"]}
                    for r in manifest.get("retired", [])],
    }


def render_llms_txt(manifest: dict) -> str:
    """The /llms.txt entry point (an emerging convention): a short, plain-text
    orientation for LLM agents -- what this is, the trust caveat, and the few
    URLs to start from. Generated, so the counts stay honest."""
    n = manifest
    return f"""\
# Plasmidpedia

> A machine-readable, provenance-tracked knowledge base of standard biological
> parts -- promoters, CDSs, terminators, RBSs, operators, origins, selection
> markers, regulators, and more. Each part is an annotated record with Sequence
> Ontology typing, located sub-features, literature references, and
> prose-derived functional claims. Every functional claim carries its source
> (PMID + verbatim quote / figure), a confidence, a usefulness score, and a
> verification status (analysis_status), so an agent can weigh and cite it
> rather than assert it.

CAVEAT: this is an AI-generated knowledge base under active development. Each
claim has an analysis_status: "verified" (a second agent confirmed it against the
cited paper), "flagged" (corrected or doubted), "sources-pending" (the paper could
not be read) or "pending" (not checked yet). Prefer "verified" claims, and VERIFY
against the cited primary literature before relying on any of them.

Contents: {n['n_parts']} parts ({n['n_validated']} validated, {n['n_candidate']} \
candidate) carrying {n['n_functional_claims']} functional claims.

## For agents: where to start

1. Discovery index -- one compact line per part (slug, name, synonyms, type, SO
   role, part type, hosts, status, sourced, claim count, cognate TFs). Narrow
   here first:
     {BASE_IRI}/index.json
2. Full manifest -- every part with its sub-features, functional claims, and
   references (no nucleotide sequence; large):
     {BASE_IRI}/catalog.json
3. Per-part canonical record -- sequence + located sub-features + functional
   claims + provenance + references (substitute the slug):
     {SITE_URL}/parts/files/{{slug}}.json
   GenBank / FASTA / per-part RDF: same path with .gb / .fasta / .ttl
4. Stable citation IRI for a part (resolves to its page):
     {BASE_IRI}/part/{{slug}}
5. RDF graph -- SBOL3 + Sequence Ontology + SBO; promoter<->TF regulation as
   typed interactions; federates with UniProt:
     {BASE_IRI}/catalog.ttl   (also catalog.jsonld)
6. SPARQL cookbook (inducer queries, the regulation graph, claims-with-evidence):
     {REPO_URL}/blob/main/QUERIES.md
7. Part-record JSON Schema:
     {BASE_IRI}/schema/part.schema.json
8. Annotate a plasmid from a script -- the engine of the site as a Python package,
   the parts as GenBank, and feature libraries for SnapGene, Benchling, Geneious,
   ApE and pLannotate (commands and code on the page):
     {SITE_URL}/downloads/

## Part type and hosts

`part_type` is what a bench biologist calls the part (promoter, origin, resistance,
fluorescent, tag, ...); the top-level `part_types` list defines each value. `hosts`
lists the organisms or host groups the part is meant to work in, from a small
vocabulary (e_coli, bacteria, bacterial groups such as pseudomonas, bacillus or
streptomyces, s_cerevisiae, yeast, mammalian, insect, zebrafish, plants, in_vitro,
any = organism-independent); the top-level `hosts` list gives each value's label and
broader group (e_coli and pseudomonas narrow bacteria, so a search for parts that work
in bacteria takes the narrower values too). A part lists every
group it is used in.

## How to read a functional claim

Each claim has: a `type` (inducer / induction_dynamic_range /
repression_dynamic_range / strength_class / host_range / mechanism / ...), a
structured `value`, a `source` (pmid/doi + a verbatim quote and/or figure), a
`confidence` (low | medium | high), a `usefulness` (low | medium | high), and an
`analysis_status` (pending | verified | sources-pending | flagged) with a
`cross_checked` flag. Prefer verified, higher-confidence claims, and surface the
source + status whenever you use a claim.

Repository: {REPO_URL}
"""


def main() -> None:
    parts, skipped = [], []
    # ``validated/`` parts must carry a .md; ``candidate/`` parts must not.
    for status_dir, expect_doc in ((VALIDATED_DIR, True), (CANDIDATE_DIR, False)):
        for gb in sorted(status_dir.glob("*.gb")):
            try:
                p = parse_part(gb)
            except Exception as exc:  # noqa: BLE001 - report and continue
                skipped.append(f"{gb.name}: {exc}")
                continue
            if p is None:
                skipped.append(gb.name)
                continue
            if p["documented"] != expect_doc:
                want = "validated/ (needs a .md)" if expect_doc else "candidate/ (no .md)"
                skipped.append(f"{gb.name}: misplaced — {p['status']} part in {want}")
                continue
            parts.append(p)

    # Resolve promoter<->TF cross-links + derive the inverse across all parts.
    _crosslink_parts(parts)

    # Collections: group related parts (membership self-declared via the
    # /collection qualifier); collections.json supplies display prose only.
    coll_meta = json.loads(COLLECTIONS_FILE.read_text(encoding="utf-8")) \
        if COLLECTIONS_FILE.exists() else {}
    collections: dict[str, list[dict]] = {}
    for p in parts:
        for cid in p.get("collections", []):
            collections.setdefault(cid, []).append(p)

    def _coll_name(cid: str) -> str:
        return (coll_meta.get(cid) or {}).get("name") or cid.replace("-", " ").capitalize()

    # Attach the functional-knowledge layer (from each part's canonical JSON) so
    # the manifest carries it too -- parity with the RDF graph, for non-RDF
    # programmatic consumers.
    for p in parts:
        json_path = PARTS_DIR / p["status"] / f"{p['slug']}.json"
        data = json.loads(json_path.read_text(encoding="utf-8"))
        p["sourced"] = is_sourced(data)
        # Where the sequence came from, as the part record states it: the deposit
        # it was taken from, or (unsourced) the nearest deposit found.
        prov = data.get("provenance") or {}
        if p["sourced"]:
            p["sequence_source"] = prov["sequence_source"]
        if prov.get("closest_deposit"):
            p["closest_deposit"] = prov["closest_deposit"]
        p["functional_claims"] = data.get("functional_claims", [])
        if data.get("uniprot_import"):
            p["uniprot_import"] = data["uniprot_import"]

    # Manifest covers every part (validated + candidate), minus the internal ``_seq``.
    manifest = {
        "schema_version": SCHEMA_VERSION,
        # The last release prepared in this tree (releases.json); a tree past its
        # v<version> tag is a development build of the next release.
        "release": _latest_release(),
        "n_parts": len(parts),
        "n_validated": sum(p["status"] == "validated" for p in parts),
        "n_candidate": sum(p["status"] == "candidate" for p in parts),
        "n_documented": sum(p["documented"] for p in parts),
        "n_sourced": sum(p["sourced"] for p in parts),
        "n_functional_claims": sum(not c.get("superseded_by") for p in parts for c in p["functional_claims"]),
        "parts": [{k: v for k, v in p.items() if k != "_seq"}
                  for p in sorted(parts, key=lambda x: x["name"].lower())],
        "collections": [
            {"id": cid, "name": _coll_name(cid),
             "source": (coll_meta.get(cid) or {}).get("source", ""),
             "references": (coll_meta.get(cid) or {}).get("references", []),
             "resources": (coll_meta.get(cid) or {}).get("resources", []),
             "n_parts": len(ms),
             "n_validated": sum(p["status"] == "validated" for p in ms),
             "members": [p["slug"] for p in sorted(ms, key=lambda x: x["name"].lower())]}
            for cid, ms in sorted(collections.items())],
        "part_types": part_types_summary(parts),
        "hosts": hosts_summary(parts),
        "retired": retired_entries(load_retired()),
    }
    (ROOT / "catalog.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                       encoding="utf-8")

    # Agent-facing self-describing layer: a token-cheap discovery index and an
    # llms.txt entry point, both PROJECTED from the manifest (single source of
    # truth, so they can never disagree) and published at the site root by
    # .github/workflows/pages.yml. The CI staleness gate keeps them in step.
    (ROOT / "index.json").write_text(
        json.dumps(build_agent_index(manifest), indent=2) + "\n", encoding="utf-8")
    (ROOT / "llms.txt").write_text(render_llms_txt(manifest), encoding="utf-8")

    if FILES_DIR.exists():
        shutil.rmtree(FILES_DIR)
    FILES_DIR.mkdir(parents=True)
    # Per-part RDF (Turtle) for the page download button; reuses the RDF builder
    # (lazy import avoids a circular import — build_rdf imports from this module).
    from build_rdf import part_turtle  # noqa: E402
    by_slug = {p["slug"]: p for p in parts}
    for p in parts:
        src_dir = VALIDATED_DIR if p["status"] == "validated" else CANDIDATE_DIR
        shutil.copyfile(src_dir / f"{p['slug']}.gb", FILES_DIR / f"{p['slug']}.gb")
        # Publish the canonical record too, so an agent that narrowed via
        # index.json can fetch one part's full detail (sequence + located
        # sub-features + functional claims + provenance) without the manifest.
        shutil.copyfile(src_dir / f"{p['slug']}.json", FILES_DIR / f"{p['slug']}.json")
        (FILES_DIR / f"{p['slug']}.fasta").write_text(
            _fasta(p["name"], p["_seq"]), encoding="utf-8")
        (FILES_DIR / f"{p['slug']}.ttl").write_text(
            part_turtle(p, by_slug), encoding="utf-8")

    print(f"catalog: {len(parts)} parts "
          f"({manifest['n_validated']} validated, {manifest['n_candidate']} candidate); "
          f"skipped {len(skipped)}")
    for s in skipped:
        print("  skipped:", s)
    # A skipped part means an unparseable or misplaced .gb — fail so CI catches it.
    if skipped:
        sys.exit(1)


if __name__ == "__main__":
    main()
