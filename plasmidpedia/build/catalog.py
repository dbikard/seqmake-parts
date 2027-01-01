"""The catalog in one file, ``catalog.json``, and what is drawn from it for AI agents: ``index.json`` and ``llms.txt``."""
from __future__ import annotations

import json
import re
from collections import Counter

from plasmidpedia.model import genbank, replicons
from plasmidpedia.model.addresses import BASE_IRI, REPO_URL, SITE_URL
from plasmidpedia.model.genbank import is_sourced
from plasmidpedia.model.ontology import role
from plasmidpedia.model.part_format import VERSION, as_list, current, is_protein, links, paper_url
from plasmidpedia.model.part_types import PART_TYPES
from plasmidpedia.model.sequence import protein_mass_kda, reverse_complement
from plasmidpedia.parts import part_files, read_file, read_papers
from plasmidpedia.paths import BUILT, DATA, ROOT, SCHEMA, STORIES

COLLECTIONS_FILE = DATA / "collections.json"
# Retired parts: a part's IRI is permanent, so a part taken out of the catalog
# is listed here, and plasmidpedia/website/site.py serves a page at its old address.
RETIRED_FILE = DATA / "retired.json"
# The host vocabulary of a part's optional ``hosts`` field (schema/hosts.json).
HOSTS_FILE = SCHEMA / "hosts.json"


def reference(cited: str | dict, papers: dict[str, dict]) -> dict:
    """A paper of a part with its details and where to read it; what has no number (a patent) as the part describes it."""
    if isinstance(cited, str):
        return {"paper": cited, **papers.get(cited, {}), "url": paper_url(cited)}
    doi = re.match(r"doi:(\S+)", cited.get("comment", ""))
    return {**cited, "url": paper_url(doi[0])} if doi else dict(cited)


def entry(part: dict, documented: bool, papers: dict[str, dict]) -> dict:
    """A part in catalog.json: its file without the bases, with the terms, papers and links written out, and what is
    calculated from it. The pages are made from these entries. Its fields are those of schema/catalog.schema.json."""
    term, term_name = role(part["genbank_type"], part) or (None, None)
    name, marker, cited = part["name"], part.get("marker"), part.get("references", [])
    mass = protein_mass_kda(part["sequence"]) if is_protein(part) else None
    return {
        "slug": part["slug"],
        "name": name,
        "display_name": f"{name} ({marker})" if marker else name,       # a resistance gene with what it gives: blaTEM-116 (AmpR)
        "synonyms": part.get("synonyms", []),
        "description": part["description"],
        "type": part["type"],
        "subtypes": part.get("subtypes", []),
        "hosts": part.get("hosts", []),
        "marker": marker,
        "genbank_type": part["genbank_type"],
        "role": term,
        "role_name": term_name,
        "records": part.get("records", []),
        "collections": as_list(part.get("collection")),
        "molecule": part["molecule"],
        "length": len(part["sequence"]),        # bases, or residues of a protein
        **({"mass_kda": mass} if mass is not None else {}),
        **{k: part[k] for k in ("source", "other_records", "source_note", "closest_deposit", "uniprot_import") if k in part},
        "sourced": is_sourced(part),
        "documented": documented,
        # links, resolved and given both ways by _link()
        "regulated_by": links(part, "regulated_by"),
        "regulates": [],
        "works_with": links(part, "cognate"),
        "features": [_feature(f, part["name"]) for f in (*part.get("features", []), *part.get("uniprot_features", []))],
        "statements": part.get("statements", []),
        "papers": part.get("papers", [r if isinstance(r, str) else i for i, r in enumerate(cited, 1)]),
        "references": [reference(r, papers) for r in cited],
    }


def _feature(f: dict, part: str) -> dict:
    term, term_name = role(f["type"], f) or (None, None)
    return {"name": f["name"], "type": f["type"], "role": term, "role_name": term_name, "start": f["start"], "end": f["end"],
            "strand": f.get("strand", 1), "inside": f.get("inside", part), "papers": f.get("papers", [])}


# --------------------------------------------------------------------------
# Downloads and the viewer's molecule record
# --------------------------------------------------------------------------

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


def _link(parts: list[dict]) -> None:
    """Regulators and partners, each with its name, and shown on both sides whichever part says it."""
    by_slug = {p["slug"]: p for p in parts}
    who = lambda s: {"name": by_slug[s]["name"] if s in by_slug else s, "slug": s if s in by_slug else None}  # noqa: E731
    partners: dict[str, set[str]] = {s: set(p["works_with"]) for s, p in by_slug.items()}
    for p in parts:
        for s in p["regulated_by"]:
            if s in by_slug:
                by_slug[s]["regulates"].append(who(p["slug"]))
        for s in p["works_with"]:
            if s in by_slug:
                partners[s].add(p["slug"])
        p["regulated_by"] = [who(s) for s in p["regulated_by"]]
    for p in parts:
        p["works_with"] = sorted(map(who, partners[p["slug"]]), key=lambda r: r["name"].lower())


def all_parts(papers: dict[str, dict] | None = None) -> list[dict]:
    """The entry of every part, by slug, linked to each other."""
    papers, pairs = papers or read_papers(), replicons.load()
    parts = [entry(read_file(f), f.with_suffix(".md").exists(), papers) for f in part_files()]
    _link(parts)
    for p in parts:
        if shared := replicons.for_part(p["slug"], pairs):      # which origins are compatible with it
            p["compatibility"] = shared
    return parts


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
             "n_parts": sum(p["type"] == tid for p in parts)}
            | ({"subtypes": [{**s, "n_parts": sum(p["type"] == tid and s["id"] in p.get("subtypes", []) for p in parts)}
                             for s in t["subtypes"]]} if "subtypes" in t else {}) for tid, t in PART_TYPES.items()]


def load_hosts() -> dict[str, dict]:
    """The host vocabulary: id -> {label, broader, definition}."""
    return json.loads(HOSTS_FILE.read_text(encoding="utf-8"))["hosts"]


def hosts_summary(parts: list[dict]) -> list[dict]:
    """The host vocabulary in its file order: id, label, broader group, and the
    number of parts listing the value itself."""
    return [{"id": hid, "label": h["label"], "broader": h.get("broader"),
             "n_parts": sum(hid in (p.get("hosts") or []) for p in parts)}
            for hid, h in load_hosts().items()]


def parts_with_a_story() -> set[str]:
    """Slugs of the parts that a story (stories/*.json) tells about."""
    return {s for f in (STORIES).glob("*.json") for s in json.loads(f.read_text(encoding="utf-8"))["applies_to"]}


def build_agent_index(manifest: dict) -> dict:
    """A compact, one-line-per-part discovery index for agents -- enough to FIND
    and filter (slug, name, synonyms, type, hosts, number of statements, regulators), not the full detail. An agent narrows here, then fetches each
    part's ``record`` or the whole ``catalog`` for sub-features,
    statements, and references. Projected from the manifest, so it can
    never disagree with catalog.json."""
    parts, told = [], parts_with_a_story()
    for p in manifest["parts"]:
        entry = {k: p[k] for k in ("slug", "name", "display_name", "type", "genbank_type", "role", "role_name", "molecule", "sourced")}
        entry["n_statements"] = len(current(p))
        entry |= {k: p[k] for k in ("subtypes", "hosts") if p[k]}
        if p["slug"] in told:
            entry["has_story"] = True                       # its text is in stories.json
        entry |= {k: p[k] for k in ("synonyms", "regulated_by", "works_with") if p[k]}
        if shared := p.get("compatibility"):
            # compatible origins, by slug; hosts, sources and the pairs that fail are in data/replicons.json
            entry["replicon"] = shared["replicon"]
            entry["compatible_with"] = sorted({s for r in shared["compatible_with"] for s in r["parts"]})
        parts.append(entry)
    return {
        "schema_version": manifest["schema_version"],
        "release": manifest.get("release"),
        "title": "Plasmidpedia -- agent discovery index",
        "description": (
            "One compact line per part: enough to find and filter. Fetch full "
            "detail from each part's `record` URL (canonical JSON: sequence, "
            "features with positions, statements with their papers, "
            "references) or the whole `catalog` at "
            "once. The status of a statement says whether a second agent confirmed "
            "it against the cited paper ('verified'), corrected or doubted it "
            "('flagged'), could not read the paper ('sources-pending') or has not "
            "checked it yet ('pending'); prefer 'verified' statements and always "
            "verify against the cited primary literature before relying on one."),
        "base_iri": BASE_IRI,
        "site": SITE_URL,
        "catalog": f"{SITE_URL}/catalog.json",
        "rdf": f"{SITE_URL}/catalog.ttl",
        "schema": f"{SITE_URL}/schema/part.schema.json",
        "format": f"{SITE_URL}/format/",
        "format_version": manifest["format_version"],
        "origin_compatibility": f"{SITE_URL}/replicons.json",
        "stories": f"{SITE_URL}/stories.json",
        "queries": f"{REPO_URL}/blob/main/guides/QUERIES.md",
        "url_templates": {
            "iri": f"{BASE_IRI}/part/{{slug}}",
            "page": f"{SITE_URL}/parts/{{slug}}/",
            "record": f"{SITE_URL}/parts/files/{{slug}}.json",
            "genbank": f"{SITE_URL}/parts/files/{{slug}}.gb",
            "fasta": f"{SITE_URL}/parts/files/{{slug}}.fasta",
            "rdf": f"{SITE_URL}/parts/files/{{slug}}.ttl",
        },
        "n_parts": manifest["n_parts"],
        "n_documented": manifest["n_documented"],
        "n_statements": manifest["n_statements"],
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
    status = Counter(s.get("status") for p in n["parts"] for s in current(p))
    release = (n.get("release") or {}).get("version", "")
    return f"""\
# Plasmidpedia

> A free catalog of the DNA and protein parts found in plasmids: promoters, genes,
> terminators, origins, resistance markers, tags, recombination sites and more. Each
> part has a sequence with its source, the elements inside it, references, and
> statements about how it works, each with its source.

AI agents wrote the records and programs checked them. Read the cited paper before you
rely on a statement.

{n['n_parts']} parts, {n['n_statements']} statements: {status['verified']} verified, {n['n_statements'] - status['verified']} not yet. Latest release: {release}.

## Find a part and read it

1. Search the index, one compact entry per part (slug, name, synonyms, part type, hosts, what
   regulates it, what it works with):
     {SITE_URL}/index.json
2. Fetch the record of the part: sequence, elements inside it with positions (0-based, end not
   included), statements with their sources, and the papers:
     {SITE_URL}/parts/files/{{slug}}.json
   The same path with .gb, .fasta or .ttl gives GenBank, FASTA and RDF.
3. Its page for people:
     {SITE_URL}/parts/{{slug}}/

Never write a sequence from memory: copy it from the record.

## Annotate a plasmid

Do not match parts by hand. The package behind the site does it, and names every difference
from the reference part (Python 3.12 or later):
     pip install seqmake-annotate
     seqmake-annotate plasmid.gb -o annotated.gb
A FASTA file also needs --circular or --linear. The first run downloads the latest release of
the parts; the sequence is never sent anywhere. More, with feature libraries for SnapGene,
Benchling, Geneious, ApE and pLannotate:
     {SITE_URL}/downloads/
A name on the map means that the sequence matches the part, not that it works in this
plasmid. A part the catalog lacks is not reported.

## Read a statement

Each entry of `statements` in the record of a part `says` something, with a `type`, a `value`, the `paper`
(pmid: or doi:), its own words in `quote`, a `confidence` and a `status`:
  verified         a second agent confirmed it against the cited source
  pending          not checked yet
  sources-pending  the source could not be read
  flagged          corrected or doubted
Prefer verified statements. When you use one, give its source and its status, and VERIFY it in the paper.

## Part types and hosts

`type` is what a bench biologist calls the part (promoter, origin, resistance, fluorescent,
tag, ...); `subtypes` says more for tags, linkers and recombination sites (`purification`, `2a`,
`gateway`). `hosts` lists where the part is meant to work. The index defines the values of both in
`part_types` and `hosts`, and gives each host its broader group (e_coli lies within bacteria), so
a search for a group should take the narrower values too.

## Are two origins compatible?

{SITE_URL}/replicons.json says which origins of replication are compatible. `replicons` groups the parts
of one origin (ColE1, pUC and pBR322 are one replicon) and gives its incompatibility group; `pairs` gives,
for two replicons, `compatible` (true or false), the host, whether it was `tested`, and the sources.
A pair that is missing is unknown: do not read it as compatible. In the index, an origin has
`compatible_with`. Two plasmids kept together also need different resistance genes.

## Where a part came from

{SITE_URL}/stories.json tells the origin of some parts in a few sentences, with sources: who found it, in what, and
what the name means. One story can serve several parts (`applies_to`, by slug). In the index, such a part has
`has_story`. Fetch the file only when you need it.

## The whole catalog

- Every part without its sequence, JSON, large: {SITE_URL}/catalog.json
- Every part, GenBank: {SITE_URL}/downloads/plasmidpedia-parts.zip
- RDF (SBOL 3, Sequence Ontology): {SITE_URL}/catalog.ttl or {SITE_URL}/catalog.jsonld
- SPARQL queries to copy; there is no query server: {REPO_URL}/blob/main/guides/QUERIES.md
- JSON Schema of a part: {SITE_URL}/schema/part.schema.json
- What each field means, and the changes of the format: {SITE_URL}/format/
- Schema and lists of allowed values: {SITE_URL}/schema/part.schema.json, {SITE_URL}/schema/statement_types.json, {SITE_URL}/schema/hosts.json, {SITE_URL}/schema/substances.json
- The terms of our own in the RDF: {SITE_URL}/vocabulary/
- Releases, for the same result later: {REPO_URL}/blob/main/releases.json
- Parts renamed, changed or withdrawn: {SITE_URL}/changes.json

## Cite, correct, add

- Permanent identifier of a part, for citing: {BASE_IRI}/part/{{slug}}
- Licence: CC BY 4.0
- Correct a statement or add a part: {REPO_URL}/blob/main/CONTRIBUTING.md
- Repository: {REPO_URL}
"""


def main() -> None:
    papers = read_papers()
    parts = all_parts(papers)
    told = json.loads(COLLECTIONS_FILE.read_text(encoding="utf-8"))     # names and texts; the parts say themselves where they belong
    collections: dict[str, list[dict]] = {}
    for p in parts:
        for c in p["collections"]:
            collections.setdefault(c, []).append(p)
    by_name = lambda x: x["name"].lower()  # noqa: E731
    manifest = {
        "schema_version": VERSION,
        "format_version": json.loads((SCHEMA / "format.json").read_text(encoding="utf-8"))["version"],
        "release": _latest_release(),           # the last one; the parts may have changed since
        "n_parts": len(parts),
        "n_documented": sum(p["documented"] for p in parts),
        "n_sourced": sum(p["sourced"] for p in parts),
        "n_statements": sum(len(current(p)) for p in parts),
        "parts": sorted(parts, key=by_name),
        "collections": [{"id": c, "name": told.get(c, {}).get("name") or c.replace("-", " ").capitalize(),
                         "source": told.get(c, {}).get("source", ""), "resources": told.get(c, {}).get("resources", []),
                         "references": [reference(r, papers) for r in told.get(c, {}).get("references", [])],
                         "n_parts": len(members), "members": [p["slug"] for p in sorted(members, key=by_name)]}
                        for c, members in sorted(collections.items())],
        "part_types": part_types_summary(parts),
        "hosts": hosts_summary(parts),
        "retired": retired_entries(load_retired()),
    }
    BUILT.mkdir(exist_ok=True)
    for name, text in (("catalog.json", json.dumps(manifest, indent=2) + "\n"),
                       ("index.json", json.dumps(build_agent_index(manifest), indent=2) + "\n"), ("llms.txt", render_llms_txt(manifest))):
        (BUILT / name).write_text(text, encoding="utf-8")
    print(f"catalog: {len(parts)} parts")
