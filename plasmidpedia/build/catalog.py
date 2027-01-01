"""The catalog in one file, ``catalog.json``; and, drawn from it, what AI agents read first (plasmidpedia/build/for_agents.py)."""
from __future__ import annotations

import json
import re

from plasmidpedia.build import for_agents
from plasmidpedia.model import replicons
from plasmidpedia.model.addresses import BASE_IRI
from plasmidpedia.model.genbank import is_sourced
from plasmidpedia.model.ontology import role
from plasmidpedia.model.part_format import VERSION, as_list, current, is_protein, links, paper_url
from plasmidpedia.model.part_types import HOSTS, PART_TYPES
from plasmidpedia.model.sequence import protein_mass_kda
from plasmidpedia.parts import part_files, read_file, read_papers
from plasmidpedia.paths import BUILT, DATA, ROOT, SCHEMA

COLLECTIONS_FILE = DATA / "collections.json"
# Retired parts: a part's IRI is permanent, so a part taken out of the catalog
# is listed here, and plasmidpedia/website/site.py serves a page at its old address.
RETIRED_FILE = DATA / "retired.json"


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


def hosts_summary(parts: list[dict]) -> list[dict]:
    """The host vocabulary in its file order: id, label, broader group, and the
    number of parts listing the value itself."""
    return [{"id": hid, "label": h["label"], "broader": h.get("broader"),
             "n_parts": sum(hid in (p.get("hosts") or []) for p in parts)}
            for hid, h in HOSTS.items()]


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
                       ("index.json", json.dumps(for_agents.index(manifest), indent=2) + "\n"), ("llms.txt", for_agents.llms_txt(manifest))):
        (BUILT / name).write_text(text, encoding="utf-8")
    print(f"catalog: {len(parts)} parts")
