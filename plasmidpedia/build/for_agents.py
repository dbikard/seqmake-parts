"""What an AI agent reads first: ``index.json``, one compact entry per part, and ``llms.txt``, which says where everything is.

Both are made from ``catalog.json``, so they cannot disagree with it. The text of ``llms.txt`` is website/pages/llms.txt."""
from __future__ import annotations

import json
from collections import Counter

from plasmidpedia.model.addresses import BASE_IRI, REPO_URL, SITE_URL
from plasmidpedia.model.part_format import current
from plasmidpedia.paths import PAGES, STORIES


def parts_with_a_story() -> set[str]:
    """Slugs of the parts that a story (stories/*.json) tells about."""
    return {s for f in (STORIES).glob("*.json") for s in json.loads(f.read_text(encoding="utf-8"))["applies_to"]}


def index(manifest: dict) -> dict:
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


def llms_txt(manifest: dict) -> str:
    status = Counter(s.get("status") for p in manifest["parts"] for s in current(p))
    text = (PAGES / "llms.txt").read_text(encoding="utf-8")
    for key, value in {"SITE": SITE_URL, "REPO": REPO_URL, "IRI": BASE_IRI, "RELEASE": (manifest.get("release") or {}).get("version", ""),
                       "N_PARTS": manifest["n_parts"], "N_STATEMENTS": manifest["n_statements"], "N_VERIFIED": status["verified"],
                       "N_NOT_YET": manifest["n_statements"] - status["verified"]}.items():
        text = text.replace("{{" + key + "}}", str(value))
    return text
