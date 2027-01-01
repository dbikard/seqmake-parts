"""Every part file against ``schema/part.schema.json``, and what a schema cannot say: places within the sequence, terms,
types of statements, links and papers that exist.

    plasmidpedia check schema
"""
from __future__ import annotations

import functools
import json
import re
from pathlib import Path

from jsonschema import Draft202012Validator

from plasmidpedia.model import cited_papers, key_facts, replicons
from plasmidpedia.model.ontology import role
from plasmidpedia.model.part_format import as_list
from plasmidpedia.parts import part_files, read_file, read_parts
from plasmidpedia.paths import SCHEMA

PART_SCHEMA = SCHEMA / "part.schema.json"
STATEMENT_TYPES = SCHEMA / "statement_types.json"
HOSTS = SCHEMA / "hosts.json"
PART_TYPES = SCHEMA / "part_types.json"


def _page_problems(f: Path, part: dict) -> list[str]:
    """A part with a written page (``<slug>.md``) has been researched: it names its source, at least one reference,
    and a statement or a page that cites a paper."""
    page = f.with_suffix(".md")
    if not page.exists():
        return []
    text, statements = page.read_text(encoding="utf-8"), part.get("statements", [])
    return [f"{f.name}: a part with a written page {why}" for wrong, why in (
        (not text.strip(), "has an empty one"),
        (not part.get("sequence_source") and not part.get("closest_deposit"), "needs a sequence_source"),
        (not part.get("references"), "needs a reference"),
        (not any(_cites(s) for s in statements) and not re.search(r"PMID|doi", text), "cites no paper, neither there nor in a statement"),
    ) if wrong]


def _cites(statement: dict) -> bool:
    return bool(statement.get("paper") or statement.get("url"))


def _unfinished(name: str, data: dict) -> list[str]:
    """A place that ``plasmidpedia new`` left for the author to fill in."""
    return [f"{name}: still says {m!r}" for m in re.findall(r"FILL IN[^.)\"]*", json.dumps(data, ensure_ascii=False))]


def _role_problems(name: str, part: dict) -> list[str]:
    """Every feature has a Sequence Ontology term, written as its ``role`` or given by its GenBank type (``model/ontology.py``)."""
    kinds = [(part["genbank_type"], part), *((f["type"], f) for f in (*part.get("features", []), *part.get("uniprot_features", [])))]
    return [f"{name}: {f['name']!r}: the type {kind!r} has no Sequence Ontology term: write one as its 'role', or add the type to plasmidpedia/model/ontology.py"
            for kind, f in kinds if role(kind, f) is None]


def _statement_problems(name: str, part: dict) -> list[str]:
    """A statement is of a known type, and its status is earned (guides/STATEMENTS.md): ``verified`` needs the words of the
    paper itself, and ``sources-pending`` a paper to fetch. A type is never invented in passing: the same fact would then
    have two names."""
    out, known = [], json.loads(STATEMENT_TYPES.read_text(encoding="utf-8"))
    ids = {s["id"] for s in part.get("statements", [])}
    for s in part.get("statements", []):
        said, status = f"{name}: statement {s['id']!r}", s["status"]
        if s["type"] not in known["types"] and s["type"] not in known["aliases"]:
            out.append(f"{said} has unknown type {s['type']!r} (see schema/statement_types.json)")
        if status == "verified" and s.get("quote_source", "primary") != "primary":
            out.append(f"{said} is 'verified' but its quote is not from the paper itself")
        if status == "verified" and not s.get("quote"):
            out.append(f"{said} is 'verified' but quotes nothing")
        if status in ("verified", "sources-pending") and not _cites(s):
            out.append(f"{said} is {status!r} but cites no source")
        if s.get("replaced_by", s["id"]) not in ids:
            out.append(f"{said} is replaced by {s['replaced_by']!r}, which is not there")
    return out


def host_vocab() -> dict[str, dict]:
    """The host vocabulary (``schema/hosts.json``): id -> {label, broader, definition}."""
    return json.loads(HOSTS.read_text(encoding="utf-8"))["hosts"]


def _host_problems(name: str, part: dict, vocab: dict[str, dict]) -> list[str]:
    """``any`` (independent of the organism) stands alone, and a host that has ``names`` (a bacterial group other than
    E. coli) is backed by a statement that names the organism."""
    hosts = part.get("hosts", [])
    out = [f"{name}: host 'any' (organism-independent) is listed with other hosts"] if "any" in hosts and len(hosts) > 1 else []
    texts = [" ".join((s["says"], s.get("quote", ""), *(h for k in ("hosts", "host") for h in as_list(s.get("value", {}).get(k))))) for s in part.get("statements", [])]
    for h in hosts:
        names = vocab[h].get("names")
        if names and not any(_names_organism(t, names) for t in texts):
            out.append(f"{name}: host {h!r} has no statement that names the organism ({', '.join(names)})")
    return out


def _names_organism(text: str, names: list[str]) -> bool:
    """One of ``names`` starts a word of ``text`` (Bacillus, not Lactobacillus)."""
    return any(re.search(r"(?<!\w)" + re.escape(n), text, re.I) for n in names)


@functools.lru_cache
def part_types() -> dict[str, dict]:
    """The part types (``schema/part_types.json``), in display order: id -> entry."""
    return {t["id"]: t for t in json.loads(PART_TYPES.read_text(encoding="utf-8"))["types"]}


def _type_problems(name: str, part: dict) -> list[str]:
    """The type agrees with the Sequence Ontology term of the part: a promoter cannot be filed under the terminators.
    Every protein is a CDS, a gene or a polypeptide domain there, so a protein type is only checked for being one.
    A subtype belongs to the part's own type."""
    t, term = part_types()[part["type"]], (role(part["genbank_type"], part) or ("",))[0]
    allowed = {"SO:0000316", "SO:0000704", "SO:0000417"} if t["level"] == "protein" else t["so"]
    known = {s["id"] for s in t.get("subtypes", ())}
    return ([f"{name}: type {part['type']!r} does not take {term}, the part's Sequence Ontology term (see schema/part_types.json)"] * (term not in allowed)
            + [f"{name}: subtype {s!r} is not one of the type {part['type']!r}" for s in part.get("subtypes", []) if s not in known])


def _place_problems(name: str, part: dict) -> list[str]:
    """Every feature lies within the sequence."""
    n = len(part["sequence"])
    return [f"{name}: {f['name']!r} lies at {f['start']}..{f['end']}, and the sequence has {n}"
            for f in (*part.get("features", []), *part.get("uniprot_features", [])) if not 0 <= f["start"] < f["end"] <= n]


def _where(err) -> str:
    place = "".join(f"[{x}]" if isinstance(x, int) else f".{x}" for x in err.absolute_path).lstrip(".")
    return f"{place}: {err.message}" if place else err.message


def _paper_problems(part: dict) -> list[str]:
    """A paper that the part or a feature names is one of the part's references."""
    references = part.get("references", [])
    return [f"{x['name']!r} cites {p}, which is not in the references" for x in (part, *part.get("features", [])) for p in x.get("papers", [])
            if (p not in references if isinstance(p, str) else p > len(references))]


def _link_problems(part: dict, names: dict[str, str]) -> list[str]:
    """A link is the slug of the other part, not its name."""
    linked = [*part.get("links", {}).items(), *(("regulated_by", f["regulated_by"]) for f in part.get("features", []) if "regulated_by" in f)]
    return [f"links.{kind}: write {names[x.lower()]!r}, the slug of {x!r}" for kind, to in linked for x in ([to] if isinstance(to, str) else to)
            if x not in names.values() and x.lower() in names]


def problems() -> list[str]:
    parts = {f: read_file(f) for f in part_files()}
    names = {p.get("name", "").lower(): f.stem for f, p in parts.items()}
    validator = Draft202012Validator(json.loads(PART_SCHEMA.read_text(encoding="utf-8")))
    hosts, out = host_vocab(), []
    for f, part in parts.items():
        if wrong := [_where(err) for err in validator.iter_errors(part)] or _paper_problems(part) + _link_problems(part, names):
            out += [f"{f.name}: {x}" for x in wrong]
            continue            # the other checks need a well-formed file
        if part["slug"] != f.stem:
            out.append(f"{f.name}: slug {part['slug']!r} is not the name of the file")
        out += _page_problems(f, part) + _host_problems(f.name, part, hosts)
        for check in (_place_problems, _statement_problems, key_facts.problems, _role_problems, _unfinished, _type_problems, replicons.misplaced):
            out += check(f.name, part)
    schema = json.loads((SCHEMA / "replicons.schema.json").read_text(encoding="utf-8"))
    return out + replicons.problems(replicons.load(), {f.stem for f in parts}, set(hosts), schema) + cited_papers.problems()


def main() -> int:
    for p in (found := problems()):
        print("  ", p)
    no_hosts = [p["slug"] for p in read_parts() if "hosts" not in p]
    print(f"{len(part_files())} parts, {len(found)} problems" + (f"; no 'hosts' yet on {len(no_hosts)}: {', '.join(no_hosts)}" if no_hosts and not found else ""))
    return bool(found)
