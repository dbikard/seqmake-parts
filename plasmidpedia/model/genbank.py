"""A part as a GenBank record: for the files people download, the map on its page, and the RDF.

GenBank has no place for the statements, nor for where the sequence comes from, so those stay in the JSON. In the record the
part itself is the first feature, and every other names the one it lies in (``/parent``). Each feature gets its Sequence
Ontology term, and those imported from UniProt are features like the others.
"""
from __future__ import annotations

import io
import warnings

from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, Reference, SeqFeature
from Bio.SeqRecord import SeqRecord

from plasmidpedia.model.addresses import PART_IRI
from plasmidpedia.model.ontology import role
from plasmidpedia.model.part_format import LINKS, as_list, pubmed_number
from plasmidpedia.model.residue_numbering import explained, missing
from plasmidpedia.parts import names, read_papers

# The fields that are not qualifiers under their own name.
NOT_QUALIFIERS = {"format", "slug", "name", "synonyms", "description", "type", "subtypes", "hosts", "links", "genbank_type", "role", "records",
                  "papers", "variant_rationale", "molecule", "strand", "topology", "sequence", "source", "other_records", "source_note", "closest_deposit", "derived_from",
                  "annotation_note", "features", "statements", "references", "uniprot_import", "uniprot_features", "start", "end", "inside", "marker"}


def record(part: dict, papers: dict[str, dict] | None = None) -> SeqRecord:
    """The part as a BioPython record. ``papers``: the details of what it cites (``data/papers.json``)."""
    papers, references = read_papers() if papers is None else papers, part.get("references", [])
    rec = SeqRecord(Seq(part["sequence"]), id=part["slug"], name=part["slug"], description=part.get("description", ""),
                    annotations={"molecule_type": part["molecule"], "topology": part.get("topology", "linear")})
    if references:
        rec.annotations["references"] = [_reference(r, papers) for r in references]
    itself = {"papers": [r if isinstance(r, str) else i for i, r in enumerate(references, 1)], **part, **part.get("links", {})}
    main = _feature(part["genbank_type"], 0, len(part["sequence"]), part, _qualifiers(itself, references))
    if part.get("marker"):          # the resistance a gene gives, for tools that read only this file
        main.qualifiers["marker"] = [part["marker"]]
    rec.features = [main, *(_inner(part, f, references) for f in part.get("features", [])),
                    *(_from_uniprot(part, f) for f in part.get("uniprot_features", []))]
    return rec


def _reference(cited: str | dict, papers: dict[str, dict]) -> Reference:
    """A paper by its number, or what the part itself says of a source that has none (a patent)."""
    known = papers.get(cited, {}) if isinstance(cited, str) else cited
    out = Reference()
    out.authors, out.title, out.journal = (known.get(k, "") for k in ("authors", "title", "journal"))
    out.pubmed_id = (pubmed_number(cited) if isinstance(cited, str) else known.get("pubmed_id")) or ""
    out.comment = known.get("comment") or (f"doi:{known['doi']}" if known.get("doi") else "")
    return out


def _feature(kind: str, start: int, end: int, said: dict, qualifiers: dict) -> SeqFeature:
    if (term := role(kind, said)) and term[0] not in qualifiers.get("db_xref", []):
        qualifiers["db_xref"] = [term[0], *qualifiers.get("db_xref", [])]
    return SeqFeature(FeatureLocation(start, end, strand=said.get("strand", 1)), type=kind, qualifiers=qualifiers)


def _inner(part: dict, f: dict, references: list) -> SeqFeature:
    q = _qualifiers({"inside": part["name"], **f}, references)
    if told := missing(part, f["name"], f["start"], f["end"], " ".join(q.get("note", []))):
        q["note"] = [*q.get("note", []), told]
    return _feature(f["type"], f["start"], f["end"], f, q)


def _from_uniprot(part: dict, f: dict) -> SeqFeature:
    source = f.get("source") or (part.get("uniprot_import") or {}).get("accession") or "UniProt"
    told = explained(part, f["name"], f["start"], f["end"])
    q = {"label": [f["name"]], "parent": [part["name"]], "note": [*([told] if told else []), f"source: {source}"]}
    if f.get("domain_group"):       # pieces of one domain, which a map draws in one color
        q["domain_group"] = [f["domain_group"]]
    return _feature(f["type"], f["start"], f["end"], {"role": f.get("role")}, q)


def _qualifiers(fields: dict, references: list) -> dict[str, list[str]]:
    """Fields as GenBank qualifiers, each a list; a link shows the name of the other part."""
    out = {"label": [fields["name"]]}
    if fields.get("inside"):
        out["parent"] = [fields["inside"]]
    if fields.get("synonyms"):
        out["synonym"] = list(fields["synonyms"])
    for key, value in fields.items():
        if key not in NOT_QUALIFIERS:
            out[key] = [names().get(v, v) for v in as_list(value)] if key in LINKS else as_list(value)
    if fields.get("records"):
        out["db_xref"] = list(fields["records"])
    if fields.get("papers"):
        out["citation"] = [f"[{p if isinstance(p, int) else references.index(p) + 1}]" for p in fields["papers"]]
    return out


def text(part: dict, documented: bool | None = None, papers: dict[str, dict] | None = None) -> str:
    """The GenBank file of a part. It carries the part's permanent address, and with ``documented`` (whether the part has a
    longer page) a line that says so and whether the sequence is sourced, in the fixed words other programs read:
    ``Catalog status: validated, sourced`` has a page, ``candidate`` has none."""
    rec = record(part, papers)
    lines = [f"Permanent catalog identifier: {PART_IRI}{part['slug']}"]
    if documented is not None:
        lines.append(f"Catalog status: {'validated' if documented else 'candidate'}, {'sourced' if is_sourced(part) else 'unsourced'}")
    rec.annotations["comment"] = "\n".join(lines)       # not DBLINK, where BioPython breaks an address
    out = io.StringIO()
    with warnings.catch_warnings():     # long names and addresses are meant
        warnings.simplefilter("ignore", BiopythonWarning)
        SeqIO.write([rec], out, "genbank")
    return out.getvalue().replace("SOURCE      \n", "SOURCE      .\n")


def is_sourced(part: dict) -> bool:
    """Whether the part names the deposit its sequence was taken from. References alone do not make it sourced: a part can
    cite the papers on an element and still carry a sequence that nobody compared with a deposit
    (``plasmidpedia check sources`` fetches the deposit and compares)."""
    record = (part.get("source") or {}).get("record", "")
    return bool(record and "FILL IN" not in record)
