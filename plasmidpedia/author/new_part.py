"""Scaffold a schema-valid canonical part JSON skeleton.

The deterministic first step of the authoring workflow (see ``AUTHORING.md``):
given a name, feature type and a sequence sourced from a cited reference, it
writes ``parts/<status>/<slug>.json`` with the boilerplate filled in correctly
(schema version, slug/locus, molecule type, the main feature with its Sequence
Ontology ``db_xref``). The author then adds sub-features, references, and
functional_claims, and — to validate the part — a sibling ``<slug>.md``.

Usage:
    plasmidpedia new --name "dif (E. coli)" --like cer --from "U00096.3:1590750..1590777:-" --pmid 11114887
    plasmidpedia new --name PphlF --part-type promoter --type promoter --sequence tctga...
    plasmidpedia new --name bla --part-type resistance --type CDS --sequence-file bla.txt \
        --source-accession UniProt:P62593
    plasmidpedia new --name "pBR322 pas/DnaA" --part-type origin --type regulatory \
        --from J01749:2352..2447:- --pmid 6279609

``--like <slug>`` files the part as a similar one in the catalog is filed: its type, kinds, feature type and
Sequence Ontology term. Without it, give ``--part-type`` and ``--type``.

``--from ACC:start..end[:-]`` fetches the bases from the deposit itself
(GenBank 1-based inclusive coordinates; ``:-`` for the reverse complement;
start > end wraps a circular record) and writes the accession and span into
``provenance.sequence_source``, so the part starts sourced to a real record.
``UniProt:P12345`` (no span) takes a whole protein. ``--pmid`` (repeatable)
adds a reference built from PubMed's own record.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from plasmidpedia.parts import read_part
from plasmidpedia.paths import PARTS

from plasmidpedia.model.genbank import SCHEMA_VERSION
from plasmidpedia.model.ontology import TYPING_QUALIFIERS, so_for
from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.sources.pubmed import fetch_references
from plasmidpedia.sources.records import fetch
from plasmidpedia.sources.web import load_env


def slugify(name: str) -> str:
    """``dif (E. coli)`` -> ``dif_E_coli``; a point stays only before a digit (``Cas13X.1``)."""
    slug = re.sub(r"[^A-Za-z0-9.\-]+", "_", re.sub(r"\.(?!\d)", " ", name)).strip("_")
    return slug or "part"


_SPAN = re.compile(r"^(?P<acc>[A-Za-z0-9_.]+):(?P<s>\d+)\.\.(?P<e>\d+)(?::(?P<strand>[-+]))?$")


def parse_from(spec: str) -> tuple[str, str, int | None, int | None, int]:
    """``J01749:2352..2447:-`` -> ("nuccore", "J01749", 2352, 2447, -1);
    ``UniProt:P0A9F3`` -> ("uniprot", "P0A9F3", None, None, 1);
    ``NCBI:AAA24053.1`` (an NCBI protein) -> ("protein", "AAA24053.1", None, None, 1)."""
    spec = spec.strip()
    if spec.lower().startswith("uniprot:"):
        return "uniprot", spec.split(":", 1)[1], None, None, 1
    if spec.lower().startswith("ncbi:"):
        return "protein", spec.split(":", 1)[1], None, None, 1
    m = _SPAN.match(spec)
    if not m:
        raise ValueError(f"--from wants ACC:start..end[:-], UniProt:ACC or NCBI:PROTEIN_ACC, got {spec!r}")
    return ("nuccore", m["acc"], int(m["s"]), int(m["e"]), -1 if m["strand"] == "-" else 1)


def slice_record(record: str, start: int, end: int, strand: int) -> str:
    """Bases ``start..end`` (1-based, inclusive) of a record; start > end wraps
    the origin of a circular record; strand -1 reverse-complements."""
    if not (1 <= start <= len(record) and 1 <= end <= len(record)):
        raise ValueError(f"span {start}..{end} lies outside the {len(record)} bp record")
    seq = record[start - 1:end] if start <= end else record[start - 1:] + record[:end]
    return reverse_complement(seq) if strand == -1 else seq


def source_text(acc: str, start: int | None, end: int | None, strand: int, n: int) -> str:
    """The source as the part's page reads it (AUTHORING.md), with two things only the author knows left to fill in."""
    if start is None:
        return f"{acc if acc.startswith('NCBI') else 'UniProt ' + acc} (FILL IN: what the record is), the whole {n} aa."
    span = f"complement({start}..{end})" if strand == -1 else f"{start}..{end}"
    return f"{acc} (FILL IN: what the record is) {span}, identical over {n} bp. FILL IN: why the part begins and ends here."


def filed_like(part: dict) -> dict:
    """How a part of the catalog is filed: type, kinds, feature type, and the qualifiers that say what the feature is."""
    main = part["features"][0]
    return {"part_type": part["part_type"], "subtypes": part.get("subtypes", []), "type": main["type"],
            "typing": {k: v for k, v in main["qualifiers"].items() if k in TYPING_QUALIFIERS},
            "so": [x for x in main["qualifiers"].get("db_xref", []) if x.startswith("SO:")][:1]}


def build_skeleton(name: str, feature_type: str, sequence: str, *,
                   synonyms: list[str] | None = None, note: str = "",
                   source_accession: str = "",
                   regulated_by: list[str] | None = None,
                   collections: list[str] | None = None,
                   typing: dict[str, list[str]] | None = None,
                   hosts: list[str] | None = None,
                   part_type: str = "", subtypes: list[str] | None = None,
                   so_term: list[str] | None = None) -> dict:
    """A schema-valid canonical-record dict with only the main feature filled in.

    ``sequence`` must come from a cited source (never from memory); the
    provenance block records a placeholder for that citation to force the author
    to fill it. Sub-features / references / functional_claims start empty."""
    seq = sequence.strip()
    if not seq:
        raise ValueError("a part needs a sequence (sourced from a cited reference)")
    is_protein = bool(set(seq.upper()) - set("ACGTUN"))
    slug = slugify(name)
    q: dict[str, list[str]] = {"label": [name]}
    if synonyms:
        q["synonym"] = list(synonyms)
    if note:
        q["note"] = [note]
    for key, vals in (typing or {}).items():  # regulatory_class / rpt_type / ...
        q[key] = list(vals)
    xrefs: list[str] = []
    so = so_for(feature_type, qualifiers=q)
    if so_term or so:
        xrefs.append(so_term[0] if so_term else so[0])
    if source_accession:
        xrefs.append(source_accession)
    if xrefs:
        q["db_xref"] = xrefs
    if regulated_by:
        q["regulated_by"] = list(regulated_by)
    if collections:
        q["collection"] = list(collections)
    data = {
        "schema_version": SCHEMA_VERSION,
        "slug": slug,
        "locus": slug[:16] or "part",
        "id": slug[:16] or "part",
        "description": note or name,
        "molecule_type": "protein" if is_protein else "DNA",
        **({"part_type": part_type} if part_type else {}),
        **({"subtypes": list(subtypes)} if subtypes else {}),
        "locus_annotations": {"topology": "linear"},
        "sequence": seq,
        "references": [],
        "features": [{
            "type": feature_type,
            "start": 0,
            "end": len(seq),
            "strand": 1,
            "qualifiers": q,
        }],
        "provenance": {
            "created_by": "add-part",
            "sequence_source": "FILL IN: cite the primary/registry source the sequence is from",
        },
        "functional_claims": [],
    }
    if hosts:   # optional: the organisms it is meant to work in (schema/hosts.json)
        data = {**{k: v for k, v in data.items() if k not in ("provenance", "functional_claims")},
                "hosts": list(hosts), "provenance": data["provenance"],
                "functional_claims": data["functional_claims"]}
    return data


def main() -> None:
    ap = argparse.ArgumentParser(description="Scaffold a new canonical part JSON.")
    ap.add_argument("--name", required=True)
    ap.add_argument("--like", metavar="SLUG",
                    help="file it as this part of the catalog is filed; then --part-type and --type are not needed")
    ap.add_argument("--part-type",
                    help="what the part is filed under, from schema/part_types.json "
                         "(promoter, resistance, tag, ...)")
    ap.add_argument("--type",
                    help="GenBank feature type (promoter, CDS, terminator, RBS, ...)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--sequence", help="the part sequence (DNA, or protein aa)")
    g.add_argument("--sequence-file", help="read the sequence from this file")
    g.add_argument("--from", dest="from_", metavar="ACC:START..END[:-]",
                   help="fetch the bases from a GenBank record (1-based, inclusive; :- reverse "
                        "complement), UniProt:ACC or NCBI:PROTEIN_ACC for a whole protein")
    ap.add_argument("--pmid", action="append", default=[],
                    help="add a reference built from this PubMed record (repeatable)")
    ap.add_argument("--synonym", action="append", default=[])
    ap.add_argument("--note", default="")
    ap.add_argument("--source-accession", default="",
                    help="UniProt:Pxxxxx / NCBI:... for a coding part")
    ap.add_argument("--variant-of", action="append", default=[],
                    help="the catalog part this one is a variant of (repeatable)")
    ap.add_argument("--regulated-by", action="append", default=[])
    ap.add_argument("--collection", action="append", default=[])
    ap.add_argument("--host", action="append", default=[],
                    help="an organism or host group the part is meant to work in, repeatable, "
                         "from schema/hosts.json (e_coli, bacteria, pseudomonas, bacillus, "
                         "..., s_cerevisiae, yeast, "
                         "mammalian, insect, zebrafish, plants, in_vitro, any)")
    ap.add_argument("--qualifier", action="append", default=[], metavar="KEY=VALUE",
                    help="a typing qualifier of the main feature, repeatable: "
                         f"{', '.join(TYPING_QUALIFIERS)} (e.g. regulatory_class=enhancer, "
                         "rpt_type=inverted, mobile_element_type=transposon:Tn7)")
    args = ap.parse_args()
    like: dict = {}
    if args.like:
        like = filed_like(read_part(args.like) or sys.exit(f"--like: no part {args.like}"))
    args.part_type, args.type = args.part_type or like.get("part_type"), args.type or like.get("type")
    if not (args.part_type and args.type):
        ap.error("give --like <a similar part>, or both --part-type and --type")
    same = like.get("type") == args.type and like.get("part_type") == args.part_type      # unless the author chose another
    typing: dict[str, list[str]] = {}
    for kv in args.qualifier:
        key, sep, val = kv.partition("=")
        if not sep or key not in TYPING_QUALIFIERS or not val:
            sys.exit(f"--qualifier {kv!r}: expected KEY=VALUE with KEY one of "
                     f"{', '.join(TYPING_QUALIFIERS)}")
        typing.setdefault(key, []).append(val)
    if same and not typing:
        typing = like["typing"]

    load_env()
    source = None
    if args.from_:
        kind, acc, start, end, strand = parse_from(args.from_)
        record = fetch(kind, acc)
        if not record:
            sys.exit(f"could not fetch {acc}")
        seq = record if start is None else slice_record(record, start, end, strand)
        source = source_text(("NCBI protein " if kind == "protein" else "") + acc, start, end, strand, len(seq))
        if kind == "uniprot" and not args.source_accession:
            args.source_accession = f"UniProt:{acc}"
        if kind == "protein" and not args.source_accession:
            args.source_accession = f"NCBI:{acc}"
        if kind == "nuccore" and not args.source_accession:
            args.source_accession = f"GenBank:{acc}"
    else:
        seq = (Path(args.sequence_file).read_text(encoding="utf-8")
               if args.sequence_file else args.sequence)
    seq = "".join(seq.split())  # tolerate wrapped/whitespaced input
    data = build_skeleton(
        args.name, args.type, seq, synonyms=args.synonym, note=args.note,
        source_accession=args.source_accession, regulated_by=args.regulated_by,
        collections=args.collection, typing=typing, hosts=args.host,
        part_type=args.part_type, subtypes=like["subtypes"] if same else None,
        so_term=like["so"] if same and not args.qualifier else None)
    if source:
        data["provenance"]["sequence_source"] = source
    if args.variant_of:
        data["features"][0]["qualifiers"]["variant_of"] = args.variant_of
    if args.pmid:
        data["references"] = fetch_references(args.pmid)
    if data["molecule_type"] == "protein" and not args.source_accession:
        print("WARNING: protein parts must defer biology to UniProt — re-run with "
              "--source-accession UniProt:Pxxxxx (or NCBI:...). Do NOT annotate "
              "residue-level features; link to UniProt/InterPro/AlphaFold instead.",
              file=sys.stderr)
    out = PARTS / "candidate" / f"{data['slug']}.json"
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(f"wrote {out}")
    print("Next: replace each FILL IN, write the description, and add what you have a source for\n"
          "(references, features inside it, functional_claims). Then:\n"
          f"    plasmidpedia check sources --slug {data['slug']}    # the deposit holds these bases\n"
          f"    plasmidpedia source-text --slug {data['slug']}      # what the page will say of the source\n"
          "    plasmidpedia check")
