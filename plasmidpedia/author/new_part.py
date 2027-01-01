"""Start the file of a new part (``parts/<slug>.json``): its sequence from the deposit, its type, and what is left to fill in.

Usage:
    plasmidpedia new --name "dif (E. coli)" --like cer --from "U00096.3:1590750..1590777:-" --pmid 11114887
    plasmidpedia new --name PphlF --type promoter --genbank-type promoter --sequence tctga...
    plasmidpedia new --name bla --type resistance --genbank-type CDS --sequence-file bla.txt \
        --record UniProt:P62593
    plasmidpedia new --name "pBR322 pas/DnaA" --type origin --genbank-type regulatory \
        --from J01749:2352..2447:- --pmid 6279609

``--like <slug>`` files the part as a similar one in the catalog is filed: its type, kinds, GenBank type and
Sequence Ontology term. Without it, give ``--type`` and ``--genbank-type``.

``--from ACC:start..end[:-]`` fetches the bases from the deposit itself
(GenBank 1-based inclusive coordinates; ``:-`` for the reverse complement;
start > end wraps a circular record) and writes the accession and span into
``sequence_source``, so the part starts sourced to a real record.
``UniProt:P12345`` (no span) takes a whole protein. ``--pmid`` (repeatable)
adds a reference, and the details of the paper to ``data/papers.json``.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

from plasmidpedia.author.variants import features_for
from plasmidpedia.model.ontology import TYPING_QUALIFIERS, role
from plasmidpedia.model.part_format import VERSION, is_protein, tidy
from plasmidpedia.model.sequence import reverse_complement
from plasmidpedia.parts import names, part_file, read_papers, read_part, write_papers, write_part
from plasmidpedia.sources import pubmed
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
    """How a part of the catalog is filed: its type and kinds, its GenBank type and what says more of that, its term."""
    return {k: part[k] for k in ("type", "subtypes", "genbank_type", *TYPING_QUALIFIERS, "role") if k in part}


def skeleton(name: str, sequence: str, **said) -> dict:
    """A part with this name and sequence and the fields ``said``, as its file has them. The sequence comes from a cited
    source, never from memory, so the field that names it stands there to be filled in."""
    if not (seq := "".join(sequence.split())):
        raise ValueError("a part needs a sequence (from a cited source)")
    part = {"format": VERSION, "slug": slugify(name), "name": name, "description": "FILL IN: what it is and what it is used for",
            "molecule": "protein" if set(seq.upper()) - set("ACGTUN") else "DNA", "sequence": seq,
            "sequence_source": "FILL IN: the public record the sequence is from", **said}
    if not role(part["genbank_type"], part):
        raise ValueError(f"the GenBank type {part['genbank_type']!r} has no Sequence Ontology term (plasmidpedia/model/ontology.py)")
    return tidy(part)


def slug_of(name: str) -> str:
    """The slug of a part given by its slug or its name."""
    known = names()
    return name if name in known else next((s for s, n in known.items() if n.lower() == name.lower()), None) or sys.exit(f"no part is called {name!r}")


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Start the file of a new part.")
    ap.add_argument("--name", required=True)
    ap.add_argument("--like", metavar="SLUG",
                    help="file it as this part of the catalog is filed; then --type and --genbank-type are not needed")
    ap.add_argument("--type",
                    help="the type it is filed under, from schema/part_types.json "
                         "(promoter, resistance, tag, ...)")
    ap.add_argument("--genbank-type",
                    help="its type in a GenBank file (promoter, CDS, terminator, RBS, ...)")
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
    ap.add_argument("--record", default="",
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
    return ap


def _typing(qualifiers: list[str]) -> dict[str, str | list[str]]:
    """``rpt_type=inverted`` as the field of a part file; only ``rpt_type`` can have several values."""
    out: dict[str, str | list[str]] = {}
    for kv in qualifiers:
        key, _, val = kv.partition("=")
        if key not in TYPING_QUALIFIERS or not val:
            sys.exit(f"--qualifier {kv!r}: expected KEY=VALUE with KEY one of {', '.join(TYPING_QUALIFIERS)}")
        out[key] = [*out.get(key, []), val] if key == "rpt_type" else val
    return out


def _from_record(spec: str) -> tuple[str, str, str]:
    """(the sequence, what the page says of its source, the accession to link) for ``--from``."""
    kind, acc, start, end, strand = parse_from(spec)
    record = fetch(kind, acc)
    if not record:
        sys.exit(f"could not fetch {acc}")
    seq = record if start is None else slice_record(record, start, end, strand)
    source = source_text(("NCBI protein " if kind == "protein" else "") + acc, start, end, strand, len(seq))
    return seq, source, {"uniprot": "UniProt", "protein": "NCBI", "nuccore": "GenBank"}[kind] + f":{acc}"


def main() -> None:
    ap = _parser()
    args = ap.parse_args()
    like = filed_like(read_part(args.like) or sys.exit(f"--like: no part {args.like}")) if args.like else {}
    filed = {"type": args.type or like.get("type"), "genbank_type": args.genbank_type or like.get("genbank_type")}
    if not all(filed.values()):
        ap.error("give --like <a similar part>, or both --type and --genbank-type")
    if any(like.get(k) != v for k, v in filed.items()):
        like = {}                       # the author files it elsewhere
    typing = _typing(args.qualifier)
    if typing:                          # said more closely than the similar part
        like = {k: v for k, v in like.items() if k in ("type", "subtypes", "genbank_type")}

    load_env()
    source, record = {}, args.record
    if args.from_:
        seq, text, found = _from_record(args.from_)
        source, record = {"sequence_source": text}, record or found
    else:
        seq = Path(args.sequence_file).read_text(encoding="utf-8") if args.sequence_file else args.sequence
    links = {"variant_of": [*map(slug_of, args.variant_of)], "regulated_by": [*map(slug_of, args.regulated_by)]}
    part = skeleton(args.name, seq, **{**like, **filed, **typing, **source}, synonyms=args.synonym, hosts=args.host, note=args.note,
                    collection=args.collection, records=[record] if record else [], links={k: v for k, v in links.items() if v},
                    references=[f"pmid:{n}" for n in args.pmid])
    if not args.host:
        part = tidy({**part, "hosts": ["FILL IN: where it is used, from schema/hosts.json" + (f" ({args.like} has {', '.join(said)})" if args.like and (said := read_part(args.like).get("hosts")) else "")]})
    if is_protein(part) and not record:
        print("No UniProt entry given. If the protein has one, add it (--record UniProt:P12345): its domains and active sites "
              "come from there. Designed proteins often have none.", file=sys.stderr)
    if there := part_file(part["slug"]):
        sys.exit(f"{there} exists already")
    if len(args.variant_of) == 1 and (marks := features_for(part, read_part(part["links"]["variant_of"][0]))):
        part["features"] = marks
        print(f"marked how it differs from {args.variant_of[0]}: {'; '.join(f['name'] for f in marks)}")
    if args.pmid:
        write_papers(read_papers() | pubmed.papers(args.pmid))
    print(f"wrote {write_part(part)}")
    print("Next: replace each FILL IN, and add what you have a source for\n"
          "(references, features inside it, statements). Then:\n"
          f"    plasmidpedia check sources --slug {part['slug']}    # the deposit holds these bases\n"
          f"    plasmidpedia source-text --slug {part['slug']}      # what the page will say of the source\n"
          "    plasmidpedia check")
