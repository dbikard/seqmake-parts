<img src="docs/assets/logo/logo.svg" alt="" width="96">

# Plasmidpedia

**Know what's on your plasmid.** [Paste a sequence](https://plasmidpedia.github.io/annotate/)
and get a map of its known parts, including pieces your file may not name; what they
do and where they came from, with the papers; and how your copy differs. It runs in your browser and the sequence stays on
your computer, unless you click a BLAST link, which sends that stretch to NCBI.

Most plasmids carry pieces that nobody in the lab can explain: where they came from,
or whether they still do anything. This project is meant to help people learn something
new about their plasmids, and to give AI agents annotations good enough to really help
with plasmid design.

Behind it is an open knowledge base of standard biological parts, each traced to the
public record its sequence comes from. Browse it at
**https://plasmidpedia.github.io/**, or take the whole of it as GenBank,
FASTA, JSON or RDF.

**1825 parts** for molecular cloning and synthetic biology (promoters, CDSs,
terminators, RBSs, operators, origins, markers, tags, regulators), each an
annotated record with Sequence Ontology typing and located sub-features.

- **1824 of 1825 sequences are traced to a named public source**, with the record
  and coordinates written on the part: for 1795 a database deposit (a GenBank or
  UniProt record, an Addgene plasmid, an iGEM part, an FPbase or PDB entry), for the others a paper's
  supplement or a patent, and `tools/verify_sources.py` re-fetches the cited records
  to check they carry the part's sequence. Where a lab variant drifted from the
  published form, the catalog carries the published form.
- **3103 functional claims** (inducer, repressor, strength, host range, …), each
  cited to a paper, 3103 of them with the supporting passage quoted. A second agent
  re-reads the cited source to cross-check a claim; 3058 have been cross-checked so
  far (3058 confirmed, 0 flagged).
- **Parts that were wrong are retired, not deleted**: 31 retired parts keep a page
  at their permanent IRI saying why, and what replaced them.
- **Free to use** under CC BY 4.0, as GenBank, FASTA, JSON and RDF.

**Found a problem, or a part we miss?** Use the *Suggest an improvement* button on
any part page, or [open an issue](https://github.com/plasmidpedia/plasmidpedia.github.io/issues/new/choose).
To make the change yourself, or have your AI agent make it: [`CONTRIBUTING.md`](CONTRIBUTING.md), one page.

> [!WARNING]
> **AI-generated, under active development.** The records were written by AI
> agents and checked by tools; no human has curated them line by line. Each part page states where
> its sequence came from, and each claim states its source, confidence and whether
> it has been cross-checked. Check those, and the cited literature, before relying
> on anything.

The data is published three ways from one canonical source: an **annotated
GenBank file**, the **`catalog.json`** manifest, and an **RDF graph**
(`catalog.ttl` / `catalog.jsonld`; SBOL3 + Sequence Ontology + SBO) that is
SPARQL-queryable and federates with UniProt. Protein parts **link out to UniProt**
rather than duplicating its annotation.

**Query:** see [`guides/QUERIES.md`](guides/QUERIES.md) and [`guides/RDF.md`](guides/RDF.md). **Cite:** see
[`CITATION.cff`](CITATION.cff). Permanent links live under
[`w3id.org/seqmake/parts`](w3id/README.md). Not to be confused with JBEI's
[BioParts](https://bioparts.org) search portal: [`guides/LANDSCAPE.md`](guides/LANDSCAPE.md) says
how the two differ.

## What's here

Parts are split by curation status:

- **Validated** parts (`parts/validated/`) carry a curated `.md` documentation
  page.
- **Candidate** parts (`parts/candidate/`) are awaiting a curated documentation
  page.

Every part has a page on the website: sequence viewer with its sub-features,
its curated text, functional claims, references and downloads.

```
parts/validated/<name>.json canonical part record (authored source of truth)
parts/validated/<name>.gb   annotated GenBank part, generated from the .json
parts/validated/<name>.md   curated documentation page (origin / properties / use)
parts/candidate/<name>.json canonical record for a part awaiting a documentation page
parts/candidate/<name>.gb   generated GenBank part awaiting a documentation page
catalog.json                machine-readable manifest (every part + its metadata)
catalog.ttl / .jsonld       RDF projection of the catalog (SBOL3 + Sequence Ontology + SBO)
vocabulary.ttl              the terms of our own the RDF uses, defined
schema/                     JSON Schema of a part, and the lists of types, hosts, substances and statements
FORMAT.md                   what every field means, written from the schema
tools/build_gb.py           regenerates the .gb files from the canonical .json
tools/build_catalog.py      regenerates catalog.json, index.json, llms.txt + the per-part downloads
tools/build_rdf.py          regenerates catalog.ttl + catalog.jsonld
tools/build_site.py         builds the website into site/ (templates: tools/site_templates/)
docs/assets/                vendored viewer widget, fonts and annotation engine
```

## Using the catalog

- **Browse / cite** individual parts on the website above, or download a part's
  `.gb` / FASTA from its page.
- **Programmatic access:** read `catalog.json` — the manifest of every part with
  its metadata and the **functional-knowledge layer** (claims with source,
  confidence, and review status) — or parse the `.gb` files with any GenBank
  reader (e.g. BioPython).
- **Semantic / SPARQL access:** load `catalog.ttl` (or `catalog.jsonld`) into any
  RDF store — each part is an `sbol:Component` with its Sequence Ontology role,
  sequence, sub-features, citations, collections, and promoter↔TF regulation as
  SBOL3 `Interaction`s, plus prose-derived **functional claims** (inducer,
  dynamic range, …) carried as nanopublication-shaped assertions with their
  source quote/figure, confidence, and review status. See [`guides/RDF.md`](guides/RDF.md) for
  the model and [`guides/QUERIES.md`](guides/QUERIES.md) for a SPARQL cookbook (incl. UniProt
  federation).
- This catalog is a standalone, reusable dataset with no external dependencies.

### For agents (LLM tooling)

The catalog is self-describing to LLM agents (Claude Code, Codex, …) over plain
HTTP — no plugin required. An agent should **narrow, then fetch**:

- **[`llms.txt`](https://plasmidpedia.github.io/llms.txt)** — the orientation
  entry point: what this is, the trust caveat, and where to start.
- **[`index.json`](https://plasmidpedia.github.io/index.json)** — a token-cheap
  discovery index: one compact line per part (slug, name, synonyms, type, SO
  role, status, sourced, claim count, cognate TFs), plus URL templates for the artifacts
  below. Filter here first.
- **Per-part record** `…/parts/files/<slug>.json` — one part's full canonical
  detail (sequence + located sub-features + functional claims + provenance +
  references); `.gb` / `.fasta` / `.ttl` alongside. Or pull the whole
  [`catalog.json`](https://plasmidpedia.github.io/catalog.json) at once.

Every functional claim carries its **source, confidence, and whether it has been checked against that source** —
an agent should surface those and verify against the cited literature, not
assert. AI agents wrote all of the records.

## How this fits the ecosystem

This is a curated, machine-readable **knowledge base** — not a registry platform,
search portal, or physical repository. For how it relates to ICE/BioParts,
SynBioHub, the iGEM Registry, and Addgene, and where it deliberately differs, see
[`guides/LANDSCAPE.md`](guides/LANDSCAPE.md).

## Contributing

Every correction and every part is welcome. Read only the guide for what you want to do:

| You want to | Read |
|---|---|
| correct a statement, or add one part | [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| add many parts, or know every rule for a part | [`AUTHORING.md`](AUTHORING.md), then [`guides/MAINTAINING.md`](guides/MAINTAINING.md) |
| work on the website, the annotation page or the checks | [`DEVELOPING.md`](DEVELOPING.md) |
| send an AI agent | [`AGENTS.md`](AGENTS.md) |
| use the files in your own program | [`FORMAT.md`](FORMAT.md) |
| query the data as a graph | [`guides/QUERIES.md`](guides/QUERIES.md), [`guides/RDF.md`](guides/RDF.md) |
| review the text of parts | [`guides/REVIEW.md`](guides/REVIEW.md) |

A part's record is its `<slug>.json`, checked against [`schema/part.schema.json`](schema/part.schema.json). The other
files are generated from it, and CI checks that they are up to date.

## License

Catalog data and documentation are licensed **CC BY 4.0** (see [`LICENSE`](LICENSE)).
You may share and adapt the material with attribution.
