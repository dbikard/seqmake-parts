<img src="website/assets/logo/logo.svg" alt="" width="96">

# Plasmidpedia

**Know what's on your plasmid.** [Paste a sequence](https://plasmidpedia.github.io/annotate/)
and get a map of its known parts, including pieces your file may not name; what they
do and where they came from, with the papers; and how your copy differs. It runs in your browser and the sequence stays on
your computer, unless you click a BLAST link, which sends that stretch to NCBI.

[![The plasmid pUC19, annotated: its map, its sequence and a list of its parts](.github/annotated-pUC19.png)](https://plasmidpedia.github.io/annotate/?example=pUC19)

Most plasmids carry pieces that nobody in the lab can explain: where they came from,
or whether they still do anything. This project is meant to help people learn something
new about their plasmids, and to give AI agents annotations good enough to really help
with plasmid design.

Behind it is an open knowledge base of standard biological parts, each traced to the
public record its sequence comes from. Browse it at
**https://plasmidpedia.github.io/**, or take the whole of it as GenBank,
FASTA, JSON or RDF.

It holds promoters, coding sequences, terminators, ribosome binding sites, operators, origins, markers, tags and
regulators, each with its features located and named in the terms of the Sequence Ontology.

- **Each sequence names the public record it comes from**, with the coordinates: a GenBank or UniProt record, an
  Addgene plasmid, an iGEM part, an FPbase or PDB entry, a paper's supplement or a patent.
- **Each statement on what a part does cites a paper** (inducer, repressor, strength, host range, …), with the passage
  that supports it, and says whether a second reader has checked it there.
- **Parts that were wrong are retired, not deleted**: they keep a page at their permanent address saying why, and what
  replaced them.
- **Free to use** under CC BY 4.0, as GenBank, FASTA, JSON and RDF.

**Found a problem, or a part we miss?** Use the *Suggest an edit* button on
any part page, or [open an issue](https://github.com/plasmidpedia/plasmidpedia.github.io/issues/new/choose).
To make the change yourself, or have your AI agent make it: [`CONTRIBUTING.md`](CONTRIBUTING.md), one page.

> [!WARNING]
> **AI-generated, under active development.** The records were written by AI
> agents and checked by tools; no human has curated them line by line. Each part page states where
> its sequence came from, and each statement gives its source, and whether
> it has been checked there. Check those, and the cited literature, before relying
> on anything.

## Use it

- **Annotate a plasmid** in your browser: [plasmidpedia.github.io/annotate](https://plasmidpedia.github.io/annotate/).
- **In your own software:** [feature libraries](https://plasmidpedia.github.io/downloads/) for SnapGene, Benchling,
  Geneious, ApE and pLannotate, and the annotation engine for Python.
- **In a program:** [`index.json`](https://plasmidpedia.github.io/index.json) has one short entry per part,
  [`catalog.json`](https://plasmidpedia.github.io/catalog.json) everything but the sequences, and
  `https://plasmidpedia.github.io/parts/files/<slug>.json` one whole part (also `.gb`, `.fasta`, `.ttl`).
  [`FORMAT.md`](FORMAT.md) says what each field means.
- **As a graph:** [`catalog.ttl`](https://plasmidpedia.github.io/catalog.ttl), in SBOL3 and the Sequence Ontology
  ([example queries](guides/QUERIES.md), [how it is built](guides/RDF.md)).
- **With an AI agent:** point it to [`llms.txt`](https://plasmidpedia.github.io/llms.txt). It says where to look and how
  far to trust what it finds.

To get the same result later, use a [release](https://github.com/plasmidpedia/plasmidpedia.github.io/tags) rather than the newest state: the branch `releases`
holds the built files of each one. To cite Plasmidpedia, see
[`CITATION.cff`](CITATION.cff). Links under [`w3id.org/seqmake/parts`](w3id/README.md) are permanent.
Plasmidpedia is not a registry and sends out no DNA: [how it differs](guides/LANDSCAPE.md) from Addgene, the iGEM
Registry, SynBioHub and BioParts.

## Contributing

Every correction and every part is welcome. Read only the guide for what you want to do:

| You want to | Read |
|---|---|
| correct a statement, add a fact, or add one part | [`CONTRIBUTING.md`](CONTRIBUTING.md) |
| add many parts, or know every rule for a part | [`AUTHORING.md`](AUTHORING.md) |
| merge the work of others, or make a release | [`guides/MAINTAINING.md`](guides/MAINTAINING.md) |
| work on the website, the annotation page or the checks | [`DEVELOPING.md`](DEVELOPING.md) |
| send an AI agent | [`AGENTS.md`](AGENTS.md) |
| know how statements are checked | [`guides/STATEMENTS.md`](guides/STATEMENTS.md) |
| review the text of parts | [`guides/REVIEW.md`](guides/REVIEW.md) |

The data and the programs are kept apart: `parts/`, `stories/` and `data/` are what people write, `plasmidpedia/` is the program that
checks it and builds the rest, `website/` is what runs in the browser. What is built is not kept here, so a change shows only what somebody wrote. `plasmidpedia help` lists the commands.

## License

Catalog data and documentation are licensed **CC BY 4.0** (see [`LICENSE`](LICENSE)).
You may share and adapt the material with attribution.
