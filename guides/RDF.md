# The catalog as RDF

`plasmidpedia build rdf` writes the whole catalog as a graph: `catalog.ttl`, the same as `catalog.jsonld`, and `vocabulary.ttl`
with the terms of our own. They are on the [website](https://plasmidpedia.github.io/downloads/) and in each release. Nobody
writes RDF by hand: it is made from the part files, so the two cannot disagree. [`QUERIES.md`](QUERIES.md) has queries to start
from. There is no query server: load the file with any RDF library.

## Addresses

Everything has a permanent address under `https://w3id.org/seqmake/parts/`, which leads to wherever the site is
([`w3id/README.md`](../w3id/README.md)).

| Thing | Address |
|---|---|
| a part | `…/part/<slug>` |
| its sequence, its n-th feature, a statement | `…/part/<slug>_sequence`, `…/part/<slug>_feature_<n>`, `…/part/<slug>_statement_<id>` |
| a collection | `…/collection/<id>` |
| our own terms (`cat:`) | `…/ns#` |
| a paper, a term of SO or SBO | `https://identifiers.org/pubmed:<number>`, `https://identifiers.org/SO:<number>` |

A retired part keeps its address. It is no `sbol:Component` any more, but `owl:deprecated`, with its old name, the reason
(`skos:historyNote`) and what replaced it (`dcterms:isReplacedBy`).

## What is said in whose words

Where a standard has a term, we use it: SBOL3 for the structure, the Sequence Ontology for what an element is, SBO for
regulation, Dublin Core, SKOS and PROV-O for names and sources. Our own `cat:` terms cover the rest. Each is defined in
`plasmidpedia/model/vocabulary.py` and on the [vocabulary page](https://plasmidpedia.github.io/vocabulary/), and a test refuses
an undefined one.

| In the part file | In the graph |
|---|---|
| the part, `molecule` | `sbol:Component`, `sbol:type` |
| `role`, or the term its `genbank_type` stands for | `sbol:role` |
| `name`, `description`, `synonyms` | `dcterms:title`, `dcterms:description`, `skos:altLabel` |
| `sequence` | `sbol:Sequence` |
| `features` | `sbol:SequenceFeature` with an `sbol:Range`, counted from 1 |
| `references` | `dcterms:references` |
| `records` | `cat:record`, and `rdfs:seeAlso` to the entry itself |
| `source` | `prov:wasDerivedFrom` on the sequence, to the record it was taken from |
| `hosts` | `cat:hostTaxon` to the NCBI Taxonomy |
| `marker` | `cat:selectedWith` to the substance in ChEBI |
| `links.cognate` | `cat:worksWith`, on both parts |

The numbers of substances and organisms stand once, in `schema/substances.json` and `schema/hosts.json`. Where no entry fits
there is none: an address is never guessed.

**Regulation** is given twice: as `cat:regulatedBy` and `cat:regulates`, which is easy to ask for, and as an
`sbol:Interaction` between the protein and its site. The interaction is an inhibition or a stimulation only when a statement of
the part names the protein as its `repressor` or `activator`. Otherwise it is a control, without a direction.

**A statement** is a node of its own, `cat:Statement`, so that its source stays with it: the sentence (`rdfs:label`), its
`cat:statementType`, `cat:value`, `cat:confidence` and `cat:status`, the paper (`prov:wasDerivedFrom`) with the words quoted
(`cat:sourceQuote`), and who wrote it (`prov:wasGeneratedBy`). One that was replaced is left out. The facts people compare are
also there as numbers or addresses:

| Statement | Terms |
|---|---|
| inducer | `cat:inducer` (the name), `cat:inducerSubstance` (ChEBI) |
| copy number | `cat:copiesMin`, `cat:copiesMax`, `cat:copyUnit`, `cat:measuredOn` (the plasmid), `cat:measuredIn` (the host) |
| host range | `cat:shownIn`, `cat:shownNotIn` |
| fluorescence | `cat:excitationPeak`, `cat:emissionPeak`, in nm |

## Checks

`plasmidpedia/check/shapes.ttl` (SHACL) says what every graph must satisfy: each part has a role and a sequence, each feature
lies within it, each statement has a source. The tests build the graph, check it against the shapes, and run every query of
`QUERIES.md`.
