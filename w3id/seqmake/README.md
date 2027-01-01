# `/seqmake/` — permanent identifiers of Plasmidpedia

`https://w3id.org/seqmake/parts/` is the permanent base IRI of **Plasmidpedia**,
a knowledge base of biological DNA parts projected to RDF
(SBOL3 + Sequence Ontology + SBO). These host-independent IRIs are what the data
publishes and cites; the [`.htaccess`](.htaccess) here forwards them to the live
site (currently GitHub Pages), so the host or repo name can change without
breaking any IRI. `parts/…` is the first dataset under the prefix.

## Resolution

| IRI | Redirects to |
|---|---|
| `https://w3id.org/seqmake/parts/` | catalog home |
| `https://w3id.org/seqmake/parts/part/<slug>` | that part's page |
| `https://w3id.org/seqmake/parts/collection/<id>` | that collection's page |
| `https://w3id.org/seqmake/parts/ns#<term>` | the definition of the term (`/vocabulary/`) |
| `https://w3id.org/seqmake/parts/catalog.ttl` (`.jsonld` / `.json`) | the published artifact |

All redirects are `302` — the target host may change while the IRIs stay fixed.

## Contact

This space is administered by:

David Bikard
GitHub username: [dbikard](https://github.com/dbikard)
Source / maintenance: <https://github.com/plasmidpedia/plasmidpedia.github.io> (`w3id/` directory)
