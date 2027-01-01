# Querying the catalog (SPARQL cookbook)

The catalog is also an RDF graph: [`catalog.ttl`](https://plasmidpedia.github.io/catalog.ttl) (Turtle) and
[`catalog.jsonld`](https://plasmidpedia.github.io/catalog.jsonld) (JSON-LD). Load it into any triple
store, or locally:

```python
import rdflib
g = rdflib.Graph().parse("catalog.ttl", format="turtle")
```

`tests/test_queries.py` runs every query below against the published graph and checks
that it returns something (except the last, which needs the network).
Common prefixes:

```sparql
PREFIX sbol: <http://sbols.org/v3#>
PREFIX so:   <https://identifiers.org/SO:>
PREFIX sbo:  <https://identifiers.org/SBO:>
PREFIX cat:  <https://w3id.org/seqmake/parts/ns#>
PREFIX prov: <http://www.w3.org/ns/prov#>
PREFIX dcterms: <http://purl.org/dc/terms/>
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
```

## Promoters and the transcription factors that regulate them
```sparql
SELECT ?promoter ?tf WHERE { ?promoter cat:regulatedBy ?tf . }
```
The full SBOL3 form (with inhibition/activation polarity) is via
`sbol:hasInteraction` → `sbol:Interaction` (`sbol:type` SBO:0000169 inhibition /
SBO:0000170 stimulation, or SBO:0000168 control when no statement of the part gives the direction).

## Find every IPTG-inducible promoter
```sparql
SELECT ?part WHERE {
  ?part cat:hasFunctionalClaim ?c .
  ?c cat:inducer ?inducer .
  FILTER(CONTAINS(?inducer, "IPTG"))
}
```
…or group the whole catalog by inducer:
```sparql
SELECT ?inducer (COUNT(?part) AS ?n) WHERE {
  ?part cat:hasFunctionalClaim ?c . ?c cat:inducer ?inducer .
} GROUP BY ?inducer ORDER BY DESC(?n)
```

## Selection markers and what they confer
```sparql
SELECT ?part ?statement WHERE {
  ?part cat:hasFunctionalClaim ?c .
  ?c cat:claimType "selection_marker" ; rdfs:label ?statement .
}
```

## Functional claims with their evidence and trust
```sparql
SELECT ?part ?statement ?confidence ?checked ?source WHERE {
  ?part cat:hasFunctionalClaim ?c .
  ?c rdfs:label ?statement ; cat:confidence ?confidence ;
     cat:analysisStatus ?checked ; prov:wasDerivedFrom ?source .
}
```

## A part's annotated sub-features (with Sequence Ontology roles)
```sparql
SELECT ?label ?role WHERE {
  <https://w3id.org/seqmake/parts/part/PphlF> sbol:hasFeature ?f .
  ?f dcterms:title ?label ; sbol:role ?role .
}
```

## Which origins are compatible with p15A, and who says so
A pair that does not come up is unknown, not compatible.
```sparql
SELECT DISTINCT ?origin ?host ?tested ?source WHERE {
  <https://w3id.org/seqmake/parts/part/p15A> cat:replicon ?mine .
  ?pair a cat:RepliconPair ; cat:compatible true ; cat:replicon ?mine, ?other ;
        cat:host ?host ; cat:tested ?tested ; dcterms:references ?source .
  FILTER(?other != ?mine)
  ?other rdfs:label ?origin .
}
```

## Origins with fewer than 20 copies per cell
Copies per cell and per chromosome are different measurements: ask for one unit.
```sparql
SELECT ?origin ?min ?max ?plasmid ?host WHERE {
  ?origin cat:hasFunctionalClaim ?c .
  ?c cat:copyUnit "per cell" ; cat:copiesMin ?min ; cat:copiesMax ?max ;
     cat:measuredOn ?plasmid ; cat:measuredIn ?host .
  FILTER(?max < 20)
} ORDER BY ?max
```

## Parts that answer to a substance, by its ChEBI number
`CHEBI_50845` is doxycycline.
```sparql
SELECT ?part ?statement WHERE {
  ?part cat:hasFunctionalClaim ?c .
  ?c cat:inducerSubstance <http://purl.obolibrary.org/obo/CHEBI_50845> ; rdfs:label ?statement .
}
```

## Resistance genes that work in *Bacillus*
`NCBITaxon_1386` is the genus *Bacillus*.
```sparql
SELECT ?part ?substance WHERE {
  ?part cat:hostTaxon <http://purl.obolibrary.org/obo/NCBITaxon_1386> ; cat:selectedWith ?substance .
}
```

## Members of each collection
```sparql
SELECT ?collection ?member WHERE {
  ?collection a sbol:Collection ; sbol:member ?member .
}
```

## Protein parts and their UniProt entries
```sparql
SELECT ?part ?uniprot WHERE {
  ?part a sbol:Component ; rdfs:seeAlso ?uniprot .
  FILTER(STRSTARTS(STR(?uniprot), "http://purl.uniprot.org/uniprot/"))
}
```

## Federate with UniProt (illustrative — needs network)
Because protein parts link out with `rdfs:seeAlso` to UniProt's own entity IRIs
(`purl.uniprot.org`), you can join the catalog to UniProt's SPARQL endpoint to
pull authoritative protein facts you deliberately *don't* duplicate here:

```sparql
PREFIX up: <http://purl.uniprot.org/core/>
SELECT ?part ?proteinName WHERE {
  ?part rdfs:seeAlso ?uniprot .
  FILTER(STRSTARTS(STR(?uniprot), "http://purl.uniprot.org/uniprot/"))
  SERVICE <https://sparql.uniprot.org/sparql> {
    ?uniprot up:recommendedName ?n . ?n up:fullName ?proteinName .
  }
}
```
