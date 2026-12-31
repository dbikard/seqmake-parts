# How Plasmidpedia relates to other parts resources

> Where this project sits among the existing biological-parts software ecosystem,
> what gap it fills, and how it should relate to the incumbents.

This review was prompted by Plahar *et al.*, **"BioParts: A Biological Parts
Search Portal and Updates to the ICE Parts Registry Software Platform"**
(*ACS Synth. Biol.* 2021, 10, 2649–2660,
[doi:10.1021/acssynbio.1c00263](https://doi.org/10.1021/acssynbio.1c00263)) and
extends the comparison to the wider ecosystem it situates itself in —
**SynBioHub**, the **iGEM Registry**, **Addgene**, and the commercial tools
(**Benchling**, **TeselaGen**). It says what kind of artifact this
project is, what it is *not*, and how it fits beside the systems below.

## TL;DR

The incumbents are **platforms** — multi-user servers that *store, share, and
search* parts contributed by many labs, optimized for breadth, deposition
workflow, and physical-sample logistics. This project is not a platform; it is a
**curated, machine-readable knowledge base** optimized for the one
thing the platforms treat as a free-text afterthought: the **functional
knowledge** about a part (what induces it, its dynamic range, host range,
mechanism) carried as typed, individually **provenance-tracked, confidence-rated,
checked claims**. The strategic position is *complementary, not
competitive*: we should be a high-quality, FAIR data **source** that the
incumbents' search portals index and the standards (SBOL3/RDF) let everyone
federate — not another server to run.

## What the BioParts / ICE paper describes

The paper has two parts, both from the JBEI/Agile BioFoundry group:

1. **ICE 5.9** — a modernization of JBEI-ICE (Inventory of Composable Elements),
   the open-source (BSD) parts-registry *platform* first published in 2012. ICE
   stores plasmids, strains, parts, seeds, and proteins with fine-grained access
   control, sample/LIMS tracking (incl. Addgene/GenScript links), bulk
   spreadsheet editing, audit history, BLAST auto-annotation, and import/export
   in GenBank/FASTA/**SBOL**/GFF3. The rewrite swapped Adobe Flex for
   **OpenVectorEditor** (TeselaGen's React sequence editor) and SOAP for a
   **REST API**.
2. **Web of Registries + BioParts (bioparts.org)** — ICE instances federate
   peer-to-peer via hashed secure tokens into a distributed parts database, and
   **bioparts.org** is a Google-style search portal that *indexes* >10 public
   sources (NCBI, iGEM, SynBioHub, Addgene, public ICE registries) and lets
   anyone search by **keyword or sequence fragment (BLAST)**, with a REST API and
   an autoannotation service. The indexer deliberately **does not duplicate
   sequences**; it points back to the source of record.

Their stated future work — SBOL support in BioParts, version control, and
**provenance tracking of entries** — is notable: it is exactly the territory this
project already treats as its core, not a roadmap item.

## The landscape, by what each thing actually *is*

| System | Kind | Optimized for | Data model | Hosting | Functional knowledge? |
|---|---|---|---|---|---|
| **JBEI-ICE** | Registry platform (server) | Lab/institution part+strain inventory, sample tracking, access control | Relational (Hibernate ORM); SBOL/GenBank I/O | Self-hosted instances, federated | Free-text fields / custom fields |
| **BioParts (bioparts.org)** | Federated **search portal** | Find a part across many registries by keyword/sequence | Index over external sources (no copy of record) | Single hosted portal + API | No — it ranks and links out |
| **SynBioHub** | **Design** repository | Storing/sharing SBOL designs, SPARQL over a triplestore | **SBOL2/3 → RDF** (Virtuoso), native | Self-hosted + federated; hub at synbiohub.org | Structured where SBOL captures it; mostly design structure |
| **iGEM Registry** (parts.igem.org) | Community catalog | BioBrick parts contributed by iGEM teams | Per-part wiki pages + characterization data | Single hosted site | Crowd-sourced, uneven free-text/datasheets |
| **Addgene** | **Physical** repository | Ordering real plasmid DNA; QC'd maps | Curated plasmid records + sequence | Single hosted service | Publication-linked, free-text |
| **NCBI (GenBank/RefSeq)** | Sequence archive | Authoritative sequence + feature records | GenBank/INSDC | Hosted | Feature qualifiers, not part-level function |
| **Benchling / TeselaGen** | Commercial DBTL suites | End-to-end design–build–test in industry | Proprietary | SaaS | Rich but closed/per-tenant |
| **This project** | Curated **knowledge base** (dataset) | *Trustworthy, queryable functional knowledge per part* | Canonical JSON → GenBank + **SBOL3/RDF**, with a claims layer | **Static files in git** (no server) | **Yes — first-class, per-claim provenance/confidence/review** |

Two structural observations fall out of the table:

- **Almost everything in the field is a *server*.** ICE, SynBioHub, iGEM,
  Addgene, Benchling are all multi-tenant applications you log into, deposit to,
  and search. Their hard problems are access control, deposition UX, federation,
  and sample logistics. BioParts is a server *about* those servers.
- **Functional knowledge is everywhere a second-class citizen.** Across the
  platforms, *what a part does* — its inducer, fold-change/dynamic range,
  strength class, host range, mechanism, and the **evidence** for each — lives in
  free-text descriptions, wiki prose, or attached datasheets. It is rarely
  typed, almost never carries machine-readable per-fact provenance and
  confidence, and is not independently queryable or correctable. SBOL/SynBioHub
  model design *structure* well; the *characterization* story is thinner and
  uneven.

That second observation is the gap this project is built around.

## Where this project sits

**Plasmidpedia** is deliberately **not** another registry platform, federated
search portal, or physical repository. It is a **standalone, reusable dataset** —
a provenance-tracked knowledge base of standard parts — with a few defining
choices that distinguish it from everything in the table above:

1. **Functional knowledge is the product, modeled as data.** Each part carries
   typed `functional_claims` (inducer, repression/induction dynamic range,
   strength class, host range, mechanism). Every claim is *self-describing*: it
   travels with its **source** (PMID/DOI plus a verbatim quote and a
   figure/table/page locator), its **extraction provenance** (method, asserting
   agent, source doc), a **confidence**, and whether a **second agent has checked
   it against the source** (`pending`, `verified`, `flagged`), with a `supersedes`
   pointer for corrections. This is the nanopublication idea applied to parts
   characterization — and it is the thing the incumbents leave in prose.

2. **One canonical source, three FAIR projections.** The authored truth is a
   schema-validated `<slug>.json`; from it we deterministically generate the
   downloadable **GenBank**, the `catalog.json` manifest, and an **RDF graph
   (SBOL3 + Sequence Ontology + SBO)** that is SPARQL-queryable and **federates
   with UniProt**. We *reuse standards and invent almost nothing* — exactly the
   SBOL/FAIR direction the BioParts authors point at as future work, treated here
   as the foundation.

3. **Git is the database; static files are the deployment.** No server to run,
   no instance to join, no access tokens. Correction and provenance are the git
   history; permanence (future public nanopublications) is minted only for
   settled claims. This sidesteps the entire operational burden that defines the
   platforms — at the cost of their multi-user/deposition/logistics features,
   which is a trade we *want* to make.

4. **Permanent, host-independent identity.** Parts and collections resolve under
   `https://w3id.org/seqmake/parts/`, so cited IRIs survive a change of hosting or
   repo name — a FAIR property the single-hosted portals don't guarantee.

5. **AI-authored, but transparent about it.** The KB is openly experimental and
   AI-generated, and turns that into a discipline: a deterministic generator +
   validation gate around a stochastic author, and per-claim trust metadata so a
   reader checks the source, confidence, and check status rather than trusting the
   record wholesale. None of the incumbents surface trust at the granularity of a
   single fact.

In one sentence: **the platforms answer "where can I find/get this part?"; this
project answers "what does this part do, how confident are we, and what's the
evidence?" — as data, not prose.**

It has no accounts, deposits, samples or access control: for a lab inventory or for DNA in a tube, use the
platforms above.

The name differs from JBEI's **BioParts** on purpose. The permanent addresses of the data are under
`https://w3id.org/seqmake/parts/` (see [`w3id/README.md`](../w3id/README.md)).

## Sources

- Plahar, H. A.; Rich, T. N.; Lane, S. D.; *et al.* BioParts: A Biological Parts
  Search Portal and Updates to the ICE Parts Registry Software Platform.
  *ACS Synth. Biol.* **2021**, *10*, 2649–2660.
  [doi:10.1021/acssynbio.1c00263](https://doi.org/10.1021/acssynbio.1c00263)
- Ham, T. S.; *et al.* Design, implementation and practice of JBEI-ICE.
  *Nucleic Acids Res.* **2012**, *40*, e141.
- McLaughlin, J. A.; *et al.* SynBioHub: A Standards-Enabled Design Repository
  for Synthetic Biology. *ACS Synth. Biol.* **2018**, *7*, 682–688; and
  Mante, J.; *et al.* Extending SynBioHub's Functionality with Plugins.
  *ACS Synth. Biol.* **2020**, *9*, 1216–1220.
- McLaughlin, J. A.; *et al.* The Synthetic Biology Open Language (SBOL) v3.
  *Front. Bioeng. Biotechnol.* **2020**, *8*, 1009.
- Wilkinson, M. D.; *et al.* The FAIR Guiding Principles. *Sci. Data* **2016**,
  *3*, 160018.
- iGEM Registry of Standard Biological Parts (parts.igem.org); Addgene
  (addgene.org); bioparts.org.
- This repository: [`README.md`](../README.md), [`RDF.md`](RDF.md),
  [`MAINTAINING.md`](MAINTAINING.md), [`AUTHORING.md`](../AUTHORING.md),
  [`schema/part.schema.json`](../schema/part.schema.json).
