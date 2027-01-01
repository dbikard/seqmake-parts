# The format of our files

<!-- Written by plasmidpedia/build/format.py from schema/. Do not edit. -->

Every part is one JSON file, and everything else is made from it. This page is written from the schema that checks
the files, so it always matches them. This is version 3.0.0.

- One part: `https://plasmidpedia.github.io/parts/files/<slug>.json`, such as [PphlF.json](https://plasmidpedia.github.io/parts/files/PphlF.json)
- All parts: [catalog.json](https://plasmidpedia.github.io/catalog.json), or the short list [index.json](https://plasmidpedia.github.io/index.json)
- As RDF: [catalog.ttl](https://plasmidpedia.github.io/catalog.ttl)
- Compatibility of plasmid origins: [data/replicons.json](https://plasmidpedia.github.io/replicons.json), and the papers it cites: [papers.json](https://plasmidpedia.github.io/papers.json)
- Where parts came from: [stories.json](https://plasmidpedia.github.io/stories.json), each story once with the parts it is about (`applies_to`)
- The schema: [part.schema.json](https://plasmidpedia.github.io/schema/part.schema.json)

A part says each thing once, and leaves out what has its usual value: a strand of 1, a linear molecule. `catalog.json` holds the same
facts for every part, without the sequence and with its terms, links and papers written out ([its fields](#the-entries-of-catalogjson-and-indexjson)).

Store the `slug` of a part, not its name. Renamed, changed and withdrawn parts are listed in
[changes.json](https://plasmidpedia.github.io/changes.json).

## A part

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `format` | text | always | The form of this file. It changes only when a program that reads the old one must be adapted. |
| `slug` | text | always | The part's name in links and file names, and the one to store. The rare renames are in changes.json. |
| `name` | text | always | Its name, as shown on a map. |
| `synonyms` | list of texts |  | Other names. |
| `description` | text | always | What the part is and what it is used for, in at most three sentences for a person at the bench. |
| `type` | text | always | The one plain word the part is filed under (see the list below). Every part has one. |
| `subtypes` | list of texts |  | The narrower kinds the part belongs to, for the types that have them (see the list below), such as 'purification' for a tag. |
| `hosts` | list of texts |  | The organisms the part is meant to work in (see the list below). |
| `marker` | text |  | For a resistance gene, the short name of the resistance it gives, such as 'AmpR'. |
| `links` | group |  | Other parts it has to do with (see below). |
| `genbank_type` | text | always | The GenBank feature key of the part as a whole. Together with 'regulatory_class', 'rpt_type' or 'mobile_element_type' it gives the Sequence Ontology term in 'role' (plasmidpedia/model/ontology.py). Promoter boxes, enhancers and polyA signals are 'regulatory', LTRs 'repeat_region', transposons 'mobile_element'. |
| `note` | text |  | What there is to know about it, as a map shows it. |
| `papers` | list of texts |  | The references that are about the part as a whole, when not all of them are. |
| `regulatory_class` | text |  | On a 'regulatory' feature, always: what kind it is, in the INSDC's words. |
| `rpt_type` | list of texts |  | On a repeat: what kind it is, in the INSDC's words, in lower case; there can be several. |
| `mobile_element_type` | text |  | On a 'mobile_element', always: what kind it is, in the INSDC's words, with its name: 'transposon:Tn10'. |
| `bound_moiety` | text |  | What binds there. |
| `role` | text |  | Its Sequence Ontology term. Left out, it follows from the GenBank feature type. |
| `records` | list of texts |  | Its numbers in other databases, such as 'GenBank:J01641' or 'UniProt:P0A9E0'. |
| `collection` | text |  | The family it belongs to, from data/collections.json. |
| `residue_numbering` | text |  | How papers count the residues of this protein. |
| `numbering_source` | text |  | Where that way of counting comes from. |
| `anchor` | text |  | For a cloning site: what its ends are tied to. |
| `variant_rationale` | text |  | For a protein part that differs from its UniProt entry on purpose: why. |
| `molecule` | one of `DNA`, `RNA`, `protein` | always | What the letters of the sequence stand for. |
| `strand` | one of `1`, `-1` |  | -1 for the other strand; left out otherwise. |
| `topology` | one of `circular` |  | 'circular' for a circular molecule; left out otherwise. |
| `sequence` | text | always | The bases, or the amino acids of a protein part. |
| `source` | group |  | The public record the sequence was taken from, and where in it. The record holds exactly this sequence there, unless 'differs' says what was changed. |
| `other_records` | list |  | Two or three other records that hold the same sequence, or nearly. |
| `source_note` | text |  | Anything else there is to say of the source, such as why the part begins and ends there. |
| `closest_deposit` | text |  | The nearest public record when none is identical, and how it differs. |
| `derived_from` | text |  | For a sequence changed on purpose: what it was made from. |
| `annotation_note` | text |  | How the features were placed, when that needs saying. |
| `features` | list |  | What lies inside the part, such as the -35 and -10 boxes of a promoter. |
| `statements` | list |  | What the part does, each statement with its source and how it was checked. |
| `references` | list of texts |  | The papers it rests on: 'pmid:8980677', or 'doi:10...'. Their titles and authors are in data/papers.json. What has no number, such as a patent, is described here. |
| `uniprot_import` | group |  | Which UniProt entry and release these come from. |
| `uniprot_features` | list |  | What UniProt or a paper says lies inside a protein part: domains, active sites, binding sites. Positions count residues from 0, the end is not included. |

## Its features

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `name` | text | always | Its name. |
| `synonyms` | list of texts |  | Other names. |
| `type` | text | always | The GenBank feature key, plus 'protein_domain' of our own. Together with 'regulatory_class', 'rpt_type' or 'mobile_element_type' it gives the Sequence Ontology term in 'role' (plasmidpedia/model/ontology.py). Promoter boxes, enhancers and polyA signals are 'regulatory', LTRs 'repeat_region', transposons 'mobile_element'. |
| `start` | whole number | always | First position, counted from 0. |
| `end` | whole number | always | The position after its last one, counted from 0: start 0 and end 6 are the first six bases. |
| `strand` | one of `1`, `-1` |  | -1 for the other strand; left out otherwise. |
| `inside` | text |  | The feature it lies in, by name, when that is not the part itself. |
| `note` | text |  | What there is to know about it. |
| `papers` | list of texts |  | The papers it rests on, each also in 'references'. A reference without a number is given by its place in that list, the first is 1. |
| `evidence` | one of `experimental`, `predicted` |  | 'experimental' when an experiment located it, 'predicted' when a rule did. |
| `regulatory_class` | text |  | On a 'regulatory' feature, always: what kind it is, in the INSDC's words. |
| `rpt_type` | list of texts |  | On a repeat: what kind it is, in the INSDC's words, in lower case; there can be several. |
| `mobile_element_type` | text |  | On a 'mobile_element', always: what kind it is, in the INSDC's words, with its name: 'transposon:Tn10'. |
| `bound_moiety` | text |  | What binds there. |
| `regulated_by` | list of texts |  | What controls it: the slug of a part, or a name when it is not in the catalog. |
| `role` | text |  | Its Sequence Ontology term. Left out, it follows from the GenBank feature type. |
| `records` | list of texts |  | Its numbers in other databases, such as 'GenBank:J01641'. |
| `codon_start` | text |  | GenBank's own field, for a coding sequence. |
| `transl_table` | text |  | GenBank's own field: the genetic code. |

## Where its sequence comes from

The fields of `source`. Each of `other_records` has the same.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `record` | text | always | The record: 'GenBank:J01749', 'NCBI:NC_000913.3' (genomes and proteins), 'UniProt:P42212', 'PDB:6I2G_B' (entry and chain), 'FPbase:mCherry', 'Addgene:46107', or the paper that prints the sequence, 'pmid:23727987'. |
| `title` | text |  | What the record is, and whose: 'pBR322; Sutcliffe 1979'. |
| `place` | text |  | Where in a paper or patent the sequence is printed: 'Supplementary Table 3, L3S2P21'. |
| `start` | whole number |  | The first base or residue in the record, counted from 1. |
| `end` | whole number |  | The last one, included. Smaller than 'start' when the part runs over base 1 of a circular record. |
| `strand` | one of `-1` |  | -1 when the part reads the other strand of the record. |
| `protein` | text |  | For a protein from a DNA record: the accession of the protein the record encodes. |
| `differs` | text |  | For a sequence changed on purpose: how the part differs from this record. |

## Its links to other parts

In `links`, each by the slug of the other part.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `variant_of` | list of texts |  | The part this one was made from. |
| `sub_region_of` | list of texts |  | The longer part it is a piece of. |
| `component` | list of texts |  | Parts it is made of. |
| `cognate` | list of texts |  | Parts it works with, such as an origin and its replication protein. |
| `related` | list of texts |  | Parts to compare it with. |
| `regulated_by` | list of texts |  | What controls it: the slug of a part, or a name when it is not in the catalog. |

## Its statements

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `id` | text | always | Its name within the part. It never changes. |
| `type` | text | always | What kind of statement it is, from schema/statement_types.json. |
| `says` | text | always | The statement, as a sentence. |
| `value` | group |  | The same as data. Some kinds of statements have a fixed form (below); in the others it is free. |
| `paper` | text |  | The paper it comes from: 'pmid:8980677', or 'doi:10...' when PubMed does not have it. If the passage you quote is in a preprint, name the preprint. Also in 'references'. |
| `url` | text |  | Address of the source, when it has no PubMed number or DOI. |
| `quote` | text |  | The passage, word for word. |
| `quote_source` | one of `review`, `catalog-doc` |  | Left out when the quote was read in the paper itself. 'review': in a review that cites it. 'catalog-doc': it is our own wording. |
| `section` | text |  | The section, such as Results. |
| `figure` | text |  | The figure, such as 'Fig 3B'. |
| `table` | text |  | The table. |
| `page` | text |  | The page. |
| `read` | one of `full_text`, `abstract`, `none` |  | How much of the source the last check could read: 'full_text', 'abstract' or 'none'. |
| `confidence` | one of `low`, `medium`, `high` | always | How well the source supports it. |
| `status` | one of `pending`, `verified`, `sources-pending`, `flagged` | always | 'verified': a second reader confirmed it in the source. 'pending': not yet read a second time. 'sources-pending': the second reader could not get the paper. 'flagged': only partly supported, or replaced. |
| `by` | text |  | Who or what wrote it. |
| `checked` | text |  | Date of the last check. |
| `comment` | text |  | What the check found. |
| `replaced_by` | text |  | The statement that replaces this one. Leave out statements that have it. |

## Its references

A paper is `pmid:` or `doi:` and its number. The list [papers.json](https://plasmidpedia.github.io/papers.json) gives the authors, title and journal of each. In the
file of a part that the website offers, `bibliography` holds them too. What has no number, such as a patent, is described in the part itself:

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `authors` | text |  | Authors, last name and initials. |
| `title` | text | always | Title of the paper. |
| `journal` | text |  | Journal, year, volume and pages. |
| `comment` | text |  | The DOI, written 'doi:10.…'. |

## Facts with a fixed form

For these kinds of statements `value` always has the same fields, so parts can be compared.


### `regulation`

Overall control logic of a regulatory region (inducible/repressible/constitutive; the TF and signal).

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `repressor` | text or list of texts |  | The protein that turns it down, named as in regulated_by. |
| `activator` | text or list of texts |  | The protein that turns it up, named as in regulated_by; one protein can be both. |

### `inducer`

The small-molecule/signal that activates or de-represses, ideally with effective concentration.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `inducer` | text or list of texts | always | As named in schema/substances.json, a list when there are several. |
| `concentration` | text |  | With its unit, as in the source. |
| `host` | text |  | Species and strain it was shown in. |
| `cells` | text |  | Cell line it was shown in. |
| `mode` | text |  | How it acts, such as 'de-repression'. |

### `constitutive`

The promoter is always on: it needs no inducer, in the host its source names.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `host` | text | always | Species or kind of cells it is always on in. |

### `strength`

Promoter strength (relative/absolute transcription initiation).

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `compared_with` | list |  | What it was compared with: its name, and how many times as strong this part is ('times': '2.2', '10-15', '0.03'), or, without a number, whether this part 'is' stronger, equal or weaker. |
| `level` | one of `strong`, `intermediate`, `weak` |  | The source's own word, when it compares with nothing in particular. |
| `host` | text |  | Species, cells or tissue it was measured in. |
| `readout` | text |  | What was measured. |
| `condition` | text |  | What else it depends on. |

### `copy_number`

Plasmid copies per cell and what sets it.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `copies` | text | always | The number in the source's own words: '21 ± 2', '40 to 300', 'about 20'. |
| `unit` | one of `per cell`, `per chromosome`, `per genome`, `copies` | always | The source's own unit, never converted; 'copies' when it names none. |
| `plasmid` | text | always | The plasmid it was measured on. |
| `host` | text | always | Species and strain. |
| `condition` | text |  | Medium, temperature, growth phase; empty when not given. |
| `with_parts` | list of texts |  | Slugs of parts the plasmid must carry for this number. |
| `without_parts` | list of texts |  | Slugs of parts it must not carry. |

### `fluorescence`

The colors of a fluorescent part: the peaks of its excitation and emission.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `excitation_nm` | number | always | Peak of excitation. |
| `emission_nm` | number | always | Peak of emission. |
| `state` | text |  | When the part has several colors: which one, as 'with calcium' or 'after violet light'. |
| `extinction_coefficient` | number |  | Per molar per centimeter. |
| `quantum_yield` | number |  | Light given out per light taken in, 0 to 1. |

### `host_range`

Organisms/contexts the part is validated or expected to work in.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `hosts` | list of texts |  | Where it was shown to work, one by one: 'Pseudomonas putida KT2440', 'human HEK293T cells'. |
| `not_in` | list of texts |  | Where it was shown not to work. |
| `plasmid` | text |  | The plasmid it was tested in. |
| `requires` | text |  | What the host must have or be given. |

### `temperature_sensitivity`

Plasmids that replicate with this part are lost when it gets too warm.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `replicates_at_c` | number |  | A temperature in °C at which its source kept the plasmid. |
| `lost_at_c` | number |  | A temperature in °C at which its source lost the plasmid. |
| `natural` | true or false |  | True when the natural plasmid is so, without a mutation. |
| `host` | text |  | Species it was shown in. |

## Compatibility of plasmid origins

Each entry of `pairs` in `data/replicons.json`.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `a` | text | always | One replicon, by its name under replicons. |
| `b` | text | always | The other. |
| `compatible` | true or false | always | True when both can be kept in one cell. |
| `host` | text | always | An id of schema/hosts.json: where the pair was tested, or what the source speaks of. |
| `tested` | true or false | always | True when an experiment of a cited source shows it. |
| `sources` | list of texts | always | Papers, each with the passage it rests on. |
| `note` | text |  | What else to know. |

## The entries of catalog.json and index.json

In `parts`. These files are built, and nobody edits them.

### `catalog.json`

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `slug` | text | always | As in the part's file. |
| `name` | text | always | As in the part's file. |
| `display_name` | text | always | The name with the resistance it gives in brackets: blaTEM-116 (AmpR). |
| `synonyms` | list of texts | always | As in the part's file. |
| `description` | text | always | As in the part's file. |
| `type` | text | always | As in the part's file. |
| `subtypes` | list of texts | always | As in the part's file. |
| `hosts` | list of texts | always | As in the part's file. |
| `marker` | text | always | As in the part's file. |
| `genbank_type` | text | always | As in the part's file. |
| `role` | text | always | The Sequence Ontology term, also when the file leaves it to the GenBank type. |
| `role_name` | text | always | The name of that term. |
| `records` | list of texts | always | As in the part's file. |
| `collections` | list of texts | always | The families it belongs to: 'collection' in the file. |
| `molecule` | text | always | As in the part's file. |
| `length` | whole number | always | Number of bases, or of residues of a protein. |
| `mass_kda` | number |  | Of a protein: its average mass in kDa, calculated from the sequence without modifications. |
| `source` | group |  | As in the part's file. |
| `other_records` | list of texts |  | As in the part's file. |
| `source_note` | text |  | As in the part's file. |
| `closest_deposit` | text |  | As in the part's file. |
| `uniprot_import` | group |  | As in the part's file. |
| `sourced` | true or false | always | Whether 'source' names the record the sequence was taken from. |
| `documented` | true or false | always | Whether the part has a longer text, parts/<slug>.md. |
| `regulated_by` | list | always | What controls it, by name, and by slug when it is a part. |
| `regulates` | list | always | The parts it controls: the same links, seen from the other side. |
| `works_with` | list | always | Its partners, whichever of the two names the other ('cognate' in the file). |
| `features` | list of texts | always | As in the file, with those imported from UniProt. 'role' and 'role_name' are always given, and 'inside' names the part itself for a feature that lies in no other. |
| `statements` | list of texts | always | As in the part's file. |
| `papers` | list of texts | always | The papers the whole part rests on, by their place in 'references' or by number. |
| `references` | list of texts | always | As in the file, each with its authors, title, journal and address. |
| `compatibility` | group |  | Of an origin: its replicon, and the origins it is or is not compatible with. |

### `index.json`

A short entry for each part, to find it.

| Field | Holds |  | Meaning |
| --- | --- | --- | --- |
| `slug` | text | always | As in catalog.json. |
| `name` | text | always | As in catalog.json. |
| `display_name` | text | always | As in catalog.json. |
| `type` | text | always | As in catalog.json. |
| `genbank_type` | text | always | As in catalog.json. |
| `role` | text | always | As in catalog.json. |
| `role_name` | text | always | As in catalog.json. |
| `molecule` | text | always | As in catalog.json. |
| `sourced` | true or false | always | As in catalog.json. |
| `n_statements` | whole number | always | How many statements it has, without those that were replaced. |
| `subtypes` | list of texts |  | As in catalog.json. |
| `hosts` | list of texts |  | As in catalog.json. |
| `has_story` | true or false |  | True when stories.json tells where it came from. |
| `synonyms` | list of texts |  | As in catalog.json. |
| `regulated_by` | list |  | As in catalog.json. |
| `works_with` | list |  | As in catalog.json. |
| `replicon` | text |  | Of an origin: its replicon in replicons.json. |
| `compatible_with` | list of texts |  | Of an origin: the origins it is compatible with. |

## Types of parts

| Type | Name | Meaning |
| --- | --- | --- |
| `promoter` | Promoter | Starts transcription of what follows it. |
| `enhancer_insulator` | Enhancer or insulator | Raises, or shields, the transcription of a gene nearby without starting it. |
| `operator` | Operator | Site where a transcription regulator binds the DNA. |
| `rbs_utr` | RBS or UTR | Part of an mRNA outside the protein that sets how well it is translated: ribosome binding sites, Kozak sequences, IRES, 5' and 3' untranslated regions. |
| `terminator` | Terminator or polyA signal | Ends a transcript. |
| `intron` | Intron or splice site | Is spliced out of an RNA, or directs its splicing. |
| `rna` | Functional RNA | Works as an RNA: guide RNA scaffolds, ribozymes, tRNAs, microRNA parts, protein-binding hairpins. |
| `origin` | Origin | Site where the copying of a plasmid starts, alone or with what sets how many copies there are. |
| `transfer` | Origin of transfer | Site where the transfer of a plasmid to another cell by conjugation starts. |
| `partition` | Centromere or partition site | Site that shares a plasmid out between the daughter cells when a cell divides. |
| `recombination_site` | Recombination site | Site recognised by a recombinase or integrase, or an arm for homologous recombination. |
| `transposon` | Transposon or T-DNA element | End of a transposon or of the T-DNA, with the sites that help it move, and insertion sequences. |
| `viral_element` | Viral element | DNA or RNA element of a virus used to build viral vectors: ITRs, LTRs, packaging signals, WPRE. |
| `cloning_site` | Cloning site | DNA that is there to be cut or replaced when cloning: multiple cloning sites, rare cutter sites, stuffers. |
| `resistance` | Resistance gene | Protects cells from an antibiotic, a drug, a herbicide or another toxic compound, so that they can be selected. |
| `marker` | Selection marker | Picks out cells without a resistance: nutritional markers, counter-selection and toxin genes, markers seen by eye or by antibody. |
| `fluorescent` | Fluorescent protein | Protein that fluoresces, or a piece of a split one. |
| `reporter` | Reporter or biosensor | Gives a signal to measure other than plain fluorescence: luciferases, beta-galactosidase, calcium sensors. |
| `regulator` | Transcription factor | Turns genes on or off: repressors, activators, and the domains that do it when fused to another protein. |
| `editing` | Genome editing protein | Protein of a CRISPR system or of another tool that cuts, marks or rewrites a chosen sequence. |
| `recombinase` | Recombinase or transposase | Moves, inserts or recombines DNA, including the phage proteins of recombineering. |
| `replication` | Replication protein | Protein that copies, keeps or transfers a plasmid. |
| `viral_protein` | Viral protein | Protein of a virus or phage used to make virus particles or carried along in viral vectors. |
| `tag` | Tag | Is fused to a protein to detect, purify, label or solubilise it. |
| `localization` | Localization signal | Sends a protein to a place in or outside the cell: nuclear localization signals, signal peptides, membrane anchors. |
| `linker_cleavage` | Linker or cleavage peptide | Joins the pieces of a fusion protein, or is where they come apart or are spliced. |
| `degron` | Degron | Makes the protein it is fused to short-lived, always or when a drug is added or removed. |
| `switch` | Light- or drug-controlled protein | Changes activity, binding or location when light shines or a small molecule is added: channelrhodopsins, light-sensitive domains, dimerizers, designer receptors. |
| `protein` | Protein | Any other protein or domain: degrons, dimerization domains, antibody regions, light-gated channels, enzymes. |

Some types have narrower kinds, for `subtypes`:

| Type | Value | Name | Meaning |
| --- | --- | --- | --- |
| `recombination_site` | `recombinase_site` | Site for Cre, FLP and similar | Short site of a recombinase that removes, flips or exchanges the DNA between two copies. |
| `recombination_site` | `att` | Attachment site (att) | Site where a phage or a mobile element inserts itself into a chromosome, used to insert plasmids. |
| `recombination_site` | `gateway` | Gateway site | Site of the Gateway cloning system. |
| `recombination_site` | `homology_arm` | Homology arm | Copy of a chromosome or virus region, for insertion by homologous recombination. |
| `tag` | `epitope` | Detection with an antibody | Short piece that an antibody or nanobody recognizes, to see or pull down the protein it is fused to. |
| `tag` | `purification` | Purification | Holds the protein on a column or resin, from which it is then released. |
| `tag` | `solubility` | Solubility | Helps the protein it is fused to fold and stay soluble. |
| `tag` | `labeling` | Labeling with a dye or biotin | Takes up a dye, biotin or another small molecule, by itself or with an enzyme. |
| `tag` | `covalent` | Covalent joining to a partner | Forms a covalent bond with a partner protein, peptide or DNA. |
| `tag` | `proximity` | Finding nearby proteins | Enzyme that marks the proteins near the one it is fused to. |
| `linker_cleavage` | `linker` | Linker | Keeps two fused proteins or domains apart. |
| `linker_cleavage` | `protease_site` | Protease site | Is cut by a protease, to remove a tag or separate two proteins. |
| `linker_cleavage` | `2a` | 2A peptide | Gives separate proteins from one mRNA. |
| `linker_cleavage` | `intein` | Self-cleaving intein | Cuts itself off the protein it is fused to. |
| `linker_cleavage` | `split_intein` | Split intein | One half of a pair that joins two protein pieces into one. |

## Organisms

With their numbers in the NCBI Taxonomy.

| Value | Name | NCBI Taxonomy |
| --- | --- | --- |
| `bacteria` | Bacteria | [2](http://purl.obolibrary.org/obo/NCBITaxon_2) |
| `e_coli` | E. coli | [562](http://purl.obolibrary.org/obo/NCBITaxon_562) |
| `pseudomonas` | Pseudomonas | [286](http://purl.obolibrary.org/obo/NCBITaxon_286) |
| `agrobacterium` | Agrobacterium | [357](http://purl.obolibrary.org/obo/NCBITaxon_357) |
| `bacteroides` | Bacteroides | [816](http://purl.obolibrary.org/obo/NCBITaxon_816) |
| `cyanobacteria` | Cyanobacteria | [1117](http://purl.obolibrary.org/obo/NCBITaxon_1117) |
| `bacillus` | Bacillus | [1386](http://purl.obolibrary.org/obo/NCBITaxon_1386) |
| `staphylococcus` | Staphylococcus | [1279](http://purl.obolibrary.org/obo/NCBITaxon_1279) |
| `clostridia` | Clostridia | [1485](http://purl.obolibrary.org/obo/NCBITaxon_1485), [1870884](http://purl.obolibrary.org/obo/NCBITaxon_1870884) |
| `lactic_acid_bacteria` | Lactic acid bacteria | [1357](http://purl.obolibrary.org/obo/NCBITaxon_1357), [33958](http://purl.obolibrary.org/obo/NCBITaxon_33958) |
| `streptococcus` | Streptococci, enterococci | [1301](http://purl.obolibrary.org/obo/NCBITaxon_1301), [1350](http://purl.obolibrary.org/obo/NCBITaxon_1350) |
| `streptomyces` | Streptomyces | [1883](http://purl.obolibrary.org/obo/NCBITaxon_1883) |
| `mycobacteria` | Mycobacteria | [1762](http://purl.obolibrary.org/obo/NCBITaxon_1762) |
| `corynebacterium` | Corynebacterium | [1716](http://purl.obolibrary.org/obo/NCBITaxon_1716) |
| `rhodococcus` | Rhodococcus | [1827](http://purl.obolibrary.org/obo/NCBITaxon_1827) |
| `yeast` | Yeast | [147537](http://purl.obolibrary.org/obo/NCBITaxon_147537), [4896](http://purl.obolibrary.org/obo/NCBITaxon_4896) |
| `s_cerevisiae` | S. cerevisiae | [4932](http://purl.obolibrary.org/obo/NCBITaxon_4932) |
| `mammalian` | Mammalian cells | [40674](http://purl.obolibrary.org/obo/NCBITaxon_40674) |
| `insect` | Insect cells | [50557](http://purl.obolibrary.org/obo/NCBITaxon_50557) |
| `zebrafish` | Zebrafish | [7955](http://purl.obolibrary.org/obo/NCBITaxon_7955) |
| `plants` | Plants | [33090](http://purl.obolibrary.org/obo/NCBITaxon_33090) |
| `in_vitro` | In vitro |  |
| `any` | Organism-independent |  |

## Substances

Inducers and antibiotics, with their numbers in ChEBI.

| Name | ChEBI | Selects for |
| --- | --- | --- |
| 3OC12-HSL | [44534](http://purl.obolibrary.org/obo/CHEBI_44534) |  |
| 3OC6-HSL | [63789](http://purl.obolibrary.org/obo/CHEBI_63789) |  |
| 4-hydroxytamoxifen | [44616](http://purl.obolibrary.org/obo/CHEBI_44616) |  |
| abscisic acid | [2365](http://purl.obolibrary.org/obo/CHEBI_2365) |  |
| ampicillin | [28971](http://purl.obolibrary.org/obo/CHEBI_28971) | AmpR |
| anhydrotetracycline | [17146](http://purl.obolibrary.org/obo/CHEBI_17146) |  |
| apramycin | [2790](http://purl.obolibrary.org/obo/CHEBI_2790) | AprR |
| arabinose | [30849](http://purl.obolibrary.org/obo/CHEBI_30849) |  |
| biotin | [15956](http://purl.obolibrary.org/obo/CHEBI_15956) |  |
| blasticidin S | [15353](http://purl.obolibrary.org/obo/CHEBI_15353) | BlastR |
| bleomycin | [22907](http://purl.obolibrary.org/obo/CHEBI_22907) |  |
| cadmium | [48775](http://purl.obolibrary.org/obo/CHEBI_48775) |  |
| cadmium chloride | [35456](http://purl.obolibrary.org/obo/CHEBI_35456) |  |
| calcium | [29108](http://purl.obolibrary.org/obo/CHEBI_29108) |  |
| carbenicillin | [3393](http://purl.obolibrary.org/obo/CHEBI_3393) |  |
| chitin | [17029](http://purl.obolibrary.org/obo/CHEBI_17029) |  |
| chloramphenicol | [17698](http://purl.obolibrary.org/obo/CHEBI_17698) | CmR |
| clindamycin | [3745](http://purl.obolibrary.org/obo/CHEBI_3745) |  |
| clozapine N-oxide | [169893](http://purl.obolibrary.org/obo/CHEBI_169893) |  |
| copper | [29036](http://purl.obolibrary.org/obo/CHEBI_29036) |  |
| crystal violet | [41688](http://purl.obolibrary.org/obo/CHEBI_41688) |  |
| cumate | [28122](http://purl.obolibrary.org/obo/CHEBI_28122) |  |
| cyclohexanone | [17854](http://purl.obolibrary.org/obo/CHEBI_17854) |  |
| DAPG | [78688](http://purl.obolibrary.org/obo/CHEBI_78688) |  |
| dexamethasone | [41879](http://purl.obolibrary.org/obo/CHEBI_41879) |  |
| doxorubicin | [28748](http://purl.obolibrary.org/obo/CHEBI_28748) |  |
| doxycycline | [50845](http://purl.obolibrary.org/obo/CHEBI_50845) |  |
| erythromycin | [48923](http://purl.obolibrary.org/obo/CHEBI_48923) | EmR |
| estradiol | [16469](http://purl.obolibrary.org/obo/CHEBI_16469) |  |
| ethanol | [16236](http://purl.obolibrary.org/obo/CHEBI_16236) |  |
| G418 | [42768](http://purl.obolibrary.org/obo/CHEBI_42768) |  |
| galactose | [12936](http://purl.obolibrary.org/obo/CHEBI_12936) |  |
| ganciclovir | [465284](http://purl.obolibrary.org/obo/CHEBI_465284) |  |
| gentamicin | [17833](http://purl.obolibrary.org/obo/CHEBI_17833) | GmR |
| glufosinate | [52136](http://purl.obolibrary.org/obo/CHEBI_52136) | BlpR |
| glutathione | [16856](http://purl.obolibrary.org/obo/CHEBI_16856) |  |
| hydrogen peroxide | [16240](http://purl.obolibrary.org/obo/CHEBI_16240) |  |
| hygromycin B | [16976](http://purl.obolibrary.org/obo/CHEBI_16976) | HygR |
| ionomycin | [63954](http://purl.obolibrary.org/obo/CHEBI_63954) |  |
| IPTG | [61448](http://purl.obolibrary.org/obo/CHEBI_61448) |  |
| isoproterenol | [64317](http://purl.obolibrary.org/obo/CHEBI_64317) |  |
| kanamycin | [6104](http://purl.obolibrary.org/obo/CHEBI_6104) | KanR, NeoR/KanR |
| lipopolysaccharide | [16412](http://purl.obolibrary.org/obo/CHEBI_16412) |  |
| lysine | [25094](http://purl.obolibrary.org/obo/CHEBI_25094) |  |
| m-toluate | [28795](http://purl.obolibrary.org/obo/CHEBI_28795) |  |
| maltose | [17306](http://purl.obolibrary.org/obo/CHEBI_17306) |  |
| mercury | [16793](http://purl.obolibrary.org/obo/CHEBI_16793) |  |
| methanol | [17790](http://purl.obolibrary.org/obo/CHEBI_17790) |  |
| methotrexate | [44185](http://purl.obolibrary.org/obo/CHEBI_44185) |  |
| mycophenolic acid | [168396](http://purl.obolibrary.org/obo/CHEBI_168396) |  |
| neomycin | [7507](http://purl.obolibrary.org/obo/CHEBI_7507) | NeoR/KanR |
| nisin | [71629](http://purl.obolibrary.org/obo/CHEBI_71629) |  |
| nitric oxide | [16480](http://purl.obolibrary.org/obo/CHEBI_16480) |  |
| nourseothricin |  | NrsR |
| paraquat | [34905](http://purl.obolibrary.org/obo/CHEBI_34905) |  |
| paromomycin | [7934](http://purl.obolibrary.org/obo/CHEBI_7934) | ParoR |
| phorbol 12-myristate 13-acetate | [37537](http://purl.obolibrary.org/obo/CHEBI_37537) |  |
| propionate | [17272](http://purl.obolibrary.org/obo/CHEBI_17272) |  |
| puromycin | [17939](http://purl.obolibrary.org/obo/CHEBI_17939) | PuroR |
| pyrimethamine | [8673](http://purl.obolibrary.org/obo/CHEBI_8673) | PyrR |
| rapamycin | [9168](http://purl.obolibrary.org/obo/CHEBI_9168) |  |
| rhamnose | [62345](http://purl.obolibrary.org/obo/CHEBI_62345) |  |
| rifampicin | [28077](http://purl.obolibrary.org/obo/CHEBI_28077) | RifR |
| sodium arsenite | [29678](http://purl.obolibrary.org/obo/CHEBI_29678) |  |
| spectinomycin | [9215](http://purl.obolibrary.org/obo/CHEBI_9215) | SpecR, SmR/SpecR |
| streptomycin | [17076](http://purl.obolibrary.org/obo/CHEBI_17076) | SmR, SmR/SpecR |
| sucrose | [17992](http://purl.obolibrary.org/obo/CHEBI_17992) |  |
| tetracycline | [27902](http://purl.obolibrary.org/obo/CHEBI_27902) | TcR |
| thiocarbamates | [38127](http://purl.obolibrary.org/obo/CHEBI_38127) |  |
| thiostrepton | [29693](http://purl.obolibrary.org/obo/CHEBI_29693) | ThioR |
| trimethoprim | [45924](http://purl.obolibrary.org/obo/CHEBI_45924) | TmpR |
| tunicamycin | [29699](http://purl.obolibrary.org/obo/CHEBI_29699) |  |
| uracil | [17568](http://purl.obolibrary.org/obo/CHEBI_17568) |  |
| vanillic acid | [30816](http://purl.obolibrary.org/obo/CHEBI_30816) |  |
| viomycin | [15782](http://purl.obolibrary.org/obo/CHEBI_15782) | VioR |
| xylose | [65327](http://purl.obolibrary.org/obo/CHEBI_65327) |  |
| Zeocin | [75046](http://purl.obolibrary.org/obo/CHEBI_75046) | ZeoR |
| zinc | [29105](http://purl.obolibrary.org/obo/CHEBI_29105) |  |
| zinc sulfate | [35176](http://purl.obolibrary.org/obo/CHEBI_35176) |  |

## Kinds of statements

| Type | Meaning |
| --- | --- |
| `regulation` | Overall control logic of a regulatory region (inducible/repressible/constitutive; the TF and signal). |
| `inducer` | The small-molecule/signal that activates or de-represses, ideally with effective concentration. |
| `constitutive` | The promoter is always on: it needs no inducer, in the host its source names. |
| `repressor` | The repressor/activator protein acting on the part. |
| `dynamic_range` | Fold change between ON and OFF (induction or repression); value carries direction + fold. |
| `leakiness` | Basal/uninduced expression level. |
| `induction_kinetics` | Speed/shape of the ON or OFF transition. |
| `orthogonality` | Cross-talk/insulation versus other regulators or host machinery. |
| `strength` | Promoter strength (relative/absolute transcription initiation). |
| `termination_efficiency` | Fraction of transcripts terminated; directionality. |
| `expression_yield` | Accumulation level of product (e.g. % total cellular protein). |
| `copy_number` | Plasmid copies per cell and what sets it. |
| `solubility` | Effect on soluble yield of a fusion passenger. |
| `detection` | Detection sensitivity/limit and the probe/readout. |
| `binding_affinity` | Quantitative binding strength (Kd/Ka) to a partner. |
| `ligand` | Native ligand/substrate underlying a binding handle. |
| `affinity_matrix` | Purification matrix the part binds and the elution condition. |
| `antibody_recognition` | Antibodies that recognise the epitope and their requirements. |
| `tag_removal` | Protease and site used to remove the tag/cleave the fusion. |
| `recognition_specificity` | Sequence specificity of an enzyme acting on the part (cleavage/recombination). |
| `post_translational` | PTMs the part can undergo (sulfation, phosphorylation, ...) and their consequence. |
| `mechanism` | How the part works at the molecular level. |
| `domain_function` | Function attributable to a specific domain/region. |
| `structure` | Domain architecture / fold relevant to use. |
| `biophysics` | Oligomeric state, stability, and similar biophysical properties. |
| `fluorescence` | The colors of a fluorescent part: the peaks of its excitation and emission. |
| `sequence_variant` | Named variants/mutants and minimal motifs, and how they differ from this part. |
| `sequence_feature` | A mapped sub-feature (TSS, spacer, dyad) not captured as a structured feature. |
| `host_range` | Organisms/contexts the part is validated or expected to work in. |
| `application` | A concrete use the part enables (e.g. dSTORM imaging, two-step purification). |
| `placement` | N-/C-terminal or positional constraints on use. |
| `temperature_sensitivity` | Plasmids that replicate with this part are lost when it gets too warm. |
| `conditions` | Buffer/temperature/redox conditions required or tolerated. |
| `selection_marker` | Selectable phenotype the part confers. |
| `incompatibility_group` | Replicon incompatibility/compatibility group. |
| `caveat` | Failure mode, interference, context-dependence, or scar a user must plan around. |
| `origin` | Provenance/derivation of the sequence. Useful only when it discriminates the part. |
| `function` | GENERIC fallback. Discouraged — re-type to a specific type; a bare 'function' statement usually says too little or has the wrong type. |

## Changes of the format

The first number goes up when a program that reads the files must be adapted, the second when something was added.

| Version | Date | Change |
| --- | --- | --- |
| 3.0.0 | 2027-01-01 | where a sequence comes from is in fields of its own, source, other_records and source_note, instead of the text sequence_source |
| 2.0.0 | 2027-01-01 | a part file has a new, shorter form: name, links, statements and papers are fields of their own, and links go by slug. data/papers.json describes each paper once. Statements have no usefulness score any more. catalog.json, index.json and the RDF use the same words, so their fields have new names too |
| 1.7.0 | 2027-01-01 | the value of a regulation statement names the repressor or the activator |
| 1.6.0 | 2027-01-01 | stories.json holds the stories of parts; in index.json a part with one has has_story. |
| 1.5.0 | 2027-01-01 | Tags, linkers and recombination sites say their kind in subtypes. Seven collections of parts by use are gone: subtypes replaces them. |
| 1.4.0 | 2026-12-30 | Compatibility is written in data/replicons.json only, never on a part. The papers cited there and for copy numbers are described once, in papers.json. |
| 1.3.1 | 2026-12-30 | Origins are called compatible or incompatible throughout; nothing in a file changes. |
| 1.3.0 | 2026-12-30 | Two facts have a fixed form: constitutive (promoters) and temperature_sensitivity (origins and their proteins). |
| 1.2.0 | 2026-12-29 | Host range and strength statements have a fixed form, and all older statements were converted to theirs. |
| 1.1.0 | 2026-12-29 | Copy number, inducer and fluorescence statements have a fixed form. Organisms carry NCBI Taxonomy numbers, substances ChEBI numbers. Origins that can share a cell are in data/replicons.json. |
| 1.0.0 | 2026-06-14 | First format of the part records. |
