# Authoring a part

**This is the single source of truth for what a part is and how it is defined,
added, and validated** — the standard operating procedure for the `/add-part`
agent and for human contributors alike. [`MAINTAINING.md`](MAINTAINING.md) is
the practical on-ramp (how to submit a contribution) and
[`schema/part.schema.json`](schema/part.schema.json) is the machine contract for a
record; both defer to this document for the rules. When they disagree, this wins.

## The model

The catalog is **agent-authored over a deterministic, validated core**. You (the
agent) supply judgement — the sequence's source, the annotation, the prose, the
functional claims — and the repo's tools deterministically generate and check the
rest. Author content; never hand-edit generated files.

- **Canonical, authored:** `parts/<status>/<slug>.json` (structure + references +
  `functional_claims`) and, for a validated part, `parts/validated/<slug>.md`
  (prose). Prose lives in Markdown, *not* in the JSON.
- **Generated, never edited:** `<slug>.gb` (from the JSON), `catalog.json`,
  `catalog.ttl`, `catalog.jsonld`, and the `docs/` site.

**What a part is (the principle the rest derives from).** A part is a sequence that is
both **functionally coherent** — it performs *one* functional class, whether as a single
element or as a coherent ensemble of same-class elements acting as one unit — **and**
**used as a unit** — deployed on its own in synthetic constructs, recurrently, ideally
across multiple distinct contexts. Both are required, and each rules out a failure the
other can't:
- *Function without usage* → you'd mint every −10 box and every terminator hairpin. An
  element that is only ever used *inside* a larger unit is a **sub-feature/annotation**
  of that part, not a part of its own.
- *Usage without function* → you'd admit chimeric cloning fragments that merely recur (a
  binding site fused to a terminator fused to an MCS). A span that isn't one coherent
  function is a **bad record**, not a part — re-delimit it to the functional unit or
  flag it (step 1).

The catalog represents a sequence at **every granularity that independently satisfies
both**, *additively* and linked by composition — so an element and the larger unit it
belongs to can both be parts at once (e.g. `rrnBT1`, `rrnBT2`, **and** a `rrnBT1T2`
double-terminator). This one principle drives granularity in **both** directions — extract
a sub-part *or* compose a larger one (step 4) — and underlies the coherence check in
step 1. Evidence that a span is "used as a unit": a registry/standard identifier or
conventional name, primary literature or common constructs deploying *just* that span, or
a recognized minimal/standard form — in **≥2 independent contexts**. A **composite part**
is one contiguous sequence deployed as a single unit; a **collection**
(`collections.json`) is a browse-together family that is never itself one sequence — same
function ≠ a part unless it ships as one sequence.

A part is a **candidate** (a bare sequence + minimal info) until it becomes a
**curated record** — sourced provenance, SO-typed main feature, located sub-features,
references and functional_claims — *and* gains a curated `.md`; then it moves to
`parts/validated/` and is **validated**. `tools/validate_parts.py` enforces the
*machine-checkable* part of that bar: sourced provenance, an SO-typed main
feature, ≥1 cited reference, ≥1 functional_claim with a cited source (or a
page that cites one: never write a claim to fill the slot), and a
non-empty `.md`. Located sub-features are an authoring expectation, not gated.
The authoring agent writes that `.md`, so a full `/add-part` run yields a validated
part directly; a part dropped in with only a sequence stays a candidate. Independently,
every `functional_claim` carries a verification lifecycle — `analysis_status`
(`pending` → `verified`, or `sources-pending` / `flagged`) plus a `cross_checked`
flag — alongside its orthogonal `confidence` and `usefulness` scores: a part can be
validated yet have every claim still `pending` (authored, not yet independently
cross-checked). See [`proposals/cross-check/CLAIM-MODEL.md`](proposals/cross-check/CLAIM-MODEL.md).

## Hard rules

- **Sequence from a cited source — never from memory.** Take the sequence from a
  primary paper or a registry (Addgene, iGEM, SEVA, UniProt/NCBI) and record
  where, in `provenance.sequence_source`. A part without a sourced sequence is not
  acceptable. **If a needed source is access-blocked** (paywall/login/403), don't
  guess — record it in `sourcing/REQUESTS.md` and stop; resume once the human has
  dropped the document in `sourcing/incoming/`, byte-verifying against it and citing
  it in `provenance.sequence_source` (see `sourcing/README.md`).
- **One functional class per part** (atomic). A promoter and an RBS are two
  parts, not one (a span bundling >1 SO functional class always splits — see the
  atomicity note in step 4).
- **Coding parts are protein-canonical and defer biology to UniProt.** A `CDS` /
  `protein_domain` is stored as its amino-acid sequence (begins with `M`) with a
  **required** `UniProt:…` (or `NCBI:…`) accession on the main feature. Do **not**
  *hand-author* residue-level features (domains, active sites, binding residues,
  PTMs). Instead **import** them from UniProt with
  `python tools/import_uniprot_features.py <slug>` — that caches a provenance-
  tagged `uniprot_features` projection that gets baked into the generated `.gb`
  (so GenBank consumers like seqmake get authoritative, attributed features) and
  emits a first-class `rdfs:seeAlso` to the UniProt entry. Where a paper gives one
  consistent set of domain limits and the entry has none, or a mixture (Cas9), put the
  limits with their source and quote in `schema/protein_domains.json`: every part linked to
  that accession gets them (`--refresh` reads the marks again). A protein without an entry is listed there as `part:<slug>`. A domain made of separate stretches
  (RuvC of Cas9) is named once under `groups` there, and a map draws its pieces in one color. Where the entry only says "substrate", name it in
  `schema/protein_substrates.json`, or the mark is left out. Author only the
  engineering layer — role, functional_claims, cognate partners, collections.
  (DNA parts keep their hand-authored sub-features: −35/−10/operator, etc.)
- **Resolve a non-exact sequence in this order.** When the part sequence isn't an
  exact match to its accession, the importer: (1) if `variant_rationale` is set,
  **keeps** the intentional variant (e.g. dCas9 = D10A/H840A); else (2) asks
  **UniParc** whether the exact sequence exists under a *different* UniProt
  accession and, if so, **re-points** the part to that accession (it's a real
  protein, just mis-accessioned); else (3) for a close same-length variant,
  **keeps the sequence and flags it** (`uniprot_import.status:
  variant_unreviewed`, with the substitutions; features are imported, since
  positions hold): whether it is an intentional variant (then set
  `variant_rationale`) or an error (then correct the sequence from its deposit)
  is a curator's decision. Replacing it with the accession's canonical sequence
  happens only when asked, with `--allow-normalize`; else (4) records it as
  **wrong accession** / divergent / isoform and does not import. The importer
  never changes a part's sequence on its own.
- **Lab- and tool-agnostic prose.** Describe what the part *is*; never name a
  consuming tool, a using lab, or an internal plasmid. `tools/check_content.py`
  enforces this.
- **Text describes the part as it is now.** A description, note, `sequence_source` or
  `.md` says what the part is and where its bases come from today; it never recounts how
  the part changed (earlier lengths, bases, names, boundaries, retired or split-off
  parts): that history is in git and `changes.json`. Where the bases were taken from is
  stated in `provenance.sequence_source` only, and only when true; a plasmid that merely
  carries the part is named, if at all, as an example carrier in the `.md` Use section.
  These are the agreed criteria of [`REVIEW.md`](REVIEW.md); `tools/review_text.py` flags
  them.
- **Sequence Ontology typing.** Type the part and each sub-feature at the
  **functional-class** level — promoter `SO:0000167`, ribosome_entry_site
  `SO:0000139`, terminator `SO:0000141`, CDS `SO:0000316`, operator `SO:0000057`,
  origin_of_replication `SO:0000296`, `-35` `SO:0000176`, `-10` `SO:0000175`. Use
  the class, not a more specific term (an RBS is `SO:0000139`, not
  `bacterial_RNApol_promoter`); a finer term like `Shine_Dalgarno_sequence`
  `SO:0000552` is used only as an explicit `db_xref` on a dedicated sub-feature,
  never inferred from a label. `tools/new_part.py` stamps the main feature's
  `db_xref`; otherwise `tools/build_catalog.py` derives `so_term` from the feature
  type and its typing qualifier (an explicit `db_xref` wins), and the website index
  groups validated parts by the main feature's `so_term`.
  The feature `type` is a GenBank key and the schema checks its typing qualifier
  against the INSDC vocabularies, so don't bend a type to `misc_feature`:
  - `regulatory` needs a `regulatory_class` from the INSDC list: `enhancer`
    `SO:0000165`, `insulator` `SO:0000627`, `polyA_signal_sequence` `SO:0000551`,
    `TATA_box`, `response_element` `SO:0002205`, `minus_35_signal`, ... (`other`,
    explained in the note, when none fits). Only `regulatory` takes one.
  - `repeat_region` takes `rpt_type`, in lower case and repeatable: `inverted`
    `SO:0000294`, `direct` `SO:0000314`, `long_terminal_repeat` `SO:0000286` (an
    LTR), and `inverted` + `terminal` together for an inverted terminal repeat
    (an AAV ITR, a transposon TIR) `SO:0000481`.
  - `mobile_element` needs `mobile_element_type`: `transposon[:name]` `SO:0000101`,
    `insertion sequence[:name]` `SO:0000973`, `integron` `SO:0000365`, `other:name`.
  - `intron` `SO:0000188` and `exon` `SO:0000147` are keys of their own.

  `tools/so_terms.py` holds the mapping (every accession checked on EBI OLS) and
  `new_part.py --qualifier regulatory_class=enhancer` stamps the qualifier.

  No part rests on the bare `sequence_feature` (`SO:0000110`). Where no INSDC key
  fits better, the main feature stays `misc_feature` (or `regulatory` with
  `regulatory_class` `other`) and carries the most specific SO term as an explicit
  `db_xref`: an IRES `SO:0000243`, a retroviral packaging signal `SO:0000715`
  (RNA_motif), the RRE `SO:0000388`, a cPPT `SO:0000435`, an MCS `SO:0001954`. Every part made of restriction sites (an MCS, a
  BioBrick prefix or suffix) carries `SO:0001954`: the seqmake annotation engine never reads
  such a part across an insertion or deletion, because chance polylinker arrangements
  would otherwise pass for it (`tests/test_restriction_site_parts.py`).
  Look the term up on EBI OLS and name it in `so_terms.SO_EXPLICIT`. The part's
  `part_type` must take the term: a term new to its type is added to that type's `so`
  list in `schema/part_types.json` (`tools/validate_parts.py` fails until it is).
- **Start a name with what the part is.** Lists and maps cut long names at the end,
  so the organism goes last, in parentheses, and only where it is needed:
  `tracrRNA (S. pyogenes)`, `beta-globin intron (rabbit)`, not `S. pyogenes
  tracrRNA`. A name in common use keeps its form (`HIV-1 RRE`, `lambda attP`).
- **Carry all relevant synonyms.** Record every name the part is known by —
  literature names, registry IDs (iGEM / Addgene / SEVA), related-plasmid or gene
  names, and common abbreviations — in the main feature's `synonym` qualifier
  (`tools/new_part.py --synonym`). Synonyms drive search and dedup; when an
  overlapping part is deduped, **fold its synonyms into the canonical one** (e.g.
  `pMB1` / `pBR322 ori` / `pUC ori` now live on `ColE1`).
- **Name a resistance gene by its specific gene or allele, not by the
  phenotype.** Which gene a vector carries matters to users (TEM-1 and TEM-116
  differ; Tn5 and Tn903 kanamycin resistance are different enzymes), so the part
  name is the gene symbol of NCBI's Reference Gene Catalog (AMRFinderPlus) when it
  lists the protein (`blaTEM-116`, `aph(3')-IIa`, `aac(3)-Ia`, `tetA(C)` for its
  `tet(C)`), else the UniProt gene name (`pac`, `bsd`, `nat1`). The short phenotype
  goes in the record's `marker` field (`AmpR`, `NeoR/KanR`, `HygR`); displays show
  it after the name, as "blaTEM-116 (AmpR)", and `catalog.json` carries it as
  `display_name`. Common and phenotype names (`AmpR`, `nptII`, `hph`) stay
  synonyms; a generic one goes on the main part of its family.
- **Claims cite their evidence.** Each `functional_claim` carries a `source`
  (PMID/DOI) and, where possible, a verbatim `quote` and a `figure`/`table`/`page`
  locator — prefer a quote from the **primary** source (`quote_source: primary`);
  if you only transcribe the catalog's own prose, mark `quote_source:
  catalog-doc`. Never invent a figure number you have not read.
- **Cross-link cognate partners.** A promoter names its transcription-factor
  part(s) with a repeatable `regulated_by="<TF>"` qualifier on its main feature
  (use a name/synonym already in the catalog); the build resolves it and derives
  the inverse ("regulates") on the TF's page, so the link is authored once and
  shown both ways. Parts that only work together (a transposon end and its transposase,
  an att site and its integrase, a degron and the receptor it needs, an intein half and
  the other half) name each other with `cognate="<part>"`; one side is enough, and both
  pages show "Works with". Composition cross-links (`component` ↔ `sub_region_of`, step 4)
  work the same way.
- **One name, one part; declare every overlap.** Parts are matched against
  plasmids, so a library defect becomes a wrong name on every plasmid that
  carries the span. A name or synonym belongs to one part only. A name is
  written as a feature label on every plasmid that carries the part, so it must
  not end in a group a label reader takes for a change to the part: `(t24c)`,
  `(1-280)`, `(modified)`, `(Δ...)`, any `[...]`, `% len` or `+12aa`. A
  qualifier such as `(pBR322)` or `(Tn903)` is fine. A part that
  holds another part's whole sequence declares it: a sub-feature labelled with
  that part's name (or a synonym) over the copy, or a `component` /
  `sub_region_of` link. Two parts at >= 98% identity over the shorter are one
  part, or one declares the other a variant with `variant_of="<name>"` on its
  main feature (`pUC_ori` is a `variant_of` `ColE1`). Two natural sequences neither of
  which was made from the other name each other with `related="<name>"` instead
  (`pWV01_ori` and `pSH71_ori`), and then share the same ends. A non-coding part holds
  no gene (no >= 300 bp ORF over 80% of it), a DNA part is >= 20 bp unless it is
  a real short element (an RBS, an operator), and a part holds only its element.
  `tools/check_library.py` checks all of this; a part kept on purpose despite a
  finding goes in its allow-list with the reason. Declare a contained part by a
  link on the main feature (`component="<name>"`, or `variant_of` / `sub_region_of`)
  or by a sub-feature labelled with that part's name over the copy — use the link
  when the sub-feature's label carries position information worth keeping
  (`lac operator O4`, `tetO2`).
- **A variant annotates its changes, and no sub-feature reads like a mutation.** A part that declares
  `variant_of` carries one `misc_feature` per change from that part. Its name says what is there, then what the
  original has: `V184 (A in blaTEM-1)` in a protein, `base T148 (C in ColE1)` in DNA, `extra GCC (not in X)`,
  `lacks TATA (present in X)`. Never `A184V` or `c148t` (owner's rule, 2026-12-30): on a plasmid that is how a
  difference between the copy and the part is written, and a reader could not tell the two apart. `tools/variant_features.py
  --write` computes them from the two sequences, and `tools/check_library.py`
  proves them: undoing the annotated changes must give the original back. The
  link runs from the derived form to its original (blaTEM-116 is a variant of
  blaTEM-1), whichever is more common. When the literature numbers residues
  differently, the label takes its number and the note gives the residue in this
  part. A change known by a name carries it (`pUC high-copy base T148 (C in pBR322)`), and its note says what it is to
  someone who sees it on their own plasmid. Say what a change does only with a source that shows it. A form that is
  only longer or shorter, or too different to align beyond doubt, has none (the
  tool lists those). Differences recorded against UniProt are annotated too.
- **Operators are parts; inside a larger part they are derived from them.**
  Every operator is its own part, spanning the sequence its regulator recognises
  (a repeat, not a footprint: `phO` is Abbas et al.'s 24 bp inverted repeat, not
  their 30 bp footprint). An operator sub-feature inside a promoter takes the
  operator part's name, feature type and bases on its strand, and the promoter
  declares it with `component` (owner's rule, 2026-12-02). A copy with changes is
  named after the part it is in (`tetO2 (Pmyc1tetO form)`), and its note says which bases differ. Never draw an
  operator's extent by hand. The feature type matters to seqmake: an engine keeps
  the promoter's child and drops a standalone operator match only when the two
  have the same type and the child covers the match. `check_library.py`
  (`[child]`, for every sub-feature named after a catalog part) checks the name, type,
  bases and component.
- **Sourced means the record names where the bases came from.** A part is
  **sourced** when `provenance.sequence_source` names the deposit its sequence
  was taken from; references alone are not enough (three papers about the native
  pSC101 origin sat under a cloning-vector variant of it). `tools/verify_sources.py`
  re-fetches each cited accession and checks it really contains the part's
  sequence — run it when you source a part; it needs the network, so CI does not.
  An engineered part that its cited record cannot contain (a designed tag, a
  consensus site) says so in `sequence_source`. A deposit that matches the part only
  nearly (a few substitutions, extra bases) goes in `provenance.closest_deposit`, with
  the differences: it documents the part without making it sourced.
  A source is a **public record anyone can re-fetch**: a database deposit, a
  paper (its text, figure or supplement) or a patent. A UniParc record (EBI's
  archive of protein sequences, cited as `UniParc UPI...`) counts too, so a patent
  sequence that NCBI and ENA do not serve can be a source; `verify_sources.py` fetches it. A vendor or lab map (a
  SnapGene or Benchling file, a local sequence store) is not one: it has no
  accession or version, is often redrawn rather than sequenced, and
  `verify_sources.py` cannot check it. `check_library.py` rejects such sources.
- **Write the source so the page can read it.** The part page does not open with the
  text of `sequence_source`: `tools/source_text.py` reads from it one short sentence and
  a table of the other records, and the text itself stays under "Details". It uses only
  clauses it understands whole, so write them in this shape:
  1. First the one record the bases come from, then its span and how well it matches:
     `S78175 (kanMX module of Wach et al. 1994) 43..386, identical over 344 bp.` In
     the brackets, what the record is comes first, dates and remarks after it. For the
     other strand write `complement(43..386)`; for a protein, `UniProt P48431
     (SOX2_HUMAN), the whole 317 aa` or `residues 25..183, identical over 159 aa`.
  2. Then, in a sentence of their own, the records that hold the same sequence:
     `Same bases in AJ002680 (pFA6a-kanMX4) 115..458 and AF298793 (pUG6) 141..484.`
  3. Then one sentence for each record that differs: `The A. gossypii genome (AE016817
     complement(58674..59017)) differs at 4 positions: C at 215, ...`
  4. Anything else (why this record, how the ends were chosen) in sentences after that.
  Two or three records are enough; a list of every carrier helps nobody. Check the
  result with `python tools/source_text.py --slug <slug>`; with no slug it lists the
  parts whose text gives no short sentence.
- **Evidence for a sub-feature.** A sub-feature (a -35, a -10, a +1, an operator)
  carries `evidence="experimental"` when a primary source gives its position — and
  then cites it — or `evidence="predicted"` when it is the curator's reading of the
  sequence with no positional source. A predicted box is allowed only when these
  criteria pick exactly one reading, applied mechanically by
  `tools/promoter_boxes.py` (owner's rule, 2026-11-17; spacing and start distance
  after Harley & Reynolds 1987, where 92% of 263 *E. coli* promoters had a
  17 ± 1 bp spacer and 75% of starts lay 7 ± 1 bases after the -10):
  1. a -35 and a -10 hexamer with a 16-18 bp spacer;
  2. at least 4 of 6 consensus bases in each (TTGACA, TATAAT) and 9 of 12 together;
  3. the -10's A at position 2 and T at position 6 (TAtaaT);
  4. if a transcription start is mapped, it lies 5-9 bases after the -10's last base;
  5. no other reading on the same strand of the part scores as well or better;
  6. no positional source contradicts it (say so in the part's note).

  If any criterion fails, declare no box: the candidate readings go in the part's
  note as an open question. A predicted box ends its label in `(predicted)`
  (`-10 (predicted)`), because a sub-feature's qualifiers do not yet reach the
  annotated feature; `check_library.py` re-derives every predicted box and fails
  when it differs from what the criteria give. `python tools/promoter_boxes.py
  --scan` lists the promoter parts that would gain predicted boxes.
- **The curation status travels with the `.gb`.** Every generated `.gb` carries,
  in its `COMMENT`, a line of exactly this shape, which consumers parse:

  ```
  Catalog status: <validated|candidate>, <sourced|unsourced>
  ```

  It follows the permanent-identifier line. `catalog.json` and `index.json` carry
  the same two fields as `status` and `sourced`; the `.gb` is the only one of the
  three that a consumer copying part files alone receives, so keep the wording
  stable.
- **Retire a part; never just delete it.** A part's IRI
  (`w3id.org/seqmake/parts/part/<slug>`) is permanent, so a part taken out of the
  catalog (merged into another, superseded, or found to have no source) gets an
  entry in the top-level `retired.json`, keyed by its slug: `name`, `retired`
  (ISO date), `replaced_by` (the active part that replaces it, or `null`) and
  `reason`. Delete its files in the same commit, and fold its names into the
  replacement as synonyms where they still apply. The build serves a page at its old
  address saying why it went and what replaced it, lists it under `retired` in
  `catalog.json` and `index.json`, and keeps its IRI in the RDF as an
  `owl:deprecated` resource with `dcterms:isReplacedBy`. A retired slug is never
  reused; `tools/check_library.py` checks all of this. `tools/retire_part.py` does
  the whole step and lists what still points at the part.
- **Record renames, sequence changes and retirements in `changes.json`.** Tools that
  store part names and bases on plasmids sync from it. Run
  `python tools/changes.py record` before opening the PR; CI fails a PR whose
  changes are not recorded.
- **Declare collection membership on the part.** A part joins a family (a vector
  series, a promoter set, an inducible-sensor kit) with a repeatable
  `collection="<id>"` qualifier on its main feature — membership always lives on
  the parts, never in a central file. Give the collection its display prose in the
  top-level `collections.json` keyed by the same `<id>` (`name`, `description`,
  `source`, optional `references` and `resources`); the build groups members into a
  collection page and a "Browse by collection" hub.
- **File the part under one type.** The top-level `part_type` is the plain word a
  bench scientist would use (`promoter`, `resistance`, `tag`...), from
  `schema/part_types.json`, which defines each. A part has one type: the use it is
  best known for. `validate_parts.py` requires it and refuses a type that contradicts
  the main feature's Sequence Ontology term. `new_part.py --part-type` stamps it.
- **Name the organisms a part is meant to work in.** The optional top-level `hosts`
  lists them from the small vocabulary in `schema/hosts.json`: `e_coli`, the bacterial
  groups people choose as a chassis (`pseudomonas`, `agrobacterium`, `bacteroides`,
  `cyanobacteria`, `bacillus`, `staphylococcus`, `clostridia`, `lactic_acid_bacteria`,
  `streptococcus`, `streptomyces`, `mycobacteria`, `corynebacterium`, `rhodococcus`),
  `bacteria` (other or more bacteria), `s_cerevisiae`, `yeast`, `mammalian`, `insect`,
  `zebrafish`, `plants`, `in_vitro`, or `any` alone for an organism-independent part (a protein
  tag, a recombinase site, a cloning site). List every group the part is used in: a
  broad-host-range origin that replicates in E. coli and Pseudomonas is `["e_coli",
  "pseudomonas", "bacteria"]`, the T7 promoter `["e_coli", "in_vitro"]`. Host-bound elements need
  the most care (promoters, terminators, origins, RBS/Kozak, polyA signals, introns,
  selection markers): a CMV promoter is `mammalian`, CaMV 35S `plants`, the pVS1
  origin `pseudomonas`, `agrobacterium` and `bacteria` (it does not replicate in E. coli).
  **A bacterial group other than `e_coli` needs evidence in the record**: a functional
  claim whose source shows the part working there (expression, replication, selection,
  recombination) and which names the organism; `validate_parts.py` fails without one.
  The organism a gene comes from is not evidence of where it is used, and neither is a
  text match. `bacteria` stays beside the groups only for a broad-host-range part or one
  also shown in a bacterium without a value of its own; a part shown in one group only
  lists that group. Add a group when at least four parts have evidence for it.
  `new_part.py --host`
  stamps it; `validate_parts.py` checks the values and lists parts without it; the
  site offers it as the Organism filter.


**When papers count residues differently** from our sequence (Ambler numbering of TEM, GFP without the valine after Met1, a
domain counted in the whole protein), the main feature carries `residue_numbering`: comma-separated `start[-end]:offset`,
counted from 1 in the part, published number = position + offset, such as `1:+2,237:+3,250:+4`. Without an end a range runs to
the next one or to the end of the protein; a residue in no range has no published number. `numbering_source` says who counts
so; its first words, up to a full stop, colon or semicolon, name the scheme and are shown to readers beside each numbered
mark ("Ambler numbering, the standard one for class A beta-lactamases"). `tests/test_residue_numbering.py` compares it with
the marks of the part. What differs in a visitor's copy is counted from the start of the part (E164K); its description
gives the papers' number (E166K) and the scheme.

## Procedure

1. **Check it isn't already there — and that it's a part at all.** Search `catalog.json`
   and `parts/` for the name and its synonyms, and run
   `python tools/catalog_overlap.py --slug <slug>` (or `--seq …`) to detect **sequence**
   overlap/containment with existing parts. If a part's sequence **overlaps** yours (a
   sub/superset, near-identical sibling, or a boundary variant of the same element),
   **refine that part** rather than adding a near-duplicate; only add a new part for a
   genuinely distinct functional unit. (Re-delimiting a boundary is **not** trivial — see
   step 4.) Apply the **coherence test** (per *What a part is*): does this span map to one
   coherent function? A migrated/candidate sequence may be **chimeric, mis-trimmed, or
   mislabeled** — a span that fuses unrelated functions (e.g. a binding site + a
   terminator + an MCS, betrayed by vector/restriction-site context or an *unexpected
   cross-part homology* — never dismiss one; `catalog_overlap` localizes it) is a **bad
   record**, not a part: re-delimit to the functional unit or flag it for re-sourcing, do
   not annotate it as-is. Then place the span on the granularity axis — its own part, a
   **sub-feature** of a larger part (coherent but never used standalone), or a member of a
   **composite** (step 4).
2. **Source the sequence + literature.** Run
   `python tools/source_finder.py --slug <slug> [--refs <canonical accessions>]`:
   - a **protein** part gets its source from the verified `uniprot_import` (its
     UniProt accession) — no BLAST;
   - a **DNA** part is BLASTed (date-bracketed, so old deposits aren't hidden by the
     score-ranked top-N) for the **oldest reputable 100% deposited carrier**, plus a
     **divergence** report vs each `--refs` accession (% identity, diff positions,
     edge-vs-internal). The NCBI BLAST is queued — run it in the background.

   **Which form is the main part:** the form most plasmids carry. Count the forms in a
   broad sample of deposited plasmids. If the historical form (the earliest published
   one) is carried by at least 70% as many plasmids as the most common form, the
   historical form stays the main part. Any other common form becomes its own part
   (`variant_of` the main part, named "<name> (<form>)"). A form is common when at
   least 20 plasmids of the sample, from at least 2 independent groups, carry it and
   it is either at least 15% of the element's carriers or in at least 100 plasmids. A
   form shown to work differently needs no count (see "Shown to work" below). Any
   other form is not a part: the main part's `sequence_source` or
   description names how it differs. Source each form to the earliest public deposit
   that carries it exactly. These thresholds are applied as written: a count just
   under one is under it. (Owner's rules, 2026-12-10, for this paragraph and the
   three below.)

   **Minimal sites.** A site whose minimal functional sequence was confirmed
   experimentally (by deletion, truncation or mutation: a recombination, integration,
   transposition or binding site) has that minimal sequence as its main part, however
   many plasmids carry a longer span. A common longer span is a variant that carries
   the minimal site as a sub-feature named after the main part (as the 285 bp phiC31
   attB carries "phiC31 attB").

   **Entry bar for a new element: used, or shown to work.** An element that is not a
   form of an existing part becomes a part in any of three ways.

   *Used.* At least 5 plasmids from at least 2 independent groups (different depositing
   labs) carry it, or at least 3 public deposits from different submitters do.

   *Shown to work.* Counts measure adoption, which a new part cannot have yet. So no
   count is needed, and one group is enough, when all of these hold (for a new element,
   and for a new form of an existing part):
   - a paper or preprint measured what it does; for a form, how it differs from the
     original;
   - its exact sequence is in a public record (GenBank, UniProt, PDB, Addgene) that can be fetched again;
   - others can reuse it on its own: it is not just a piece of one construct.

   A part that enters this way is a candidate. Until others use it, its description says
   "Described by one lab so far", and "in a preprint" when that is the only source. Its
   claims go no further than the paper. From a library, take the members its authors
   recommend or distribute, not all of them. An element under 20 bp can match by chance:
   it needs an exact match or its proper context to be drawn on a plasmid, and if the
   engine cannot ensure that, it waits. An element that no route admits is one
   group's lineage, not a part. (Owner's decision, 2026-12-22; it also replaces the
   2026-12-10 definition of a common form above.)

   *Completes a set.* A part that others in the catalog need in order to work, or a missing
   member of a short published series, is added even when it meets neither route above: a
   reader who finds the piggyBac ends needs the transposase. It still needs a public
   sequence and a source for what it does. A set is what works together, not everything of
   a similar type. (Owner's decision, 2026-12-26.)

   **A part no plasmid carries.** An existing part whose exact form has no public
   deposit and no carrier in the sample is re-sourced to the most common carried form,
   keeping its name, and the sequence change is recorded in `changes.json`. If that
   form is already its own part, the old part is retired into it
   (`tools/retire_part.py`).

   **Act on the divergence:** 100% to a reputable canonical deposit → cite it; an
   **internal** diff → either **refine** the sequence to the canonical reference, or —
   if the differing form is common or shown to work differently, by the rules above —
   carry it as a **labelled sibling part** (e.g. `ColE1` vs `pUC_ori`) with a
   `sequence_variant` claim saying what the difference does, if known. Age alone does
   not make a form a part; an
   **edge** diff is a **boundary** question — and boundaries need *experimental*
   grounding, not just alignment (see step 4). A sequence found in only a few odd or
   modern deposits is likely lab drift, not a common form: prefer the form most
   plasmids carry (see above). For Addgene plasmids,
   `python tools/addgene.py search "<name>"` / `fetch <id> --out <file.gb>` (needs an
   `ADDGENE_TOKEN`, Catalog scope, https://www.addgene.org/developers/). Record the
   chosen deposit (a GenBank accession is best) in `provenance.sequence_source` and as a
   `GenBank:<acc>` db_xref (→ a nuccore cross-link in the docs/RDF).
3. **Scaffold the record:**
   ```bash
   python tools/new_part.py --name "<Name>" --part-type <promoter|resistance|...> --type <promoter|CDS|...> \
       --sequence <seq>  [--synonym X ...] [--note "<one-line>"] \
       [--source-accession UniProt:Pxxxxx] [--regulated-by <TF>] \
       [--collection <id>]
   ```
   This writes `parts/candidate/<slug>.json` with the main feature + SO `db_xref`.
4. **Annotate sub-features.** Add child features to `features[]` (each with
   `qualifiers.parent = ["<Name>"]`, part-relative `start`/`end` (0-based,
   end-exclusive), a `label`, a `db_xref` SO term, and `citation` like `["[1]"]`).
   Add the matching `references[]` entries (DOI rides in `comment` as `doi:<id>`).
   **Cross-reference an annotated deposit:** if the source (or an independent) GenBank
   record annotates the region, byte-verify against it and **reconcile your sub-feature
   coordinates / boundaries to the author annotation** — this caught the PCymRC 86→90 bp
   boundary and confirmed its −35/−10.

   **Boundaries are not a trivial bioinformatic call.** A part's start/end and a
   sub-feature's extent are frequently poorly defined by sequence or consensus alone;
   the authoritative basis is **experimental** — mutational scanning, progressive
   5′/3′ truncation, or genetic dissection of the minimal functional element. When
   (re)delimiting a boundary: (a) prefer coordinates supported by such experiments and
   **cite that paper**; (b) if you only have consensus / alignment / deposit-annotation
   support, set a **lower `confidence`** and note the boundary is provisional; (c)
   actively look for a paper carrying truncation / mutagenesis / genetics data — **use
   it if accessible, otherwise add it to `sourcing/REQUESTS.md`** (with what it would
   resolve) for a human to provide. Do not silently tighten or extend a boundary on
   sequence evidence alone.

   **Part granularity — split *and* merge, both additive (from *What a part is*).**
   Granularity is wherever a span jointly satisfies **functional coherence** *and*
   **standalone use** — and that can be several nested levels at once, so the same
   principle runs in **both** directions. Hold *every* level that independently passes the
   test, linked by composition; nothing is either/or.
   - **Split / extract (downward):** a *sub-region* independently passes both tests (its
     own coherent function + used standalone). Mint it **and KEEP the composite** — both
     coexist as a deliberate subset/superset overlap (an explicit exception to step 1's
     "overlap → dedup", alongside the `ColE1`/`pUC_ori` variant siblings). e.g. `Pbla` =
     the full bla promoter region; `Pbla_P3` = the standalone strong P3 core.
   - **Merge / compose (upward):** an *adjacent ensemble* of same-class parts is itself
     used as one unit (one shared function + deployed together recurrently). Mint the
     **composite** and **KEEP the atoms** — e.g. the rrnB `T1`+`T2` tandem → a `rrnBT1T2`
     double terminator. A composite's sequence is **sourced fresh from the native /
     canonical deposit** (per the sequence-from-a-source rule), *not* assembled by
     concatenating member parts — assembly inherits member errors and drops the native
     junction/spacer.
   - **Evidence of standalone use (either direction):** a registry/standard identifier or
     conventional name (iGEM BioBrick, SEVA, …), primary literature / common constructs
     deploying *just* that span, or a recognized minimal/standard form — in **≥2
     independent contexts**. Absent that evidence, do **not** mint: keep the sub-region a
     sub-feature (don't split) or leave the atoms uncomposed (don't merge), and emit a
     `split` / `merge` **recommendation** instead — the conservative default is the form
     already attested.
   - **Naming & links:** the composite keeps the base slug; an extracted sub-part is
     `<base>_<element>` (`Pbla_P3`, `Pbla_P1`); a composed unit names the whole
     (`rrnBT1T2`). Link both ways — the composite's main feature lists its `component`
     part(s), each member records `sub_region_of` the composite (cross-link qualifiers,
     mirroring the promoter↔TF `regulated_by` link); fold shared synonyms onto the form
     they name.
   - **Boundaries still need experimental grounding** (truncation / mapping / mutagenesis),
     not consensus — else provisional + lower `confidence` (above). The two-criterion test
     decides *whether* a span is a part and *at what level*; experiment decides its *exact
     endpoints*.

   This is distinct from **atomicity**: a composite is a coherent ensemble of the **same**
   functional class acting as one unit; a span bundling *different* SO classes (a promoter
   *and* an RBS) is still split into atomic parts regardless of usage, because a part is
   one functional class.
5. **Set provenance.** Replace `provenance.sequence_source` with the real source.
6. **Add functional knowledge.** For any inducer / dynamic range / strength /
   host range claim, append a `functional_claims[]` entry with `type`, `label`,
   `value`, `source` (+ `quote`/`figure`), `confidence`, and the verification
   lifecycle (`analysis_status` + `cross_checked`; a freshly authored claim is
   `pending`/`false`, or `sources-pending` if its primary source was inaccessible).
7. **Validate it (candidate).** Run the full gate suite in one command — this
   mirrors CI exactly, so passing locally means passing CI:
   ```bash
   python tools/check_all.py
   ```
   It runs these, independent ones concurrently (`-j` sets how many at once): the
   content / requests / link guards, JSON-schema validation (`validate_parts.py`), regeneration of every generated artifact
   (`build_gb.py` → `build_catalog.py` → `build_rdf.py`) with a staleness check,
   the library quality gate (`check_library.py`), the SHACL shapes (`pyshacl`),
   and the tests (`pytest`). Run any one directly
   while iterating; run `check_all.py` before you commit.
8. **Promote to validated.** When the record clears the completeness bar (sourced
   provenance, SO-typed main feature, located sub-features where the part has
   internal structure, ≥1 cited reference, ≥1 functional_claim with a cited
   source or a page that cites one), move the `.json` to `parts/validated/` and write the curated
   `parts/validated/<slug>.md` (sections: Origin, Properties, Use, References) — the
   agent writes this, so a fully-researched part is validated, not left a candidate.
   Re-run step 7 (`validate_parts.py` enforces the bar). Leave a part in
   `candidate/` only when it is genuinely bare (sequence + minimal info).
9. **Commit + open a PR** with the `<slug>.json`, the generated `.gb`,
   `catalog.json`, and `catalog.ttl`/`.jsonld`. The independent `cross-check` pass
   later promotes claims to `analysis_status: verified` (earned by reading the
   primary source) — see the cross-check skill / `tools/apply_cross_check.py`.

## Autonomy — auto-apply vs human review

Automate every change that can be **mechanically verified**; ask a human only when a
decision is genuinely hard. The engine already emits the signals that separate the two —
classify each proposed change after the merge dry-run + gates.

**Auto-apply** (write → gates → commit, no human gate) when ALL hold — the change is
*additive, verified, and reversible*:
- **Sourced**: the sequence is source-verified (independent re-fetch + compare), or
  unchanged for an existing part.
- **Verified**: `ready_to_apply` — every kept sub-feature passed the JS coordinate +
  adversarial citation checks.
- **Non-destructive merge**: `tools/merge_part.py` reports **no `flagged_superseding`** and
  **no `flags`** — it only adds claims / references / provenance / synonyms or overwrites
  a not-yet-`cross_checked` claim; it never alters a verified (`cross_checked`) claim
  or a validated `.md`.
- **No structural decision**: no `redelimit` / `split` / `merge`-or-`compose` /
  `new_part`-extract / `rename` recommendation is being applied — only `metadata` / `note`
  / feature-annotation
  refinements.
- **Gates pass**: `validate_parts` · `build_gb` · `build_catalog` · `build_rdf` ·
  `check_content` · `pyshacl` · `pytest` all green.

Because every change is git-reversible and fully verified, an auto-apply change may be
**committed without asking** — to `main` where direct commits are permitted, otherwise via
an auto-merged PR per the repo's push policy.

**Escalate to a human** when ANY holds — the decision is *hard* or *not cleanly
reversible*:
- source **unverified / access-blocked** (→ `sourcing/REQUESTS.md`);
- any **verification failure** (a coordinate / subsequence / citation check failed);
- the merge would **overwrite or supersede reviewed knowledge** (`flagged_superseding`) or
  hits a **sequence / provenance conflict** (`flags`);
- a **structural / identity / boundary decision** — `redelimit`, `split`,
  `merge`/`compose`, `new_part`-extract, `rename` — these change *what the part is*, need
  experimental
  grounding, and aren't cleanly reversible once the part is cited or composed into
  constructs (even a `verified: true` structural recommendation waits for a human);
- a **gate fails** that re-synthesis cannot fix.

In short: the mechanically-verifiable additive layer (sourcing, annotation, claims,
synonyms, notes) **auto-lands**; only part-identity / boundary judgments and verification
failures need a human.

## Minimal record shape

```jsonc
{
  "schema_version": "1.0",
  "slug": "Pxyz", "locus": "Pxyz", "id": "Pxyz",
  "description": "one-line summary",
  "molecule_type": "DNA",
  "locus_annotations": { "topology": "linear" },
  "sequence": "tctgatt...",
  "references": [
    { "authors": "Doe J", "title": "...", "journal": "J 2020", "pubmed_id": "12345",
      "comment": "doi:10.x/y" }
  ],
  "features": [
    { "type": "promoter", "start": 0, "end": 51, "strand": 1,
      "qualifiers": { "label": ["Pxyz"], "db_xref": ["SO:0000167"],
                      "regulated_by": ["SomeTF"], "citation": ["[1]"] } },
    { "type": "regulatory", "start": 16, "end": 22, "strand": 1,
      "qualifiers": { "label": ["-35"], "parent": ["Pxyz"],
                      "regulatory_class": ["minus_35_signal"],
                      "db_xref": ["SO:0000176"], "citation": ["[1]"] } }
  ],
  "provenance": { "sequence_source": "Doe 2020, Fig 1 (PMID 12345)" },
  "functional_claims": [
    { "id": "inducer", "type": "inducer",
      "label": "Induced by X.", "value": { "inducer": "X", "mode": "..." },
      "ontology": { "inducer_chebi": null },
      "source": { "pmid": "12345", "quote": "...", "quote_source": "primary", "figure": "Fig 2" },
      "provenance": { "method": "ai-extraction", "from": "primary", "agent": "ai-assistant" },
      "confidence": "medium", "analysis_status": "pending", "cross_checked": false, "supersedes": null }
  ]
}
```

## Writing a description

The description is the first thing a person reads under the part's name, often the only one. It is written
for a biologist at the bench who has just found this part on a plasmid and asks: what is this, what does it do
for me, is there something I should know?

1. **First sentence: what it is and what it is for**, in everyday lab words. Not the name again (it stands right
   above), not where it starts and ends.
2. **Then what matters in use**, one or two sentences: the host, the inducer or antibody or enzyme it needs, what it
   is compatible with, what goes wrong. Pick what a user would decide on; leave out what they would not.
3. **A form of another part says how it differs in consequence** ("half as strong", "lacks the SacI site"), or that
   the difference is not known to matter. If someone could confuse it with a sibling, say which is which.
4. **Short.** One to three sentences, 60 to 360 characters, none over 32 words. One idea per sentence.
5. **No database talk.** No accession numbers, base or residue ranges, sizes in parentheses, "record", "deposit",
   "this part", "canonical", quotations, or author-and-year citations: size, source, claims and references each have
   their place on the page. A mutation that defines the part (`V84I`) may be named.
6. **Explain a term or do without it.** "Its copy number is held down by a small antisense RNA" rather than "controlled
   by the divergent RNA I / RNA II antisense system".
7. **Ask what a reader could get wrong.** What must they supply (inducer, ligand, partner protein, host, the next
   residue)? What can a shortened or changed form no longer do? Does the name promise something the sequence cannot
   do, as a tet promoter without its operator? Then read the page as a whole: each sentence can be true and the
   page still mislead by what it leaves out.
8. **Only what a source on the page supports.** Easier words must not say more than the source: no "strong",
   "most used" or "tightly regulated" without one. When little is known, say little.
9. **Details move, they are not lost.** Boundaries, base differences, deposits and doubts go to the main feature's
   `note` or to `provenance.sequence_source`.

| Instead of | Write |
|---|---|
| The p15A origin: the 546 bp natural ColE1-type replication origin from the RNA II promoter -35 to the RNA-to-DNA transition, whose copy number is controlled by the divergent RNA I / RNA II antisense system. Base 69 is C, as in the deposits V00309 / X06402 / X06403. | Origin of replication for E. coli, used in the pACYC plasmids. It is compatible with ColE1-type origins such as those of pBR322 and pUC, so a p15A plasmid can share a cell with one of them. |
| CBA promoter: the chicken beta-actin promoter (278 bp) as vectors carry it, the promoter of the CAG composite without its CMV enhancer or intron; its G tract at positions 107-122 has 16 G where the chicken gene record has 14. | Promoter of the chicken beta-actin gene, used to express genes in mammalian cells. It is one piece of the CAG promoter, which adds the CMV enhancer in front and an intron behind. |
| HIV-1 cPPT/CTS: the central polypurine tract and central termination sequence in pol, where plus-strand synthesis initiates centrally [...] (Charneau et al. 1994) [...] | HIV-1 element that raises gene transfer by lentiviral vectors. During reverse transcription it leaves a short overlap in the DNA, the central flap. The flap was reported to help the DNA enter the nucleus, though studies disagree about its role. |

`tools/check_descriptions.py` checks what a machine can (rules 1, 4 and 5); the rest is for the reader.

It also reads `provenance.sequence_source`, `provenance.closest_deposit`, the notes and the claims, which stand on
the part page too. They name the public record and how it compares ("UniProt:P0C2P0, identical over 130 aa."), never
the script, the fetch or the check behind it, and positions are written as bases or residues counted from 1.

## Facts with a fixed form

Some facts are what people choose a part by, and must be comparable between parts. Their claims have a fixed
`value`, set in `schema/claim_types.json` and checked by `validate_parts.py`:

- `copy_number`: see the next section.
- `inducer`: `{"inducer": "IPTG"}`, or a list. The name is the one in `schema/substances.json`, which also holds
  the substance's ChEBI number. A new substance is added there first, with a number read from ChEBI, or `null`
  when it has none.
- `fluorescence`: `{"excitation_nm": 488, "emission_nm": 507}`, the two peaks. The light somebody used in an
  experiment is not a peak.
- `host_range`: `{"hosts": ["Pseudomonas putida KT2440", "human HEK293T cells"]}`, one entry each, with full species names;
  `not_in` for where it was shown not to work.
- `strength`: `{"compared_with": [{"name": "proD", "times": "0.03"}], "host": "Escherichia coli"}`, or `"is": "stronger"` without
  a number; `{"level": "strong", "host": "Arabidopsis"}` when the source compares it with nothing in particular.

A change of the format of the files gets a version: `python tools/build_format.py --bump minor "what changed"`
writes it to `schema/format.json` and `FORMAT.md`, the page that explains every field.

## Copy number of an origin

An origin gives the copy number measured for a plasmid that carries it, as a `copy_number` claim with this
`value`, the most representative measurement first:

```json
{"copies": "15-20", "unit": "per cell", "plasmid": "pXYZ", "host": "E. coli", "condition": "37 °C, LB, exponential"}
```

`copies` and `unit` are the source's own (never convert per chromosome into per cell). The same origin
differs several-fold between plasmids, so a value without its plasmid is not a copy number. When a value
holds only with, or without, another part, say so: `"with_parts": ["rop"]` or `"without_parts": ["rop"]`;
the annotate page then shows it only on a plasmid that fits. Nothing measured: no claim.

## Compatibility of origins

Which origins are compatible is written in one file, `replicons.json`, and never on a part. The page
[Compatibility of plasmid origins](https://plasmidpedia.github.io/origins/), the section on the page of each
origin, the index, the RDF and the filters are all made from it, so a new pair appears everywhere at the next build.

- A **replicon** groups the parts of one origin (`"parts"`, the main one first), with its incompatibility group and the source of it.
- A **pair** is written once, and holds both ways:

```json
{"a": "p15A", "b": "pSC101", "compatible": true, "host": "e_coli", "tested": true,
 "sources": [{"pmid": "...", "quote": "the sentence of the paper", "read": "full_text", "tested": true}]}
```

`tested` is true when the source shows an experiment, such as two plasmids kept together or one lost, and false
when it only says so. Then run `python tools/cited.py --write`: it adds the
authors and the title of a new paper to `papers.json`. A pair nobody reported is left out: it shows as not known. `python tools/validate_parts.py` checks the file, and refuses a pair written on a part.

## Part stories

`stories/<key>.json` tells where a part came from: a one-line hook and two to four sentences,
shown on the part's page and to anyone whose plasmid carries it. The bar is the same as for a claim,
and stricter in one way: **every sentence, the hook included, quotes the passage it rests on**, from
a source its author opened, and a second agent or person checks each sentence against that source
before it is merged. Never write one from memory. `common_name` is what a bench biologist calls the
part, and `names` lists the slugs it is a name of. Shape: `schema/story.schema.json`; checked by
`tests/test_stories.py`.

**True or gone.** A story must survive a specialist reading it. In doubt, delete the sentence; a
short story, or none, costs nothing. Before a story is merged, someone who did not write it:

1. reads it blind, before opening any source, and writes down what each sentence asserts *and
   implies* (a cause, "only", "first", what the part does by itself), and whether that is known to be so;
2. opens each source and compares word by word. A quote that exists proves little: the usual errors
   are a dropped qualifier, a cause the authors did not give, a number without its condition, two
   papers merged, and a finding on a relative or a longer fragment credited to this part. An abstract
   supports only what the abstract says;
3. searches once for evidence against each doubtful point.

`tools/check_story_quotes.py` looks up every quote in PubMed and PubMed Central (needs the network).
The same two readings apply to a part's description, notes and `.md` page.
