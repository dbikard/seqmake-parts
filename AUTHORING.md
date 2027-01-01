# The rules for parts

Everything that decides what a part is, where its sequence comes from and what may be said about it, in the order the
questions come up. For one correction, one fact or one part, [`CONTRIBUTING.md`](CONTRIBUTING.md) is enough.
[`FORMAT.md`](FORMAT.md) explains each field of the file. If two documents disagree, this one wins.

1. [Is it a part?](#1-is-it-a-part)
2. [Where does the sequence come from?](#2-where-does-the-sequence-come-from)
3. [Name it and file it](#3-name-it-and-file-it)
4. [Annotate what is inside](#4-annotate-what-is-inside)
5. [Link it to other parts](#5-link-it-to-other-parts)
6. [Say what it does](#6-say-what-it-does)
7. [Write for a reader](#7-write-for-a-reader)
8. [Tell where it came from: stories](#8-tell-where-it-came-from-stories)
9. [Change or retire a part](#9-change-or-retire-a-part)
10. [What needs a person's decision](#10-what-needs-a-persons-decision)

**Three rules above all others**

- **From a source, never from memory.** Bases, numbers and statements come from a record or a paper that you have opened.
- **True or gone.** In doubt, delete the sentence. A short page costs nothing, a false one costs an experiment.
- **People write the JSON and the `.md`; the program makes everything else.** It builds the GenBank files, `catalog.json` and the rest in `built/`, which is not committed.

`plasmidpedia check` tests what a program can test of all this. `plasmidpedia help` lists every command named below.

---

## 1. Is it a part?

A part is a sequence that **does one thing** and is **used as a unit**. Both are needed:

- does one thing, but never used alone (a -10 box, the hairpin of a terminator): a feature inside a part;
- used often, but without one function (a binding site, a terminator and a cloning site that happen to travel together): a
  cloning leftover, not a part. Cut it down to what has a function, or leave it.

A promoter and a ribosome binding site are two parts, whatever the plasmid does with them.

**Small and large can both be parts.** When a piece and the whole are each used on their own, both are in the catalog, linked by
`component` and `sub_region_of`: `rrnBT1`, `rrnBT2` and the double terminator `rrnBT1T2`. "Used on its own" means a registry number, a
name people use, or papers and plasmids that carry just that span, in at least two independent places. Without it, keep the form
that is there. A larger unit is taken from a natural or public sequence that holds it whole, never pasted together from its pieces. A piece is
named after the whole: `Pbla_P3` in `Pbla`.

### A new element

It enters in one of three ways. The numbers are applied as written: just under is under.

| Way in | What it takes |
|---|---|
| **Used** | at least 5 plasmids from at least 2 independent groups carry it, or 3 public deposits from different submitters |
| **Shown to work** | a paper or preprint measured what it does, its exact sequence is in a public record, and others can reuse it on its own. One group is enough. |
| **Completes a set** | other parts need it to work (the transposase of the piggyBac ends), or it is the missing member of a short published series. It still needs a public sequence and a source for what it does. |

A part that enters because it was shown to work, by one lab, says so in its description until others use it: "Described by one lab so far", and "in a
preprint" when that is the only source. From a library, take the members its authors recommend, not all.
An element under 20 bases can match by chance: it waits if the annotation engine cannot ask for its exact sequence or its context.

### Which form is the main part

Elements travel in several forms. Count them in a broad sample of deposited plasmids.

- **The form most plasmids carry is the main part.** The earliest published form keeps that place if at least 70% as many plasmids carry it.
- **Another common form is a part of its own**, `variant_of` the main one and named "<name> (<form>)". Common means: at least 20
  plasmids of the sample from at least 2 groups, and either 15% of the element's carriers or 100 plasmids.
- **A form shown to work differently** is a part without any count.
- Any other form is not a part. The note of the main part can say how it differs. Forms found in a few recent deposits are mostly drift.
- **A site whose smallest working sequence was found by experiment** (recombination, integration, transposition, binding) has that
  sequence as its main part, however many plasmids carry a longer span.
- **A part whose exact form nobody carries** takes the sequence of the most common form and keeps its name; if that form is a part already,
  the old one is retired into it.

### Before you add

`plasmidpedia overlap --seq <bases>` finds the parts that share sequence with yours. If one is the same element, improve that one. Never
dismiss an unexpected match of 16 bases or more: it often shows that one of the two holds something that does not belong to it.

## 2. Where does the sequence come from?

**A source is a public record that anyone can fetch again**: a database deposit, an entry of UniParc, FPbase or the PDB, a paper (text, figure, supplement), or
a patent. A map from a vendor or a lab (SnapGene, Benchling) is not one.

- `source` names the record **the bases were taken from**. References about the element do not make a part sourced.
- Take each form from the earliest public deposit that carries it exactly, and add it to `records` as `GenBank:<accession>`. `plasmidpedia find-source --slug <slug>` searches for it and
  compares the part with the records you name.
- A deposit that matches nearly goes in `closest_deposit`, with the differences. The part is then not sourced.
- A designed part that no record can hold alone (a tag, a consensus site) says so in `source_note`, and its `source` is the paper that defines it.
- `plasmidpedia check sources --slug <slug>` fetches the record again and compares the bases at the positions you gave. Run it: it needs the network, so the automatic checks do not.
- If you cannot open a source, do not guess. Say which one, and stop there.
- Papers are read, cited and quoted briefly. No PDF, full text or figure goes into the repository or to anybody else.

**When the bases differ from the record:** a difference inside the sequence is either a mistake in the part (correct it) or another form (see
[above](#which-form-is-the-main-part)). A difference at an end is a question of [where the part ends](#where-things-begin-and-end).

**The source has fields of its own**, and the page of the part is written from them:

```json
"source": {"record": "GenBank:S78175", "title": "kanMX module; Wach et al. 1994", "start": 43, "end": 386},
"other_records": [
  {"record": "GenBank:AJ002680", "title": "pFA6a-kanMX4", "start": 115, "end": 458},
  {"record": "GenBank:AE016817", "title": "the A. gossypii genome", "start": 58674, "end": 59017, "strand": -1,
   "differs": "4 bases: C at 215, G at 224 and AA at 343-344, where this form has G, C and CC"}
],
"source_note": "It ends at the start codon."
```

- `start` and `end` are positions in the record, counted from 1, both included. `strand` is -1 for the other strand.
- A protein from UniProt or NCBI needs no positions when it is the whole entry. One encoded in a DNA record names it in `protein`.
- A sequence printed in a paper: `"record": "pmid:23727987"`, and in `place` the table or figure.
- A part changed on purpose says how in `differs`, in its `source`.
- `other_records` are two or three that hold the same sequence, and those whose difference matters.
- `source_note` is for what the fields cannot say, such as how the ends were chosen. Most parts need none.

### Proteins

A coding part is stored as its protein, starting with `M`, with its `UniProt:` (or `NCBI:`) accession in `records`. If its sequence is not
that of the entry, `plasmidpedia uniprot <slug>` decides in this order, and never changes the sequence by itself:

1. `variant_rationale` says why the part differs (dCas9): kept.
2. The exact sequence has another UniProt accession: the part is pointed to that one.
3. A close variant of the same length: kept and marked `variant_unreviewed`, until somebody says whether it is meant or a mistake.
4. Anything else: reported as the wrong accession.

## 3. Name it and file it

**Name**

- Begin with what the part is; the organism goes last, in brackets, and only if needed: `tracrRNA (S. pyogenes)`. Lists cut long names at the
  end. A name in common use keeps its form (`HIV-1 RRE`, `lambda attP`).
- One name, one part. A name or synonym belongs to a single part.
- A name must not end like a change to a part: `(t24c)`, `(1-280)`, `(Δ...)`, `(modified)`, `[...]`, `% len`, `+12aa`. `(pBR322)` is fine.
- **A resistance gene is named after the gene, not the phenotype**: the symbol of NCBI's Reference Gene Catalog (`blaTEM-116`,
  `aph(3')-IIa`), else the UniProt gene name (`pac`). What it resists goes in `marker` (`AmpR`), which is shown in brackets.
- Put every other name it goes by in `synonyms`: literature, registry numbers, abbreviations. A generic one (`AmpR`) goes to the main part of its family.

**Type and kind.** `type` is the word a bench scientist would use, one for each part, from `schema/part_types.json`. Tags, linkers and
recombination sites also have `subtypes`, as many as fit.

**Hosts.** `hosts` lists every group of organisms the part is **used in**, from `schema/hosts.json`; `any` stands alone, for what works wherever it is
expressed, such as a fluorescent protein or a tag. Where the gene comes
from is no evidence of where it is used. A bacterial group other than `e_coli` needs a statement in the part whose source shows it working there.
`bacteria` is added for a part with a broad range, or shown in a bacterium that has no entry of its own. A new group needs four parts with evidence.

**Sequence Ontology.** `plasmidpedia new` writes the term. Choose the class, not a finer one: a ribosome binding site is `SO:0000139`. The
GenBank key (`genbank_type` of the part, `type` of a feature inside it) sometimes requires another word:

| GenBank key | also needs |
|---|---|
| `regulatory` | `regulatory_class`: `enhancer`, `insulator`, `polyA_signal_sequence`, `minus_35_signal`..., or `other` with a note |
| `repeat_region` | `rpt_type`: `inverted`, `direct`, `long_terminal_repeat`; `inverted` and `terminal` for an AAV ITR |
| `mobile_element` | `mobile_element_type`: `transposon:<name>`, `insertion sequence:<name>`, `integron`, `other:<name>` |

When no key fits, use `misc_feature` with the most exact term as `role`: an IRES `SO:0000243`, a packaging signal `SO:0000715`, the RRE
`SO:0000388`, a cPPT `SO:0000435`. Anything made of restriction sites carries `SO:0001954`, which tells the annotation engine to accept it
only without gaps. A term that is new here is added to `plasmidpedia/model/ontology.py` and to the type's list in `schema/part_types.json`,
after looking it up on EBI OLS.

**A published series** measured together (the Anderson promoters) shares a `collection`, described in `data/collections.json`.

## 4. Annotate what is inside

A feature inside the part has a `name`, a `type`, a place (`start` counts from 0, `end` is not included) and the `papers` it rests on. If it lies in another feature, `inside` names that one.

### Where things begin and end

Sequence alone rarely tells. The ends come from experiments: deletions, truncations, mutations. Cite the paper that did them. With only an
alignment, a consensus or a depositor's annotation, say in the note that the end is provisional, and compare your positions with the
annotation of an independent deposit. Do not shorten or lengthen a part on sequence evidence alone.

**A bacterial promoter taken from its gene** begins at the outermost site of its regulator or at base -60, whichever is further, and ends at the
start of transcription. The leader of the mRNA and its ribosome binding site are not in it. If most plasmids carry another span, that span is the
main part ([above](#which-form-is-the-main-part)) and the note says where it begins and ends. What a vector adds, such as a lac operator behind the
promoter, is a part of its own; the whole unit is one too only if it is used as such elsewhere.

### Evidence for a sub-feature

A -35, a -10, a start or an operator has `"evidence": "experimental"` and cites the paper that located it (a box drawn in a
deposit, without such a paper, does not count), or `"evidence": "predicted"`. A
predicted box is allowed only if `plasmidpedia promoter-boxes` finds exactly one reading (spacing and start after Harley and Reynolds 1987):

1. a -35 and a -10 hexamer, 16 to 18 bases apart;
2. at least 4 of 6 consensus bases in each (TTGACA, TATAAT), and 9 of 12 together;
3. the A at position 2 and the T at position 6 of the -10;
4. a mapped start, if there is one, 5 to 9 bases after the -10;
5. no other reading on the strand that scores as well;
6. no source that contradicts it.

Its name ends in `(predicted)`. If one of these fails, draw no box and leave the candidates to the note.

### Proteins: take the marks from UniProt

Do not write domains, active sites or binding residues by hand. `plasmidpedia uniprot <slug>` imports them with their source.

- If a paper gives one consistent set of domains and UniProt has none or a mixture (Cas9), put its limits in `schema/protein_domains.json` with
  the quote. Every part with that accession gets them; a protein without an entry is listed as `part:<slug>`. The pieces of a divided domain
  (RuvC) are named once under `groups`, and get one color.
- If UniProt only says "substrate", name it in `schema/protein_substrates.json`, or the mark is left out.

**If papers number the residues differently** (Ambler numbering of TEM; GFP without the valine after Met1), the part says so once.
`residue_numbering` is a list of `start[-end]:offset`, counted from 1 in the part: published number = position + offset, as in
`1:+2,237:+3,250:+4`. `numbering_source` says who counts so, and its first words name the scheme for the reader. The part's own marks then
carry the papers' numbers. Differences in a visitor's copy are always counted from the start.

### Variants

A `variant_of` another part carries one `misc_feature` for each change, written by `plasmidpedia new --variant-of`, or later by `plasmidpedia variants <slug> --write`, and proved by the
library check: undoing them gives the original back.

- The name says what is there, then what the original has: `V184 (A in blaTEM-1)`, `base T148 (C in ColE1)`, `extra GCC (not in X)`,
  `lacks TATA (present in X)`. Never `A184V`: that is how a difference in a visitor's own copy is written.
- A change known by a name carries it, and the note says what it means to somebody who finds it on a plasmid, if a source shows it.
- The link runs from the derived form to its original, whichever is more common.
- A form that is only shorter or longer has no such features.

### Operators

An operator is a part of its own: the sequence its regulator recognizes, not the footprint. Inside a promoter it takes the name, the type and
the bases of that part, and the promoter lists it as `component`. A copy with changes is named after the part it is in (`tetO2 (Pmyc1tetO form)`),
and its note says which bases differ.

## 5. Link it to other parts

Each link is a field of `links` with the slug of the other part. Write it on one side; both pages show it.

| Link | When |
|---|---|
| `variant_of` | made from the other part, or 98% identical to it |
| `related` | two natural sequences that are nearly alike, neither made from the other |
| `component` / `sub_region_of` | one holds the other's whole sequence |
| `cognate` | they only work together: transposon end and transposase, att site and integrase, degron and receptor |
| `regulated_by` | the protein that acts on a promoter or an operator. A statement then says whether it represses or activates. |

**Every overlap is declared**, because the catalog is matched against plasmids and an undeclared one puts a wrong name on all of them. A part
that holds another names it in a link, or in a feature with its name over the copy. A part that is not a gene holds no gene, and a
DNA part has at least 20 bases. `plasmidpedia check library` tests this. A justified exception goes in `data/exceptions.json` with its reason.

## 6. Say what it does

Each entry of `statements` is one sentence (`says`) with its `paper`, `pmid:` or `doi:`, and the paper's own words in `quote`. How statements are
checked: [`guides/STATEMENTS.md`](guides/STATEMENTS.md). A new one is `pending` until a second reader has opened the source.

- Quote the primary paper. What a review says needs the paper behind it (`sources-pending` until then).
- **Say no more than the source.** Usual faults: one host told as "bacteria"; a test tube told as a cell; "3 times stronger" without saying than
  what; "up to" left out; a changed construct told as the plain part; a suggestion told as a result.
- Never write a statement to fill a slot, and never give a figure number you have not seen.

Facts that people choose a part by have a fixed `value` (`schema/statement_types.json`), so that parts can be compared:

| `type` | `value` |
|---|---|
| `inducer` | `{"inducer": "IPTG"}` or a list, as named in `schema/substances.json`. Add a new substance there first, with its ChEBI number, or `null`. |
| `fluorescence` | `{"excitation_nm": 488, "emission_nm": 507}`: the two peaks, not the light somebody used |
| `host_range` | `{"hosts": ["Pseudomonas putida KT2440"]}`, and `not_in` where it was shown not to work |
| `strength` | `{"compared_with": [{"name": "proD", "times": "0.03"}], "host": "Escherichia coli"}`; `"is": "stronger"` without a number; `{"level": "strong", "host": "..."}` when compared with nothing |
| `copy_number` | `{"copies": "15-20", "unit": "per cell", "plasmid": "pXYZ", "host": "E. coli", "condition": "37 °C, LB"}` |

**Copy number** always names the plasmid: the same origin differs several-fold between plasmids. `copies` and `unit` are the source's own, never
converted. A value that depends on another part says so with `"with_parts": ["rop"]` or `"without_parts"`. The most typical measurement comes first.

**Compatibility of origins** is written in one file, `data/replicons.json`, never on a part. A replicon groups the parts of one origin. A pair is written once and holds both ways:

```json
{"a": "p15A", "b": "pSC101", "compatible": true, "host": "e_coli", "tested": true,
 "sources": [{"pmid": "...", "quote": "the sentence of the paper", "read": "full_text", "tested": true}]}
```

`tested` is true when the source shows the experiment. A pair nobody reported is left out. Then `plasmidpedia build cited-papers --write` adds the paper.

## 7. Write for a reader

### Writing a description

The description is the first thing, and often the only thing, a person reads. They have just found this part on a plasmid and ask: what is it,
what does it do for me, is there something I should know?

1. First what it is and what it does by itself, in everyday lab words. Not the name again. The text is shown on every plasmid that carries the part, or
   a piece of it, so it must be true wherever the part stands: a common use is given as a use ("used to ...", "fused to X, it ..."), never as a
   fact about what stands around it ("fused to X", "placed behind a gene").
2. Then what matters in use: the host, the inducer or partner it needs, what goes wrong.
3. A form of another part says what the difference means in use, or that none is known.
4. One to three sentences, 60 to 360 characters in all, no sentence over 32 words, one idea in each.
5. No accession numbers, base ranges, citations, or words such as "record", "deposit", "canonical".
6. Explain a term or do without it.
7. Ask what a reader could get wrong. Does the name promise something the sequence cannot do, as a tet promoter without its operator?
   Each sentence can be true and the page still mislead by what it leaves out.
8. No "strong", "most used" or "tightly regulated" without a source on the page.

| Instead of | Write |
|---|---|
| The p15A origin: the 546 bp natural ColE1-type replication origin from the RNA II promoter -35 to the RNA-to-DNA transition, whose copy number is controlled by the divergent RNA I / RNA II antisense system. Base 69 is C, as in the deposits V00309 / X06402 / X06403. | Origin of replication for E. coli, used in the pACYC plasmids. It is compatible with ColE1-type origins such as those of pBR322 and pUC, so a p15A plasmid can share a cell with one of them. |
| CBA promoter: the chicken beta-actin promoter (278 bp) as vectors carry it, the promoter of the CAG composite without its CMV enhancer or intron; its G tract at positions 107-122 has 16 G where the chicken gene record has 14. | Promoter of the chicken beta-actin gene, used to express genes in mammalian cells. It is one piece of the CAG promoter, which adds the CMV enhancer in front and an intron behind. |

**The note** of the main feature takes the details: ends, base differences, doubts. Bases and residues are counted from 1 in any text.

**All text**

- says what the part is now. How it changed is in git and in `data/changes.json`. Where the bases came from is in `source` only.
- names no lab, no private plasmid, and no program that uses the catalog.

**The longer page** (`<slug>.md`: Origin, Properties, Use, References) is optional: most complete parts have none. A part with a page is sourced and has a
reference and a statement that cites its source.

## 8. Tell where it came from: stories

`stories/<key>.json` holds a headline and two to four sentences on where a part came from, for the page of each part it applies to. **Every
sentence, the headline included, quotes the passage it rests on.** A story must survive a specialist. Before it is merged, somebody who did not write it

1. reads it without the sources, and writes down what each sentence says *and implies* (a cause, "only", "first");
2. opens each source and compares word by word. That a quote exists proves little: the usual errors are a dropped qualifier, a cause the authors
   did not give, two papers merged, a finding on a relative credited to this part;
3. looks once for evidence against each doubtful point.

`common_name` is what a biologist calls the part. `plasmidpedia check story-quotes` looks up the quotes (it needs the network). The site publishes them
together, without the quotes, as `stories.json`.

## 9. Change or retire a part

- **Record it.** Other programs copy names and sequences from here. After a new name, a new sequence or a retirement, run
  `plasmidpedia changes record`; a pull request without it fails. A part that is only new needs no record.
- **Never just delete a part.** Its address is permanent. `plasmidpedia retire` writes `data/retired.json` (the date, the reason, what replaces it),
  moves its names to the replacement and lists what still points to it. The old address then explains what happened. A retired slug is never used again.
- **A change to the format** of the files gets a number: `plasmidpedia build format --bump minor "what changed"`.
- **One line of the `.gb` is read by other programs** and keeps its wording: `Catalog status: <validated|candidate>, <sourced|unsourced>`. There, "validated" only
  means that the part has the longer page.

## 10. What needs a person's decision

An agent may propose a change as a pull request without asking first when it only adds, everything in it was checked against its source, and
all checks pass: a source, a feature, a statement, a synonym, a clearer text.

A person decides when

- it changes what a part we have **is**: its name, its ends, splitting or joining parts. In a new part, choose, and give the reason in the
  pull request;
- it replaces a statement that a second reader has confirmed, or the sequence disagrees with its source;
- the source could not be opened, or a check fails and the reason is not clear.

Nothing is committed to `main` directly. A maintainer merges, once the checks have passed.
