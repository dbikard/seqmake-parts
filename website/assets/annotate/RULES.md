# Annotation rules

These are the rules `seqmake-annotate` follows when it names the DNA of a plasmid,
and the reasons. Read them when a name surprises you.

Words used here:

- A **part** is one entry of the catalog you give. It is **sourced** when it
  names the public record or paper its sequence comes from.
- A **match** is a place where your DNA looks like a part. It is **whole** when
  the whole part is there, with or without changes. If not, it is a **piece**.
- A **person's feature** has `/source="user"` or `/lock="manual_edit"`. An
  **imported feature** is any other feature that was already in your file.

Three ideas are behind most rules:

1. **Same DNA, same annotation.** To annotate twice, to start the circle at
   another base or to turn the sequence around must not change the names, so that
   a difference between two maps means a difference in the DNA. One exception
   remains: the numbers of copies, `_1` and `_2`, follow the start of the record.
2. **A name is a claim.** To lose a feature that is there is the worst error. To
   give a wrong name is the next. To give no name is the smallest.
3. **What a person wrote is not lost.** When a standard name replaces yours, your
   name is kept as a synonym.

## What gets a name?

- **A whole part**, exact or with some changes, wherever it lies, also inside a
  longer feature of your file. A part of a few bases must also be unlikely by
  chance in a plasmid of that size.
- **A piece of a part**, if it is at least 10% of the part and is not likely to
  be chance. The chance test asks how many such pieces random DNA of the same
  size would give; the limit is 0.1. So 15 bases of a long gene get no name.
- **A protein** is compared as amino acids, in the six reading frames, so another
  codon usage does not hide it. It must agree at 95% or more. Under 95%, a relative
  is named over its whole length only if it agrees at 90% and shows half of the
  part. If not, only its most similar stretch is named.
- **A short tag** (6 to 40 amino acids, such as 6xHis or Myc) is searched in
  short reading frames too. Tags are often used without a long gene.
- **A Kozak or Shine-Dalgarno sequence**, if the catalog has one, is named only at
  the right distance before a start codon that opens 50 codons or more. Anywhere
  else these few bases are chance.
- Genes and promoters that match no part are not predicted.

**When several parts match the same bases, one wins.** Each match gets a score:
the bases it explains, minus 8 for each change (8 residues in a protein),
multiplied by the share of the part that is there. The share does not count for a
gene, because a piece of a gene says more than a piece of a promoter. An exact
whole part gets a small bonus, and a cut one a small penalty. The best score gives
the name. On a tie, a sourced part wins. The position never decides.

Two names stay on the same bases in these cases:

- one is a protein and the other is a DNA element: both are true;
- an exact, whole, smaller part lies inside a larger one. The SV40 origin stays
  in the SV40 promoter.

**Unread bases are not evidence.** An `N` is neither a match nor a change:
`Ptac` with one `N` is `Ptac`. If more than 10% of the bases are unread, the part
is not named. If the `N` hides the one base that separates two parts, neither is
named, unless one is a declared variant of the other. Then the original is named.

## How do I read a label?

Round brackets count **bases**. Square brackets count **amino acids**. Counting
starts at 1, at the 5' end of the part or at its first codon.

| Label | Meaning |
|---|---|
| `Ptac` | the whole part, no known difference |
| `Ptac (c5t)` | base 5 of the part is C, yours is T |
| `catA1 [V11A]` | residue 11 is Val in the part, Ala in yours |
| `mCherry [7 changes]` | more than five changes: they are counted, and each is marked on the map |
| `rrnBT2 (31-58)` | a piece: bases 31 to 58 of the part |
| `mCherry (1-300)` | a piece of a gene: bases 1 to 300, so codons 1 to 100 |
| `rrnBT1 (20-67) (c35a)` | a piece with a change; both are counted in the whole part |
| `ColE1 (Δ300-305)` | bases 300 to 305 are missing |
| `mCherry [Δ101-110]` | residues 101 to 110 are missing, the frame is kept |
| `ColE1 (300insGCTAC)` | these bases come after base 300; more than 9 are counted: `(300ins35bp)` |
| `mCherry [100insGSGS]` | these residues come after residue 100; 10 or more are counted: `[100ins12aa]` |
| `catA1 [X40*]` | a stop at codon 40 of a gene of your file; X: the first residue is not told |
| `mCherry +4aa` | the stop codon is lost; four more residues are read before the next stop |
| `mCherry-sfGFP` | a fusion, from the N to the C terminus |
| `mCherry-[391 aa]` | a fusion of mCherry with 391 residues that no part names |
| `rrnBT1_1`, `rrnBT1_2` | two copies of the same element |

Notes on these forms:

- **Some catalog names have brackets too**: `rep pSC101 (vector form)`, `rrnBT2 (28 bp form)`.
  Only a group made of changes or a range says something about your copy.
- **A piece of 95% or more of its part has no range** in its label. Its
  `/partial_match` gives the share that is present.
- **Each change is also a small feature** at its place, a child of the feature it
  changes: 1 base for a base, 3 for a codon.
- **A silent change does not change the label** of a gene matched as a protein.
- **A start codon is read as Met.** ATG, GTG and TTG are starts, and one in place
  of another is not a change.
- **A variant with its own name is a part.** `dCas9` is `dCas9`, not `cas9` with
  two changes, if the catalog has it.

## When is a feature called a piece?

A feature the package draws has the type of its part while 90% or more of the part
is there. A shorter match is a `misc_feature`, because part of a promoter may not
work as a promoter. `/truncated_original_type` keeps the type of the part.

A long piece tells you what your DNA is. A short one is often only a leftover of
an old cloning step. So a piece of a **non-coding** part is marked
`/tier="minor"` when it has under 150 bases or under a third of the part. It is
not minor when 85% of the part is there. A viewer can hide the minor ones. A
piece of a **gene** is never minor, since a cut gene matters when you plan a
cloning.

## What is a gene here?

A `CDS` is an open reading frame: a start codon, a stop codon at the end, a
length that is a multiple of 3 and no stop inside. A tool that reads `CDS` must be
able to trust it. When a `CDS` of your file is not one, its type changes and a note
says why:

| Problem | Result |
|---|---|
| a stop inside | `misc_feature` with the change, such as `geneX [X40*]`; the parts before and after the stop are drawn as `geneX (1-120)` and `geneX (121-606)` |
| no start codon | `protein_domain`, same name and place |
| a length that is not a multiple of 3 | `misc_feature`, same name |
| `/pseudo` | `misc_feature`, same name |
| no stop at the end | extended to the next stop, and named with `+4aa`; under 5 codons, a `misc_feature` |
| only the stop codon is not included | no change |

Two repairs keep the gene a `CDS`:

- if its ends are at most a codon away from a clean reading frame of 50 codons or
  more, it takes the ends of that frame;
- if an imported `misc_feature` runs exactly from a start codon to its stop, over
  50 codons or more, it becomes a `CDS` with its own name. This does not happen by
  chance.

## How are fusions drawn?

A fusion is one `CDS` over the whole reading frame, with its proteins as
`protein_domain` children. It is drawn when one frame holds:

- two or more proteins the catalog or your file names; or
- a `CDS` of your file and a tag in the same frame: `mCherry-FLAG`; or
- one whole catalog protein of 50 residues or more, and 50 or more residues next
  to it that nothing names: `mCherry-[391 aa]`. Residues read from the back of a
  known gene do not count: two genes back to back are no fusion.

A stretch of 50 residues or more without a name is shown by its length. A
shorter one, most often a linker, is not shown. The fusion starts at the ATG of its first
protein, if it has one, or at an ATG ahead of it in the same frame that stands
in a full Kozak sequence (`GCCACCATG`): a signal peptide cloned ahead of EGFP is
part of the protein. A very long label can be shortened in the middle.

A catalog protein with only short tags beside it, and no `CDS` in the file, gets
no fusion: the protein and the tags are drawn alone.

## What is a child of what?

`/parent` means "is a part of". It is written when the child lies fully inside the
parent and the two types fit:

- in a gene: protein domains, tags, active sites, untyped marks. A promoter, an
  origin or a terminator inside a gene is **not** its child: it is another
  element on the same bases;
- in a promoter: its -35 and -10 boxes, operators, smaller promoters;
- in an origin: its own promoters, its protein binding sites, untyped marks;
- in a terminator, a transfer origin, a recombination site, an RNA, an RBS or a
  binding site: a smaller element of the same type, and untyped marks.

More rules:

- Two features that only overlap are not parent and child, and a
  `protein_domain` must be in the reading frame of its gene.
- Strand must agree, but not for elements that have no direction here: origins,
  binding sites, and untyped marks in a non-coding element.
- A part brings the sub-features its catalog entry declares. `Ptac` comes with
  its -35, its -10, its +1 and its `lacO`. A piece under 90% brings none.
- A piece is never the parent of a feature of your file.
- Two features of your file with one name: the one inside the other is its child.
  If they only overlap, both stay, numbered `_1` and `_2`.

## What happens to the features of my file?

**A person's feature** keeps its name, type and position. The package may add a
note, such as `closest library part: Ptac (c5t)`, and citations. If a person's
`CDS` is not a reading frame, the report says so and nothing is changed.

**An imported feature** is compared with the part found on the same bases. They
are the same element when their ends agree within 5% of the length. They are also
the same when one holds the other, they share 80% of the longer, and the type or
the exact name agrees.

| The match | What happens to the imported feature |
|---|---|
| whole, sourced part | it becomes the part: name, type, sub-features and ends. Your name becomes a `/synonym` |
| more than 5 changes, and your name is not the part's | it stays, with a note: it may be another variant with a name of its own |
| read on the other strand, with changes | it stays, with a note |
| the result would not be a valid feature, such as a `CDS` with a stop inside | it stays, with a note |
| unsourced part | it stays, with a note: such a part is not a good enough reason to rename |
| a piece of the part | it stays, with its type, and with a note that says how much is there |

- No match deletes a feature of your file.
- A valid gene is never made shorter. If your `CDS` holds a tag and mCherry, it
  keeps its ends. If mCherry is 80% of it or more, it takes the name `mCherry`,
  your name becomes a synonym, and a note says which bases the part covers. If
  mCherry is less, your name stays and mCherry is drawn inside.

**What is removed.** Exact copies; a `gene` on the same bases as its `CDS`; one of
two features of the same type on the same bases (its name becomes a synonym of the
other); and marks under 8 bases that add nothing:

- marks with no name, or with a name such as `Feature 3`;
- restriction sites that are still there, because a program can find them again;
- primer and sequencing read names;
- a start or stop mark on the first or last codon of a `CDS`;
- marks that only repeat the name of a known part, or of the longer feature around
  them. If such a mark has a note of its own, it stays, named by that note.

Other short marks stay: a PAM, an overhang, a mutation such as `D300N`, a modified
or removed site such as `modified BsaI`, an RBS, and any label the rules do not
know. A `-35` or a `catalytic Asp` becomes a child of the promoter or gene around
it. Primers of 8 bases or more stay. Each removal is in the report of the call, but
for an exact copy of a feature that stays, so you can restore it.

## What about origins and resistance genes?

- An origin is compared like any other DNA part. Close relatives exist, and the
  label shows which one is nearest: `pUC ori`, or `ColE1 (c50t)`.
- The gene of a replication protein is a `CDS`, not an origin. Its origin is a
  feature of its own.
- A resistance gene is named after its part, with its changes. The package does
  not say which antibiotic works: a changed or cut gene may give no resistance.
