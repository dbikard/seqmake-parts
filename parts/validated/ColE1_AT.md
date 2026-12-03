ColE1 (vector form): the vector form of the ColE1/pMB1 origin, ColE1 with t393a/a394t in RNA II, downstream of RNA I; the full 771 bp region, from the RNA II promoter -35 through the replication start and a DnaA box to the end of the lagging-strand primosome assembly site (pas). Carried in full by early cloning vectors such as pEX2 and by the human ORFeome pENTR223 entry clones.

## Origin
The part is [`ColE1`](ColE1.md), the origin region of pBR322, with two adjacent changes, t393a and a394t in the part's numbering (A2730T and T2729A on pBR322's top strand). It is the cloning vector pEX2's origin (X03174) and occurs as early as X01803 (1985). About 1,200 GenBank deposits from some 365 submitters, 1985 to 2025, carry exactly this 771 bp, besides 12,678 human ORFeome pENTR223 entry clones from one submitter. None of 200 random Addgene plasmids carries it: current vectors carry the canonical or the pUC form.

## Properties
- **Replication and copy number, as ColE1.** Copy number is set by the RNA I:RNA II antisense system. RNA II, the replication primer, runs on the top strand from its transcription start at 37 to the RNA-to-DNA transition at 589, where RNase H cleaves the longer transcript ([PMID 6156450](https://pubmed.ncbi.nlm.nih.gov/6156450/)); the antisense RNA I runs on the bottom strand from 147 (5' end) to 41 and inhibits primer formation ([PMID 6165011](https://pubmed.ncbi.nlm.nih.gov/6165011/)). Both sets of ends are the ones the ColE1 deposit J01566 annotates, mapped by alignment. The RNA II promoter (-35 TTGAGA at 1-6, -10 CGTAAT at 22-27) and the convergent RNA I promoter are the same as in `ColE1` ([PMID 2434459](https://pubmed.ncbi.nlm.nih.gov/2434459/)).
- **The two changes, 393-394:** inside RNA II, downstream of RNA I and its promoter. A form carried by so many deposits over four decades replicates normally, so the change is benign: meeting these two bases in a vector is expected.
- **Replication start, 590-592:** DNA synthesis starts at one of three consecutive nucleotides (dA, dA, dC) at the end of a run of five A residues ([PMID 325558](https://pubmed.ncbi.nlm.nih.gov/325558/)).
- **DnaA box, 676-684 (bottom strand), and pas (L strand), 708-771:** as in `ColE1`, where their roles in vitro and their dispensability for copy number in vivo are described ([PMID 6279609](https://pubmed.ncbi.nlm.nih.gov/6279609/), [PMID 1708087](https://pubmed.ncbi.nlm.nih.gov/1708087/)).

## Boundaries
The part is X03174 bases 3772-4542 on the minus strand (identical in X01803, 970-1740), the span of pBR322 2352-3122: from the RNA II promoter -35 to the far end of the lagging-strand primosome assembly site, as `ColE1`. Its first 589 bp, to the base before the replication start, are [`ColE1 (vector form, 589 bp)`](ColE1_AT_589.md). Vector-form copies cut short past the replication start are about half as frequent as whole ones and end at varied positions.

## Use
High-copy propagation in *E. coli*, interchangeably with `ColE1`. It is a part of its own so the two-base difference is named and expected rather than flagged.

## References
- [PMID 6156450](https://pubmed.ncbi.nlm.nih.gov/6156450/) — Itoh & Tomizawa 1980, RNA primer formation by RNase H (RNA II mechanism).
- [PMID 325558](https://pubmed.ncbi.nlm.nih.gov/325558/) — Tomizawa et al. 1977, the replication start site (dA, dA or dC after a run of five A residues).
- [PMID 6165011](https://pubmed.ncbi.nlm.nih.gov/6165011/) — Tomizawa et al. 1981, RNA I antisense inhibition of primer formation.
- [PMID 2434459](https://pubmed.ncbi.nlm.nih.gov/2434459/) — Lin-Chao & Bremer 1987, relative activities of the RNA I and RNA II promoters.
- [PMID 6279609](https://pubmed.ncbi.nlm.nih.gov/6279609/) — Marians et al. 1982, the maximal limits of the pBR322 factor Y effector sites.
- [PMID 1708087](https://pubmed.ncbi.nlm.nih.gov/1708087/) — Chiang et al. 1991, deleting the DnaA site and pas does not change pBR322 copy number in vivo.
