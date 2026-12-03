# ColE1 (vector form)

The common **cloning-vector form** of the ColE1/pMB1 origin: identical to the 589 bp
[`ColE1 (589 bp form)`](ColE1_589.md) except for a benign 2-bp difference (positions 393–394) in the
RNA I / RNA II control region. Many older cloning vectors carry this version, so it is
documented in its own right rather than treated as an error in the canonical sequence.

## Origin

ColE1/pMB1-family origins set plasmid copy number through a pair of convergent transcripts
— the RNA II pre-primer and the antisense RNA I (see the [`ColE1`](ColE1.md) part for the
canonical sequence and the control mechanism). The `AT` form here differs from the
canonical pBR322 (GenBank J01749, 1981) / pUC18 (L08752, 1985) origin by 2 bp at
positions 393–394. A date-bracketed search of deposited sequences finds this exact 589 bp form
in **142 vectors deposited from 1985 to 1996**, among them the cloning vector
**pEX2** (X03174, 1986).

## Properties

- **Relationship to canonical:** a 2-bp difference from the canonical 589 bp origin, within
  the RNA I/RNA II control region: inside RNA II, downstream of RNA I.
- **RNA II and RNA I:** as in `ColE1 (589 bp form)`, RNA II, the replication primer, runs on
  the top strand from its transcription start at 37 to the RNA-to-DNA transition at the
  part's 3' end, and the antisense RNA I on the bottom strand from 147 (5' end) to 41, within
  the 5' region of RNA II. Both sets of ends are the ones the ColE1 deposit J01566 annotates
  (RNA II start at its base 641; RNA I complement(645..751), 3' end ±1 bp), mapped by
  alignment; that RNA I is 107 nt, against about 108 nt in Tomizawa et al. (ref. 3) and
  about 110 in Morita & Oka (ref. 6).
- **Benign:** its ubiquity across decades of widely-used cloning vectors shows the
  difference does not impair replication — encountering these two positions in a vector is
  expected, not a cause for concern.
- **Copy number:** high, like the canonical origin (set by the RNA I/RNA II antisense
  system); lowered by the separate [`rop`](rop.md) protein when present.

## Boundaries

Like [`ColE1 (589 bp form)`](ColE1_589.md), the part runs from the RNA II promoter -35 to the base
before the DNA replication start: X03174 complement(3954..4542), the span of pBR322 2534-3122. The
DnaA box and lagging-strand primosome assembly site that [`ColE1`](ColE1.md) carries past the
replication start are not part of it. It was not seen among 188 ColE1-type origins in 200 random
Addgene plasmids, which carry the canonical or the pUC form.

## Use

Use interchangeably with the canonical `ColE1` origin for high-copy propagation in
*E. coli*. It is kept as a distinct part so the common 2-bp difference is explained and
expected rather than flagged.

## References

1. Itoh T, Tomizawa J. *Formation of an RNA primer for initiation of replication of ColE1
   DNA by ribonuclease H.* Proc Natl Acad Sci U S A 77(5):2450–2454 (1980).
   doi:10.1073/pnas.77.5.2450
2. Lin-Chao S, Bremer H. *Activities of the RNAI and RNAII promoters of plasmid pBR322.*
   J Bacteriol 169(3):1217–1222 (1987). doi:10.1128/jb.169.3.1217-1222.1987
3. Tomizawa J, Itoh T, Selzer G, Som T. *Inhibition of ColE1 RNA primer formation by a
   plasmid-specified small RNA.* Proc Natl Acad Sci U S A 78(3):1421–1425 (1981).
   doi:10.1073/pnas.78.3.1421
4. Marians KJ, Soeller W, Zipursky SL. *Maximal limits of the Escherichia coli replication
   factor Y effector site sequences in pBR322 DNA.* J Biol Chem 257(10):5656–5662 (1982).
   doi:10.1016/S0021-9258(19)83828-0
5. Tomizawa JI, Ohmori H, Bird RE. *Origin of replication of colicin E1 plasmid DNA.*
   Proc Natl Acad Sci U S A 74(5):1865–1869 (1977). doi:10.1073/pnas.74.5.1865
6. Morita M, Oka A. *The structure of a transcriptional unit on colicin E1 plasmid.*
   Eur J Biochem 97(2):435–443 (1979). doi:10.1111/j.1432-1033.1979.tb13131.x
