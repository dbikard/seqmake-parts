# ColE1 (vector form)

The common **cloning-vector form** of the ColE1/pMB1 origin: identical to the canonical
771 bp [`ColE1`](ColE1.md) origin except for a benign 2-bp difference (positions 393–394) in the
RNA I / RNA II control region. Many older cloning vectors carry this version, so it is
documented in its own right rather than treated as an error in the canonical sequence.

## Origin

ColE1/pMB1-family origins set plasmid copy number through a pair of convergent transcripts
— the RNA II pre-primer and the antisense RNA I (see the [`ColE1`](ColE1.md) part for the
canonical sequence and the control mechanism). The `AT` form here differs from the
canonical pBR322 (GenBank J01749, 1981) / pUC18 (L08752, 1985) origin by 2 bp at
positions 393–394. A date-bracketed search of deposited sequences finds this exact 771 bp form
in **N_LONG vectors deposited from 1985 to 1992**, the oldest being the cloning vector
**pEX2** (X03174, 1986).

## Properties

- **Relationship to canonical:** a 2-bp difference from the canonical ColE1 origin, within
  the RNA I/RNA II control region; the DnaA box and the lagging-strand primosome assembly
  site past the replication start are the same as in `ColE1`.
- **Benign:** its ubiquity across decades of widely-used cloning vectors shows the
  difference does not impair replication — encountering these two positions in a vector is
  expected, not a cause for concern.
- **Copy number:** high, like the canonical origin (set by the RNA I/RNA II antisense
  system); lowered by the separate [`rop`](rop.md) protein when present.

## Boundaries

Like `ColE1`, the part runs from the RNA II promoter -35, through the DNA replication start
(590–592) and a DnaA box, to the end of the lagging-strand primosome assembly site: X03174
complement(3772..4542), the span of pBR322 2352-3122. From 2026-11 to 2026-12-03 it was only the
first 589 bp, ending at the replication start. The deposits that carry the 2-bp difference
carry the whole 771 bp: N_LONG perfect full-length deposits of the 771 bp form from 1985–1992,
against N_SHORT of its first 589 bp. So, unlike `ColE1`, it has no separate 589 bp form. It was
not seen among 188 ColE1-type origins in 200 random Addgene plasmids, which carry the canonical
or the pUC form.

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
