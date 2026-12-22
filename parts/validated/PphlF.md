# PphlF — PhlF-repressible promoter

A synthetic promoter that the TetR-family repressor **PhlF** switches off. The inducer is **2,4-diacetylphloroglucinol (DAPG)**.

## Origin

Stanton et al. (2014) built a library of 73 TetR-family repressors and synthetic promoters for a subset of them. For each promoter they placed an operator in the strong constitutive promoter J23119, at various positions around the −35 and −10; the PhlF operator was one already known from earlier work ([PMID 24316737](https://pubmed.ncbi.nlm.nih.gov/24316737/)). That operator, *phO*, comes from the *phlA* promoter of *Pseudomonas fluorescens* F113 ([PMID 12003942](https://pubmed.ncbi.nlm.nih.gov/12003942/)). The sequence here is from the synthetic plasmid ptevF-PhlF (GenBank KX353595).

## Properties

- **−35** `TTGACA` (bases 1-6) and **−10** `TATCGT` (bases 24-29), 17 bp apart.
- **phO** (bases 6-29): 24 bp, two 8-base inverted repeats (`ATGATACG`, `CGTATCGT`) around 8 bases. It covers the last base of the −35, the whole spacer and the whole −10.
- **Repression:** a circuit in which Ptac drives PhlF gave an 85-fold range at PphlF in *E. coli* ([PMID 27298256](https://pubmed.ncbi.nlm.nih.gov/27298256/)).
- **Induction:** DAPG destabilises the complex of PhlF with phO, while salicylate stabilises it ([PMID 12003942](https://pubmed.ncbi.nlm.nih.gov/12003942/)).

## Use

Express PhlF to turn the promoter off; add DAPG to relieve the repression. PhlF belongs to a set of repressors chosen because they have little effect on each other's promoters, so PphlF can be combined with them in one circuit ([PMID 24316737](https://pubmed.ncbi.nlm.nih.gov/24316737/)).

## References

- [PMID 12003942](https://pubmed.ncbi.nlm.nih.gov/12003942/) — Abbas A, Morrissey JP, Marquez PC, Sheehan MM, Delany IR, O'Gara F. *Characterization of interactions between the transcriptional repressor PhlF and its binding site at the phlA promoter in Pseudomonas fluorescens F113.* J Bacteriol. 2002;184(11):3008–3016.
- [PMID 24316737](https://pubmed.ncbi.nlm.nih.gov/24316737/) — Stanton BC, Nielsen AA, Tamsir A, Clancy K, Peterson T, Voigt CA. *Genomic mining of prokaryotic repressors for orthogonal logic gates.* Nat Chem Biol. 2014;10(2):99–105.
- [PMID 27298256](https://pubmed.ncbi.nlm.nih.gov/27298256/) — Fernandez-Rodriguez J, Voigt CA. *Post-translational control of genetic circuits using Potyvirus proteases.* Nucleic Acids Res. 2016;44(13):6493–6502.
