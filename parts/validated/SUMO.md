# SUMO

This is yeast SUMO (Smt3, 98 residues), a small ubiquitin-like protein from *Saccharomyces cerevisiae*. Fused to the N-terminus of a protein, it can raise expression and solubility in *E. coli*, and the protease Ulp1 removes it without leaving extra residues.

## Origin

SUMO is encoded by the yeast gene *SMT3*, which is essential for viability (PMID 16084395). It is made as a 101-residue precursor. The protease Ulp1 processes the precursor to its mature form and also removes SUMO from modified proteins (PMID 10882122). This part is residues 1–98 of UniProt Q12306: it keeps the first methionine, ends at Gly97-Gly98 and lacks the last three residues (Ala-Thr-Tyr).

## Properties

- SUMO proteases recognize the folded structure of SUMO rather than a short sequence (PMID 16084395). The structure of Ulp1 bound to Smt3 is PDB 1EUV (1.6 Å; PMID 10882122).
- Ulp1 cut SUMO-GFP fusions efficiently with any amino acid except proline just after the cleavage site (PMID 15263846).
- Gly-Gly is not strictly required: Ulp1 also cut Smt3, with varying efficiency, when Ala, Ser or Cys replaced one of the glycines, but barely or not at all with Trp (PMID 36293045).
- With three test proteins in *E. coli*, SUMO and NusA gave the highest expression and solubility among six fusion tags, the others being MBP, GST, thioredoxin and ubiquitin. SUMO protease had a kcat about 25 times that of AcTEV protease, each on its own eGFP fusion (PMID 16322573).

## Use

SUMO is fused directly to the N-terminus of the target protein, so that cleavage leaves the target's own N-terminus (PMID 16084395). In a one-column protocol, a His6-Smt3 fusion is bound to nickel resin and cut there by a His-tagged Ulp1 fragment, which stays on the resin with the tag (PMID 18467498).

## References

- [PMID 10882122](https://pubmed.ncbi.nlm.nih.gov/10882122/) · [doi:10.1016/s1097-2765(00)80326-3](https://doi.org/10.1016/s1097-2765(00)80326-3) — Mossessova & Lima 2000, *Mol Cell*. Ulp1-Smt3 structure.
- [PMID 15263846](https://pubmed.ncbi.nlm.nih.gov/15263846/) · [doi:10.1023/B:JSFG.0000029237.70316.52](https://doi.org/10.1023/B:JSFG.0000029237.70316.52) — Malakhov et al. 2004, *J Struct Funct Genomics*. SUMO fusions in *E. coli*.
- [PMID 16084395](https://pubmed.ncbi.nlm.nih.gov/16084395/) · [doi:10.1016/j.pep.2005.03.016](https://doi.org/10.1016/j.pep.2005.03.016) — Butt et al. 2005, *Protein Expr Purif*. Review of SUMO fusions.
- [PMID 16322573](https://pubmed.ncbi.nlm.nih.gov/16322573/) · [doi:10.1110/ps.051812706](https://doi.org/10.1110/ps.051812706) — Marblestone et al. 2006, *Protein Sci*. Comparison of fusion tags.
- [PMID 18467498](https://pubmed.ncbi.nlm.nih.gov/18467498/) · [doi:10.1110/ps.035188.108](https://doi.org/10.1110/ps.035188.108) — Lee et al. 2008, *Protein Sci*. One-column purification.
- [PMID 36293045](https://pubmed.ncbi.nlm.nih.gov/36293045/) · [doi:10.3390/ijms232012188](https://doi.org/10.3390/ijms232012188) — Zhang et al. 2022, *Int J Mol Sci*. Ulp1 specificity.
