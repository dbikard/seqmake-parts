# thrombin site

LVPRGS (Leu-Val-Pro-Arg-Gly-Ser) is a six-residue site cut by the protease thrombin after the arginine. It is used to separate a protein from its fusion tag.

## Origin
The sequence comes from bovine factor XIII, a clotting protein that thrombin cuts when it activates it ([PMID 12963335](https://pubmed.ncbi.nlm.nih.gov/12963335/)). LVPRGS is the thrombin site of the GST fusion vector pGEX-2T, where it is encoded by `CTGGTTCCGCGTGGATCC` (bases 918-935 of [U13850](https://www.ncbi.nlm.nih.gov/nuccore/U13850)). The codons for Gly-Ser hold the BamHI site (`GGATCC`) of the vector. Smith and Johnson described GST fusion vectors in 1988, with thrombin or factor Xa sites to remove the GST ([PMID 3047011](https://pubmed.ncbi.nlm.nih.gov/3047011/)).

## Properties
- **What stays behind:** thrombin cuts between Arg and Gly, so Gly-Ser stays at the start of the released protein.
- **Preferred sequence:** by phage display, human thrombin prefers Pro before the Arg; Ser, Ala, Gly or Thr just after it; then a residue that is not acidic; then Arg ([PMID 22384068](https://pubmed.ncbi.nlm.nih.gov/22384068/)). LVPRGS fits the first three; the residue placed after the site takes the last position.
- **Unwanted cuts:** proteolysis can frequently occur at other sites in the protein of interest, so the product should be characterised after cleavage ([PMID 12963335](https://pubmed.ncbi.nlm.nih.gov/12963335/)).
- **N-terminal cysteine:** changing LVPRG to LVPRC lets thrombin release a protein that starts with Cys, for use in expressed protein ligation ([PMID 18331839](https://pubmed.ncbi.nlm.nih.gov/18331839/)).

## Use
Place the site between the tag and the protein of interest, and treat the purified fusion with thrombin. A glycine-rich linker next to the site, on either side, improved the cleavage of several GST fusions ([PMID 1519755](https://pubmed.ncbi.nlm.nih.gov/1519755/)). Thrombin has disulfide bonds and is sensitive to reducing agents ([PMID 21871965](https://pubmed.ncbi.nlm.nih.gov/21871965/)).

## References
- [PMID 1519755](https://pubmed.ncbi.nlm.nih.gov/1519755/) — Hakes & Dixon 1992, *Anal Biochem*. pGEX-KT and pGEX-KN.
- [PMID 3047011](https://pubmed.ncbi.nlm.nih.gov/3047011/) — Smith & Johnson 1988, *Gene*. GST fusion vectors.
- [PMID 12963335](https://pubmed.ncbi.nlm.nih.gov/12963335/) — Jenny et al. 2003, *Protein Expr Purif*. Review of thrombin and factor Xa cleavage.
- [PMID 18331839](https://pubmed.ncbi.nlm.nih.gov/18331839/) — Liu et al. 2008, *FEBS Lett*. N-terminal cysteine by thrombin cleavage.
- [PMID 21871965](https://pubmed.ncbi.nlm.nih.gov/21871965/) — Waugh 2011, *Protein Expr Purif*. Review of proteases for tag removal.
- [PMID 22384068](https://pubmed.ncbi.nlm.nih.gov/22384068/) — Gallwitz et al. 2012, *PLoS One*. Extended cleavage specificity of thrombin.
