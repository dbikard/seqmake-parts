**PlacUV5**: the 30 bp core of the lacUV5 promoter, from the -35 to the -10. UV5 is a mutant form of the *E. coli lac* promoter that does not need CAP or cAMP.

## Origin
The UV5 mutation allows transcription of the *lac* operon in the absence of catabolite activator protein and cAMP ([PMID 4587256](https://pubmed.ncbi.nlm.nih.gov/4587256/)). The GenBank record of the *lac* operon (J01636) lists the change in this region: GT in the wild type is AA in UV5.

## Properties
- **-35** `TTTACA` (bases 1-6): the wild-type *lac* hexamer, one base away from the sigma-70 consensus TTGACA.
- **-10** `TATAAT` (bases 25-30): the sigma-70 consensus. The wild-type *lac* -10 is `TATGTT`; the two changed bases are at -9 and -8, and they are the only differences from `Plac` in these 30 bp.
- **Spacer:** 18 bp.
- UV5 is also described as independent of cAMP and its receptor protein CRP ([PMID 1660071](https://pubmed.ncbi.nlm.nih.gov/1660071/)).

## Use
The part stops at the -10. It holds neither the transcription start nor the *lac* operator, so LacI does not repress it on its own. For IPTG-inducible expression, add the *lac* operator downstream and supply LacI. In the natural arrangement the lacUV5 transcript starts within the operator ([PMID 4587256](https://pubmed.ncbi.nlm.nih.gov/4587256/)).

The *tac* promoter combines the -10 region of lacUV5 with the -35 region of the *trp* promoter, and was at least five times more efficient than lacUV5 ([PMID 6363212](https://pubmed.ncbi.nlm.nih.gov/6363212/)).

## References
- [PMID 4587256](https://pubmed.ncbi.nlm.nih.gov/4587256/) — Maizels NM 1973, *PNAS*. The nucleotide sequence of the lactose messenger ribonucleic acid transcribed from the UV5 promoter mutant of Escherichia coli.
- [PMID 1660071](https://pubmed.ncbi.nlm.nih.gov/1660071/) — Rockwell & Gottesman 1991, *J Mol Biol*. An Escherichia coli rpoB mutation that inhibits transcription of catabolite-sensitive operons.
- [PMID 6363212](https://pubmed.ncbi.nlm.nih.gov/6363212/) — Amann, Brosius & Ptashne 1983, *Gene*. Vectors bearing a hybrid trp-lac promoter useful for regulated expression of cloned genes in Escherichia coli.
