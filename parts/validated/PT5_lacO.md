PT5/lacO is a bacteriophage T5 promoter with two lac operators, one in the -35/-10 spacer and one just after the -10. LacI represses it and IPTG induces it.

## Origin
Phage T5 has promoters that *E. coli* RNA polymerase uses very efficiently ([PMID 3900050](https://pubmed.ncbi.nlm.nih.gov/3900050/)), and Bujard and colleagues built an expression system on one ([PMID 2828874](https://pubmed.ncbi.nlm.nih.gov/2828874/)). The sequence here is from the cloning vector pQE30NST (GenBank AF074376), used for IPTG-inducible expression of His6-tagged proteins ([PMID 9776767](https://pubmed.ncbi.nlm.nih.gov/9776767/)).

## Properties
- **-35** `TTGCTT` (bases 19-24) and **-10** `TATAAT` (bases 42-47), 17 bp apart. The -10 is the sigma-70 consensus; the -35 is not. In a study of eleven efficient T5 promoters, none had both consensus hexamers ([PMID 3900050](https://pubmed.ncbi.nlm.nih.gov/3900050/)).
- **Upstream operator** (bases 22-42): the lac operator O1 with its first two bases changed. It fills the spacer and overlaps the last three bases of the -35 and the first base of the -10.
- **Downstream operator** (bases 54-74): the complete O1, starting 6 bp after the -10.

The position of a lac operator within a promoter matters: in one study it changed repression by up to 70-fold ([PMID 3057497](https://pubmed.ncbi.nlm.nih.gov/3057497/)).

## Use
IPTG-inducible expression in *E. coli*. It needs a source of LacI, from the host or a plasmid. *E. coli* RNA polymerase transcribes it, so no T7 RNA polymerase is needed. Add a ribosome-binding site downstream.

## References
- [PMID 3900050](https://pubmed.ncbi.nlm.nih.gov/3900050/) — Gentz & Bujard 1985, *J Bacteriol*. Highly efficient promoters from bacteriophage T5.
- [PMID 2828874](https://pubmed.ncbi.nlm.nih.gov/2828874/) — Bujard et al. 1987, *Methods Enzymol*. A T5 promoter-based transcription-translation system.
- [PMID 9776767](https://pubmed.ncbi.nlm.nih.gov/9776767/) — Büssow et al. 1998, *Nucleic Acids Res*. Protein expression from an arrayed cDNA library; the vector.
- [PMID 3057497](https://pubmed.ncbi.nlm.nih.gov/3057497/) — Lanzer & Bujard 1988, *PNAS*. Promoters largely determine the efficiency of repressor action.
