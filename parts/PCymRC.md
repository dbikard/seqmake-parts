# PCymRC

CymR-repressible synthetic promoter with two cumate operators (CuO), one overlapping the −35 and one just after the +1. CymR represses it; p-cumate relieves the repression.

## Origin

CymR is the repressor of the *cym* and *cmt* operons of *Pseudomonas putida* F1, which encode the breakdown of p-cymene and p-cumate. p-Cumate induces these operons; p-cymene does not ([PMID 9150211](https://pubmed.ncbi.nlm.nih.gov/9150211/)). PCymRC is the promoter of the cumate sensor in the *Escherichia coli* "Marionette" set of 12 small-molecule sensors ([PMID 30478458](https://pubmed.ncbi.nlm.nih.gov/30478458/), [PMID 42262082](https://pubmed.ncbi.nlm.nih.gov/42262082/)). Its sequence is that of plasmid pAJM.657 (GenBank MH101728).

## Properties

- **−35** `TTGTAT` and **−10** `TATAAT`, 17 bp apart; the −10 matches the sigma-70 consensus.
- **Operators:** two identical 26-bp copies of CuO. The first covers four bases of the −35; the second starts one base after the +1 annotated in MH101728.
- **Induction:** the 12 sensors of the set are reported to give more than 100-fold induction ([PMID 30478458](https://pubmed.ncbi.nlm.nih.gov/30478458/)).
- **Hosts:** *E. coli* ([PMID 30478458](https://pubmed.ncbi.nlm.nih.gov/30478458/)) and *Burkholderia cenocepacia* ([PMID 42262082](https://pubmed.ncbi.nlm.nih.gov/42262082/)).

## Use

Supply CymR and induce with p-cumate. The choice of repressor matters: in *B. cenocepacia* and *E. coli*, the evolved CymR-AM gave higher basal expression with PCymRC than a version of it with two residues changed back to those of CymR ([PMID 42262082](https://pubmed.ncbi.nlm.nih.gov/42262082/)).

## References

- [PMID 30478458](https://pubmed.ncbi.nlm.nih.gov/30478458/) — Meyer AJ, Segall-Shapiro TH, Glassey E, Zhang J, Voigt CA. *Escherichia coli "Marionette" strains with 12 highly optimized small-molecule sensors.* Nat Chem Biol 2019;15(2):196–204.
- [PMID 9150211](https://pubmed.ncbi.nlm.nih.gov/9150211/) — Eaton RW. *p-Cymene catabolic pathway in Pseudomonas putida F1: cloning and characterization of DNA encoding conversion of p-cymene to p-cumate.* J Bacteriol 1997;179(10):3171–3180.
- [PMID 42262082](https://pubmed.ncbi.nlm.nih.gov/42262082/) — Tahir H, Karlic KI, Mwiti G, Scott NE. *Optimized cumate toolkit for tunable protein expression during in vitro and in vivo studies of Burkholderia cenocepacia.* Appl Environ Microbiol 2026;92(7):e0053226.
