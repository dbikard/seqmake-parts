# T7lac

T7lac is a T7 promoter followed by a lac operator: T7 RNA polymerase transcribes from it, and the lac repressor (LacI) strongly represses it until an inducer is added.

## Origin

In 1989 Giordano and colleagues showed that, in vitro, a lac operator centred between +14 and +27 lets the lac repressor block transcription from T7 and T3 promoters efficiently ([PMID 2693210](https://pubmed.ncbi.nlm.nih.gov/2693210/)). Dubendorff & Studier placed a lac operator at different positions relative to a T7 promoter. With the operator centred 15 bp downstream of the RNA start, LacI strongly repressed transcription, and they named this combination T7lac. They used it in the pET-10 and pET-11 vector series (PMID 1902522). This 62 bp part starts at the G of a BglII site (AGATCT) and has 19 bp of vector sequence before the promoter.

## Properties

- T7 promoter: TAATACGACTCACTATAG, ending at the +1 G. T7 RNA polymerase must start with a purine and strongly prefers GTP to ATP (PMID 10956032). Here the transcript starts with GGGG.
- lac operator: AATTGTGAGCGGATAACAATT (21 bp), within the 24 bp operator sequence determined by Gilbert & Maxam (PMID 4587255). Its centre is at +15.
- Without repressor, or with repressor plus inducer, T7 RNA polymerase initiates very actively from T7lac (PMID 1902522).

## Use

T7lac is used in strains with an inducible T7 RNA polymerase gene, such as BL21(DE3). The pET-10 and pET-11 vectors carry *lacI*, which supplies enough repressor for the promoter copies on the plasmid and for the chromosomal polymerase gene. Basal expression is very low and induced expression stays high, so genes very toxic to *E. coli* can be maintained and expressed. T7 lysozyme lowers basal expression further (PMID 1902522).

## References

- [PMID 1902522](https://pubmed.ncbi.nlm.nih.gov/1902522/) · [doi:10.1016/0022-2836(91)90856-2](https://doi.org/10.1016/0022-2836(91)90856-2) — Dubendorff & Studier 1991, *J Mol Biol*. The T7lac promoter.
- [PMID 2693210](https://pubmed.ncbi.nlm.nih.gov/2693210/) — Giordano et al. 1989, *Gene*. lac operators behind T7 promoters.
- [PMID 10956032](https://pubmed.ncbi.nlm.nih.gov/10956032/) · [doi:10.1021/bi000365w](https://doi.org/10.1021/bi000365w) — Imburgio et al. 2000, *Biochemistry*. T7 promoter variants and start site selection.
- [PMID 4587255](https://pubmed.ncbi.nlm.nih.gov/4587255/) · [doi:10.1073/pnas.70.12.3581](https://doi.org/10.1073/pnas.70.12.3581) — Gilbert & Maxam 1973, *PNAS*. Sequence of the lac operator.
