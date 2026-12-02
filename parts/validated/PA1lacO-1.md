PA1lacO-1, also known as PA1/04/03, is the coliphage T7 A1 promoter carrying two lac operators: LacI-repressible and IPTG-inducible.

## Origin
Lutz & Bujard ([PMID 9092630](https://pubmed.ncbi.nlm.nih.gov/9092630/)) obtained PA1lacO-1 by total synthesis, together with PLlacO-1 and PLtetO-1. They describe the design as an earlier modification of PA1 by Lanzer & Bujard (unpublished): two lac operator sequences inserted at positions III and IV, the downstream region and the -35/-10 spacer. The positions follow Lanzer & Bujard's study of how operator placement within a promoter sets the efficiency of repression ([PMID 3057497](https://pubmed.ncbi.nlm.nih.gov/3057497/)). The sequence here is the deposited one, U66310 7..90 (pZE1PA1lacO-1 luc).

The same 84 bp also circulates as **PA1/04/03** (PA1-04/03), the name the Molin and Ramos labs gave it in Pseudomonas putida containment systems ([PMID 8285679](https://pubmed.ncbi.nlm.nih.gov/8285679/)). Mini-Tn7 delivery vectors that label it "PA1/04/03 promoter" (for example DQ493878) carry exactly these 84 bp. The digits name the two operator positions.

## Properties
- **-35 (20-26, TTGACT)** and **-10 (43-49, GATACT):** the T7 A1 promoter hexamers.
- **Spacer operator (23-44):** the lac operator O1 (catalog part `lacO`, 21 bp) with two outer bases changed, a2c and t21g, filling the -35/-10 spacer; its 17 bp core is intact.
- **Downstream operator (56-77):** the lac operator O1 itself (`lacO`), downstream of the -10.

LacI bound at the operators blocks transcription; IPTG releases it. The promoter stays strong when derepressed, which makes it a common choice for tunable, high-level expression in E. coli and, as PA1/04/03, for gfp tagging and conditional expression in Pseudomonas.

## Use
Use it with a LacI source (lacI or lacIq in the host or on the plasmid) and induce with IPTG. Supply an RBS as a separate downstream part. A copy holding only the 56 bp from the -35 to the downstream operator, with different flanks, occurs in some vectors (for example pSEVA2324): it is a truncated copy of this promoter, not a separate part.

## References
- [PMID 9092630](https://pubmed.ncbi.nlm.nih.gov/9092630/) - Lutz R, Bujard H. Independent and tight regulation of transcriptional units in Escherichia coli via the LacR/O, the TetR/O and AraC/I1-I2 regulatory elements. Nucleic Acids Res 1997;25(6):1203-10. (Defining paper; the deposited sequence.)
- [PMID 3057497](https://pubmed.ncbi.nlm.nih.gov/3057497/) - Lanzer M, Bujard H. Promoters largely determine the efficiency of repressor action. Proc Natl Acad Sci USA 1988;85(23):8973-7. (Operator position and the efficiency of repression.)
- [PMID 8285679](https://pubmed.ncbi.nlm.nih.gov/8285679/) - Jensen LB, Ramos JL, Kaneva Z, Molin S. A substrate-dependent biological containment system for Pseudomonas putida based on the Escherichia coli gef gene. Appl Environ Microbiol 1993;59(11):3713-7. (The PA1-04/03 name; LacI control.)
