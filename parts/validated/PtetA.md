The Tn10 tetA promoter (PtetA): 30 bp from its -35 to its -10, a sigma-70 promoter whose -35/-10 spacer holds the TetR operator O1, so that transcription of *tetA* is repressed by TetR and induced by tetracycline or anhydrotetracycline.

## Origin
The Tn10 tetracycline-resistance determinant carries two divergent, overlapping promoters between its genes, one for the *tetA* efflux gene and one for the *tetR* repressor. Bertrand et al. 1983 sequenced this regulatory region and located both promoters by S1 nuclease mapping of the 5' ends of *in vivo* tet RNA; the *tetA* and *tetR* start points lie 36 bp apart ([PMID 6311683](https://pubmed.ncbi.nlm.nih.gov/6311683/)). This part is the *tetA* promoter as that paper defines it, from its -35 to its -10: J01830 1546-1575. The whole control region, with the second operator and the *tetA* start, is the part `tetR/tetA promoters`, which contains this one.

A different promoter is common in cloning vectors: the staphylococcal Pxyl/tet promoter (for example in pRAB11) shares the first 23 bp of PtetA, the -35 and the operator, but carries the consensus -10 TATAAT where Tn10 reads TATTTT. That promoter is the part `Pxyl/tet`.

## Properties
- **-35** [0,6): `TTGACA`, identical to the sigma-70 consensus; bp 88-93 in Bertrand et al. 1983, Fig. 2. Point mutations at -35, -34, -32 and -31 reduce promoter activity drastically (Daniels & Bertrand 1985, [PMID 2995683](https://pubmed.ncbi.nlm.nih.gov/2995683/)).
- **tetO1** [5,24): `ACTCTATCATTGATAGAGT`, the 19 bp region of dyad symmetry at bp 93-111, the TetR operator O1, filling the spacer. Meier et al. 1988 showed that the two Tn10 operators regulate *tetA* and *tetR* differentially ([PMID 2835235](https://pubmed.ncbi.nlm.nih.gov/2835235/)).
- **-10** [24,30): `TATTTT`, the -10 that Bertrand et al. 1983 assign at bp 112-117, by homology to the consensus TATAAT and its distance from the mapped start; point mutations at its ends (-11 and -6) reduce activity drastically (Daniels & Bertrand 1985).
- The *tetA* transcript starts at bp 123 (J01830 1581), 6 bp after the -10 and outside this part.

## Use
Anhydrotetracycline induces *tetA* mRNA 270- to 430-fold, and under induction PtetA is 7 to 11 times more active than the two *tetR* promoters combined (Daniels & Bertrand 1985). A TetR-repressible, tetracycline/anhydrotetracycline-inducible promoter: TetR bound at O1 blocks transcription and the inducer releases it ([PMID 21261817](https://pubmed.ncbi.nlm.nih.gov/21261817/)). The part ends at the -10, so a transcription start region and a ribosome-binding site must be supplied downstream.

## References
- [PMID 6311683](https://pubmed.ncbi.nlm.nih.gov/6311683/) — Bertrand et al. 1983, *Gene*. Sequence of the Tn10 tet regulatory region; S1 mapping of the *tetA* and *tetR* starts; -35, -10 and operator positions.
- [PMID 2995683](https://pubmed.ncbi.nlm.nih.gov/2995683/) — Daniels & Bertrand 1985, *J Mol Biol*. tetA promoter-down point mutations; induction and relative strength of the tet promoters.
- [PMID 2835235](https://pubmed.ncbi.nlm.nih.gov/2835235/) — Meier et al. 1988, *EMBO J*. Differential regulation of *tetA* and *tetR* by the two operators.
- [PMID 9092630](https://pubmed.ncbi.nlm.nih.gov/9092630/) — Lutz & Bujard 1997, *Nucleic Acids Res*. TetR/tetO as a regulatory element in engineered promoters.
- [PMID 21261817](https://pubmed.ncbi.nlm.nih.gov/21261817/) — Bertram & Hillen 2008, *Microb Biotechnol*. Review of TetR-based regulation in bacteria.
