# birA

BirA, the 321-residue biotin ligase and biotin-operon repressor of *E. coli* K-12. It biotinylates AviTag, and the proximity-labelling enzymes BioID and TurboID are mutants of it.

## Origin

The *birA* gene encodes a biotin holoenzyme synthetase ([PMID 7024555](https://pubmed.ncbi.nlm.nih.gov/7024555/)). Its sequence predicts a 35.3 kDa protein of 321 residues that is both the ligase and the repressor of the biotin operon ([PMID 3899863](https://pubmed.ncbi.nlm.nih.gov/3899863/)).

## Properties

- **Reaction:** BirA combines biotin and ATP into biotinoyl-5'-AMP, holds it in the active site, then transfers the biotin to a lysine of the acceptor ([PMID 22412018](https://pubmed.ncbi.nlm.nih.gov/22412018/)). The natural acceptor is the BCCP subunit of acetyl-CoA carboxylase ([PMID 10211839](https://pubmed.ncbi.nlm.nih.gov/10211839/)).
- **Repression:** biotinoyl-5'-AMP is also the corepressor. It promotes BirA dimerization, and two molecules bind cooperatively to the 40-bp biotin operator ([PMID 10529178](https://pubmed.ncbi.nlm.nih.gov/10529178/)).
- **Structure:** an N-terminal helix-turn-helix domain, a central domain with the active site and a C-terminal beta-sheet domain ([PMID 1409631](https://pubmed.ncbi.nlm.nih.gov/1409631/)). The C-terminal domain is essential for catalysis ([PMID 11714929](https://pubmed.ncbi.nlm.nih.gov/11714929/)). Deleting the N-terminal domain abolishes operator binding and weakens binding of biotin 100-fold and of biotinoyl-5'-AMP 1000-fold ([PMID 8639659](https://pubmed.ncbi.nlm.nih.gov/8639659/)).

## Use

- **Site-specific biotinylation:** BirA biotinylates a 15-residue acceptor peptide on mammalian cell-surface proteins, and endogenous proteins are not modified ([PMID 18323822](https://pubmed.ncbi.nlm.nih.gov/18323822/)).
- **BioID:** the R118G mutant binds biotinoyl-5'-AMP about 100-fold less tightly and biotinylates nearby proteins promiscuously ([PMID 22412018](https://pubmed.ncbi.nlm.nih.gov/22412018/)).
- **TurboID and miniTurbo:** variants evolved by yeast display that label in 10 minutes. TurboID also works in flies and worms; miniTurbo lacks the N-terminal domain ([PMID 30125270](https://pubmed.ncbi.nlm.nih.gov/30125270/)).

## References

- [PMID 7024555](https://pubmed.ncbi.nlm.nih.gov/7024555/) | [doi:10.1016/0022-2836(81)90042-5](https://doi.org/10.1016/0022-2836(81)90042-5) — Barker & Campbell, *J Mol Biol* 1981. *birA* encodes the biotin ligase.
- [PMID 3899863](https://pubmed.ncbi.nlm.nih.gov/3899863/) | [doi:10.1016/0378-1119(85)90011-3](https://doi.org/10.1016/0378-1119(85)90011-3) — Howard, Shaw & Otsuka, *Gene* 1985. Sequence of *birA*.
- [PMID 1409631](https://pubmed.ncbi.nlm.nih.gov/1409631/) | [doi:10.1073/pnas.89.19.9257](https://doi.org/10.1073/pnas.89.19.9257) — Wilson et al., *Proc Natl Acad Sci USA* 1992. Crystal structure.
- [PMID 8639659](https://pubmed.ncbi.nlm.nih.gov/8639659/) | [doi:10.1021/bi952269e](https://doi.org/10.1021/bi952269e) — Xu & Beckett, *Biochemistry* 1996. Deletion of the N-terminal domain.
- [PMID 10211839](https://pubmed.ncbi.nlm.nih.gov/10211839/) | [doi:10.1110/ps.8.4.921](https://doi.org/10.1110/ps.8.4.921) — Beckett, Kovaleva & Schatz, *Protein Sci* 1999. BCCP and peptide substrates.
- [PMID 10529178](https://pubmed.ncbi.nlm.nih.gov/10529178/) | [doi:10.1021/bi991241q](https://doi.org/10.1021/bi991241q) — Eisenstein & Beckett, *Biochemistry* 1999. Dimerization and the corepressor.
- [PMID 11714929](https://pubmed.ncbi.nlm.nih.gov/11714929/) | [doi:10.1110/ps.22401](https://doi.org/10.1110/ps.22401) — Chapman-Smith et al., *Protein Sci* 2001. The C-terminal domain.
- [PMID 18323822](https://pubmed.ncbi.nlm.nih.gov/18323822/) | [doi:10.1038/nprot.2008.20](https://doi.org/10.1038/nprot.2008.20) — Howarth & Ting, *Nat Protoc* 2008. Labelling cell-surface proteins.
- [PMID 22412018](https://pubmed.ncbi.nlm.nih.gov/22412018/) | [doi:10.1083/jcb.201112098](https://doi.org/10.1083/jcb.201112098) — Roux et al., *J Cell Biol* 2012. BioID.
- [PMID 30125270](https://pubmed.ncbi.nlm.nih.gov/30125270/) | [doi:10.1038/nbt.4201](https://doi.org/10.1038/nbt.4201) — Branon et al., *Nat Biotechnol* 2018. TurboID and miniTurbo.
