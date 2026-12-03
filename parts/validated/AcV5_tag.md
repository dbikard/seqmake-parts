# AcV5 tag

A 9-residue epitope tag (SWKDASGWS) recognised by the AcV5 monoclonal antibody, used to detect and immunoprecipitate tagged proteins, notably in plants.

## Origin

AcV5 is one of a panel of mouse monoclonal antibodies raised against the structural proteins of Autographa californica nucleopolyhedrovirus (AcMNPV) ([PMID 6340331](https://pubmed.ncbi.nlm.nih.gov/6340331/)); it recognises GP64, the envelope glycoprotein of the budded virus, and cross-reacts with the GP64 of Orgyia pseudotsugata MNPV ([PMID 2658304](https://pubmed.ncbi.nlm.nih.gov/2658304/)). The tag sequence SWKDASGWS is identical to residues 432-440 of AcMNPV GP64 ([UniProt P17501](https://www.uniprot.org/uniprotkb/P17501/)). The antibody was introduced as an epitope-tag reagent for recombinant proteins in plants by Lawrence et al. ([PMID 14513553](https://pubmed.ncbi.nlm.nih.gov/14513553/)); the definition of the epitope in that paper's full text is not yet checked here (requested in `sourcing/REQUESTS.md`).

## Properties

- **Length:** 9 aa (27 bp coding).
- **Detection:** less than 250 pg of AcV5-tagged EGFP gives a strong Western blot signal, with no cross-reacting proteins in extracts of a broad range of crop plants ([PMID 14513553](https://pubmed.ncbi.nlm.nih.gov/14513553/)).
- **Fusion tolerance:** EGFP and the Bacillus thuringiensis toxin Cry3A remain functional with the tag at their C-terminus ([PMID 14513553](https://pubmed.ncbi.nlm.nih.gov/14513553/)).
- **Background:** the antibody shows relatively little cross-reaction with endogenous proteins in monocots and dicots ([PMID 16441352](https://pubmed.ncbi.nlm.nih.gov/16441352/)).

## Use

- **Plant expression vectors:** the pEarleyGate Gateway binary vectors fuse the AcV5 tag (alongside FLAG, HA and c-Myc) to target proteins for affinity capture, immunolocalisation and immunoprecipitation ([PMID 16441352](https://pubmed.ncbi.nlm.nih.gov/16441352/)).
- **N-terminal tagging in plant studies:** for example on RIN4 derivatives detected with anti-AcV5 ([PMID 42413037](https://pubmed.ncbi.nlm.nih.gov/42413037/)).
- **Nuclease constructs:** Addgene plasmid 38143, a TALEN destination vector, carries an SV40 NLS followed by the AcV5 tag at the N-terminus of its open reading frame.

## References

- [PMID 6340331](https://pubmed.ncbi.nlm.nih.gov/6340331/) | [doi:10.1016/0042-6822(83)90214-3](https://doi.org/10.1016/0042-6822(83)90214-3) — Hohmann & Faulkner, *Virology* 1983. Monoclonal antibodies to baculovirus structural proteins.
- [PMID 2658304](https://pubmed.ncbi.nlm.nih.gov/2658304/) | [doi:10.1016/0042-6822(89)90445-5](https://doi.org/10.1016/0042-6822(89)90445-5) — Blissard & Rohrmann, *Virology* 1989. AcV5 as an anti-GP64 antibody.
- [PMID 14513553](https://pubmed.ncbi.nlm.nih.gov/14513553/) | [doi:10.2144/03353st01](https://doi.org/10.2144/03353st01) — Lawrence et al., *BioTechniques* 2003. AcV5 as an epitope-tag antibody for plants.
- [PMID 16441352](https://pubmed.ncbi.nlm.nih.gov/16441352/) | [doi:10.1111/j.1365-313X.2005.02617.x](https://doi.org/10.1111/j.1365-313X.2005.02617.x) — Earley et al., *Plant J* 2006. pEarleyGate vectors with AcV5 and other tags.
- [PMID 42413037](https://pubmed.ncbi.nlm.nih.gov/42413037/) | [doi:10.1093/plcell/koag204](https://doi.org/10.1093/plcell/koag204) — Afzal et al., *Plant Cell* 2026. Uses the tag, written SWKDASGWS.
