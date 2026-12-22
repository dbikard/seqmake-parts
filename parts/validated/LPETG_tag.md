# LPETG tag

LPETG is a recognition motif of sortase A from *Staphylococcus aureus*, one instance of the consensus LPXTG. It is used to attach molecules to a chosen site on a protein (sortagging).

## Origin
In Gram-positive bacteria, surface proteins are linked to the cell wall by a mechanism that involves cleavage of a conserved LPXTG motif ([PMID 10427003](https://pubmed.ncbi.nlm.nih.gov/10427003/)). LPETG is the motif of *S. aureus* protein A (UniProt P02976, residues 482-486), where it is the start of a 35-residue C-terminal segment.

## Properties
Sortase A cuts between the Thr and the Gly (LPET|G) and forms an acyl-enzyme intermediate through its active-site cysteine. The amino group of an N-terminal glycine then resolves the intermediate, which joins the two molecules ([PMID 23989673](https://pubmed.ncbi.nlm.nih.gov/23989673/)). Any amino acid can stand at X; Glu is often used because it is common in natural sortase A substrates ([PMID 23989673](https://pubmed.ncbi.nlm.nih.gov/23989673/)). Directed evolution gave sortase A variants with up to 140-fold higher LPETG-coupling activity than the wild type ([PMID 21697512](https://pubmed.ncbi.nlm.nih.gov/21697512/)), and others that recognise LAXTG or LPXSG instead ([PMID 25187567](https://pubmed.ncbi.nlm.nih.gov/25187567/)).

## Use
**Do not end the protein at this tag.** The Gly cannot be a free carboxylate: at least one more residue must follow it. A common layout is protein-LPETG-His6, in which the His6 is lost on reaction ([PMID 23989673](https://pubmed.ncbi.nlm.nih.gov/23989673/)). The motif should lie in a flexible, accessible region; a structured one is usually a poor substrate ([PMID 23989673](https://pubmed.ncbi.nlm.nih.gov/23989673/)). The partner can be a protein or peptide with an N-terminal glycine, including D-peptides and branched peptides, or a small molecule carrying glycine ([PMID 14995162](https://pubmed.ncbi.nlm.nih.gov/14995162/)).

## References
- Mazmanian et al. 1999, Science — [PMID 10427003](https://pubmed.ncbi.nlm.nih.gov/10427003/) · [doi:10.1126/science.285.5428.760](https://doi.org/10.1126/science.285.5428.760)
- Mao et al. 2004, JACS — [PMID 14995162](https://pubmed.ncbi.nlm.nih.gov/14995162/) · [doi:10.1021/ja039915e](https://doi.org/10.1021/ja039915e)
- Guimaraes et al. 2013, Nat Protoc — [PMID 23989673](https://pubmed.ncbi.nlm.nih.gov/23989673/) · [doi:10.1038/nprot.2013.101](https://doi.org/10.1038/nprot.2013.101)
- Chen et al. 2011, PNAS — [PMID 21697512](https://pubmed.ncbi.nlm.nih.gov/21697512/) · [doi:10.1073/pnas.1101046108](https://doi.org/10.1073/pnas.1101046108)
- Dorr et al. 2014, PNAS — [PMID 25187567](https://pubmed.ncbi.nlm.nih.gov/25187567/) · [doi:10.1073/pnas.1411179111](https://doi.org/10.1073/pnas.1411179111)
