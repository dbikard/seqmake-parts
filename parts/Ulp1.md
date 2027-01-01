# Ulp1

The catalytic domain of the yeast SUMO protease Ulp1 (residues 403-621). It cuts directly after SUMO, and is used to remove N-terminal SUMO tags without leaving extra residues.

## Origin
In *Saccharomyces cerevisiae*, Ulp1 processes the SUMO precursor to its mature form and removes SUMO from modified proteins ([PMID 10882122](https://pubmed.ncbi.nlm.nih.gov/10882122/)). This part is residues 403-621 of the 621-residue protein ([UniProt Q02724](https://www.uniprot.org/uniprotkb/Q02724/)), the fragment in the crystal structure with the yeast SUMO, Smt3 ([PDB 1EUV](https://www.rcsb.org/structure/1EUV)). The N-terminal part of Ulp1, absent here, holds the signals that place it at the nuclear envelope ([PMID 12654900](https://pubmed.ncbi.nlm.nih.gov/12654900/)).

## Properties
- **Mechanism:** a cysteine protease with the catalytic triad Cys580, His514 and Asp531 ([PMID 36293045](https://pubmed.ncbi.nlm.nih.gov/36293045/)), which are residues 178, 112 and 129 of this part.
- **Recognition:** Ulp1 recognises the folded SUMO domain ([PMID 31586598](https://pubmed.ncbi.nlm.nih.gov/31586598/)). It cuts after the Gly-Gly at the end of SUMO ([PMID 36293045](https://pubmed.ncbi.nlm.nih.gov/36293045/)).
- **Next residue:** any amino acid except proline can follow the cut. Asp, Glu, Ile, Leu or Val there slows it up to five times ([PMID 15263846](https://pubmed.ncbi.nlm.nih.gov/15263846/)).
- **Conditions:** cuts between pH 6 and 10, best at pH 8-9, and from 4 to 37 °C. Salt slows it: 60 % of the substrate was cleaved in 0.5 M NaCl and 30 % in 1 M. It tolerates 2 M urea and 0.3 M imidazole, but not 3 M urea or 1 M guanidine ([PMID 15263846](https://pubmed.ncbi.nlm.nih.gov/15263846/)).
- **Smaller forms work:** residues 416-621 form an active enzyme ([PMID 31586598](https://pubmed.ncbi.nlm.nih.gov/31586598/)).

## Use
Add the purified enzyme to a protein fused behind SUMO. Because the soluble, active 403-621 fragment inhibits the growth of *E. coli*, residues 416-621 have been produced as inclusion bodies and refolded instead ([PMID 31586598](https://pubmed.ncbi.nlm.nih.gov/31586598/)). The limited solubility of wild-type Ulp1 led to redesigned variants up to 12 times more soluble ([PMID 29976752](https://pubmed.ncbi.nlm.nih.gov/29976752/)).

## References
- [PMID 10882122](https://pubmed.ncbi.nlm.nih.gov/10882122/) — Mossessova & Lima 2000, *Mol Cell*. Ulp1-Smt3 crystal structure.
- [PMID 12654900](https://pubmed.ncbi.nlm.nih.gov/12654900/) — Li & Hochstrasser 2003, *J Cell Biol*. Domains of Ulp1.
- [PMID 15263846](https://pubmed.ncbi.nlm.nih.gov/15263846/) — Malakhov et al. 2004, *J Struct Funct Genomics*. SUMO fusions and SUMO protease.
- [PMID 29976752](https://pubmed.ncbi.nlm.nih.gov/29976752/) — Lau et al. 2018, *J Biol Chem*. Engineered SUMO proteases.
- [PMID 31586598](https://pubmed.ncbi.nlm.nih.gov/31586598/) — Linova et al. 2020, *Protein Expr Purif*. Refolded Ulp1(416-621).
- [PMID 36293045](https://pubmed.ncbi.nlm.nih.gov/36293045/) — Zhang et al. 2022, *Int J Mol Sci*. Substrate specificity of Ulp1.
