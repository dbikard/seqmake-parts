# FokI cleavage domain

The non-specific DNA-cleavage domain of the type IIS restriction endonuclease FokI (residues 384-579, 196 aa), the nuclease half of zinc-finger nucleases (ZFNs) and TAL effector nucleases (TALENs).

## Origin

FokI, from Planomicrobium okeanokoites (formerly Flavobacterium okeanokoites; [UniProt P14870](https://www.uniprot.org/uniprotkb/P14870/)), recognises GGATG and cuts at a fixed distance from it. Trypsin digestion in the presence of DNA splits it into an N-terminal recognition domain and a 25 kDa C-terminal fragment that cuts DNA without sequence specificity: the cleavage domain ([PMID 1584761](https://pubmed.ncbi.nlm.nih.gov/1584761/)). The crystal structure of FokI on DNA shows the cleavage domain held "piggyback" by the recognition domain, with a single catalytic centre ([PMID 9214510](https://pubmed.ncbi.nlm.nih.gov/9214510/)). This part is the C-terminal 196 aa, Q384 to F579 in UniProt numbering; papers that number FokI from the GenBank J04623 translation, which starts four codons upstream, call the same span 388-583 ([PMID 20699274](https://pubmed.ncbi.nlm.nih.gov/20699274/)). Pfam PF09254 (FokI cleavage domain) covers residues 388-577.

## Properties

- **Activity:** non-specific double-strand DNA cleavage, Mg2+-dependent, on methylated and unmethylated DNA ([PMID 1584761](https://pubmed.ncbi.nlm.nih.gov/1584761/)).
- **Dimerization:** one domain has one active site, so two domains must dimerize to cut both strands; dimer-interface substitutions (D483A/R487A) impair cleavage ([PMID 9724744](https://pubmed.ncbi.nlm.nih.gov/9724744/)).
- **Target geometry:** a nuclease pair binds two half-sites in tail-to-tail orientation separated by a spacer (5-7 bp for ZFNs), and the dimerized domains cut within the spacer ([PMID 20447404](https://pubmed.ncbi.nlm.nih.gov/20447404/)).
- **Engineered variants:** obligate-heterodimer pairs (E490K:I538K with Q486E:I499L; an Arg/Asp-swapped pair) cut only as heterodimers, with a >40-fold reduction in homodimer activity ([PMID 17603475](https://pubmed.ncbi.nlm.nih.gov/17603475/), [PMID 17603476](https://pubmed.ncbi.nlm.nih.gov/17603476/), [PMID 20447404](https://pubmed.ncbi.nlm.nih.gov/20447404/)); improved heterodimer interfaces raise activity further ([PMID 21131970](https://pubmed.ncbi.nlm.nih.gov/21131970/)). The hyperactive Sharkey form (S418P + K441E, GenBank HM130522) cleaves more than 15-fold more efficiently ([PMID 20447404](https://pubmed.ncbi.nlm.nih.gov/20447404/)). This part is the wild-type domain.

## Use

- **Zinc-finger nucleases:** zinc-finger proteins linked to the cleavage domain make site-specific nucleases ([PMID 8577732](https://pubmed.ncbi.nlm.nih.gov/8577732/)).
- **TALENs:** the 196 aa domain fused to TAL effector DNA-binding domains makes TAL nucleases that cut next to the TAL binding site ([PMID 20699274](https://pubmed.ncbi.nlm.nih.gov/20699274/)).
- **Example carrier:** Addgene plasmid 38143, a TALEN destination vector, encodes exactly residues 384-579.

## References

- [PMID 1584761](https://pubmed.ncbi.nlm.nih.gov/1584761/) | [doi:10.1073/pnas.89.10.4275](https://doi.org/10.1073/pnas.89.10.4275) — Li, Wu & Chandrasegaran, *PNAS* 1992. Recognition and cleavage domains of FokI.
- [PMID 8577732](https://pubmed.ncbi.nlm.nih.gov/8577732/) | [doi:10.1073/pnas.93.3.1156](https://doi.org/10.1073/pnas.93.3.1156) — Kim, Cha & Chandrasegaran, *PNAS* 1996. Zinc-finger fusions to the FokI cleavage domain.
- [PMID 9214510](https://pubmed.ncbi.nlm.nih.gov/9214510/) | [doi:10.1038/40446](https://doi.org/10.1038/40446) — Wah et al., *Nature* 1997. Structure of FokI bound to DNA.
- [PMID 9724744](https://pubmed.ncbi.nlm.nih.gov/9724744/) | [doi:10.1073/pnas.95.18.10570](https://doi.org/10.1073/pnas.95.18.10570) — Bitinaite et al., *PNAS* 1998. FokI dimerization is required for cleavage.
- [PMID 17603475](https://pubmed.ncbi.nlm.nih.gov/17603475/) | [doi:10.1038/nbt1319](https://doi.org/10.1038/nbt1319) — Miller et al., *Nat Biotechnol* 2007. Obligate-heterodimer ZFN architecture.
- [PMID 17603476](https://pubmed.ncbi.nlm.nih.gov/17603476/) | [doi:10.1038/nbt1317](https://doi.org/10.1038/nbt1317) — Szczepek et al., *Nat Biotechnol* 2007. Redesigned dimerization interface.
- [PMID 20447404](https://pubmed.ncbi.nlm.nih.gov/20447404/) | [doi:10.1016/j.jmb.2010.04.060](https://doi.org/10.1016/j.jmb.2010.04.060) — Guo, Gaj & Barbas, *J Mol Biol* 2010. The Sharkey variant.
- [PMID 20699274](https://pubmed.ncbi.nlm.nih.gov/20699274/) | [doi:10.1093/nar/gkq704](https://doi.org/10.1093/nar/gkq704) — Li et al., *Nucleic Acids Res* 2011. TAL nucleases with the 196 aa FokI domain.
- [PMID 21131970](https://pubmed.ncbi.nlm.nih.gov/21131970/) | [doi:10.1038/nmeth.1539](https://doi.org/10.1038/nmeth.1539) — Doyon et al., *Nat Methods* 2011. Improved obligate-heterodimer architectures.
