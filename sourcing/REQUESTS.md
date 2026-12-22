# Source documents needed (human → agent handoff)

When the agent can't access a source it needs, it records the request here and
**stops** — see [`README.md`](README.md). A request is **removed once fulfilled**:
the permanent record is the part's `provenance.sequence_source` citation plus git
history, so this file only ever shows what is *currently* blocked.
`tools/check_requests.py` (run in CI and as a `pre-push` hook) enforces that —
resolved entries can't linger here.

Each active request gives: a link to the resource, **what it would unblock**, the
access barrier, and the **exact filename** to save it as in `sourcing/incoming/`
(gitignored). Use `- [ ]` for an open sub-task.

---

- [ ] **PMID 10882122 / doi:10.1016/s1097-2765(00)80326-3** — Ulp1-SUMO crystal structure and genetic analysis reveal conserved interactions and a regulatory element essential for cell growth in yeast — unblocks: mechanism — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10882122 --doi 10.1016/s1097-2765(00)80326-3`
- [ ] **PMID 15263846 / doi:10.1023/b:jsfg.0000029237.70316.52** — SUMO fusions and SUMO-specific protease for efficient expression and purification of proteins — unblocks: recognition_specificity; application — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 15263846 --doi 10.1023/b:jsfg.0000029237.70316.52`
- [ ] **PMID 29976752 / doi:10.1074/jbc.ra118.004146** — Discovery and engineering of enhanced SUMO protease enzymes — unblocks: sequence_variant — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 29976752 --doi 10.1074/jbc.ra118.004146`
- [ ] **PMID 31586598 / doi:10.1016/j.pep.2019.105507** — A novel approach for production of an active N-terminally truncated Ulp1 (SUMO protease 1) catalytic domain from Escherichia coli inclusion bodies — unblocks: caveat — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 31586598 --doi 10.1016/j.pep.2019.105507`
- [ ] **PMID 29500346 / doi:10.1038/s41467-018-03191-2** — A peptide tag-specific nanobody enables high-quality labeling for dSTORM imaging — unblocks: application_dstorm, sequence_variant — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 29500346 --doi 10.1038/s41467-018-03191-2`
- [ ] **PMID 25595278 / doi:10.1074/mcp.m114.044016** — Monitoring Interactions and Dynamics of Endogenous Beta-catenin With Intracellular Nanobodies in Living Cells — unblocks: post_translational — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 25595278 --doi 10.1074/mcp.m114.044016`
- [ ] **PMID 35780707 / doi:10.1016/j.chroma.2022.463274** — An engineered peptide tag-specific nanobody for immunoaffinity chromatography application enabling efficient product recovery at mild conditions — unblocks: sequence_variant_44d — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 35780707 --doi 10.1016/j.chroma.2022.463274`
- [ ] **PMID 30988307 / doi:10.1073/pnas.1901876116** — Spy&Go purification of SpyTag-proteins using pseudo-SpyCatcher to access an oligomerization toolbox — unblocks: affinity_matrix — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 30988307 --doi 10.1073/pnas.1901876116`
- [ ] **PMID 26159704 / doi:10.1016/j.jmb.2015.06.018** — A New Versatile Immobilization Tag Based on the Ultra High Affinity and Reversibility of the Calmodulin-Calmodulin Binding Peptide Interaction — unblocks: binding_affinity — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 26159704 --doi 10.1016/j.jmb.2015.06.018`
- [ ] **PMID 10504710 / doi:10.1038/13732** — A generic protein purification method for protein complex characterization and proteome exploration — unblocks: application,host_range — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10504710 --doi 10.1038/13732`
- [ ] **PMID 9750126 / doi:10.1006/abio.1998.2770** — unblocks: AviTag/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9750126 --doi 10.1006/abio.1998.2770`
- [ ] **PMID 14995162 / doi:10.1021/ja039915e** — unblocks: LPETG_tag/application — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 14995162 --doi 10.1021/ja039915e`
- [ ] **PMID 30125270 / doi:10.1038/nbt.4201** — unblocks: birA/sequence_variant_turboid — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 30125270 --doi 10.1038/nbt.4201`
- [ ] **PMID 6759660 / doi:10.1016/0022-2836(82)90276-5** — Plasmid R6K DNA replication. I. Complete nucleotide sequence of an autonomously replicating segment — unblocks: R6Kgamma_ori/boundaries — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6759660 --doi 10.1016/0022-2836(82)90276-5`
- [ ] **PMID 6279609 / doi:10.1016/s0021-9258(19)83828-0** — Maximal limits of the Escherichia coli replication factor Y effector site sequences in pBR322 DNA — unblocks: ColE1/boundaries (confirm the pBR322 numbering of the 2353-2416 pas limits) — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6279609 --doi 10.1016/s0021-9258(19)83828-0`
- [ ] **PMID 1660837 / doi:10.1016/0378-1119(91)90434-d** — Efficient selection for high-expression transfectants with a novel eukaryotic vector — unblocks: CAG_promoter/claim:composition — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1660837 --doi 10.1016/0378-1119(91)90434-d`
- [ ] **PMID 14513553 / doi:10.2144/03353st01** — Epitope tagging: a monoclonal antibody specific for recombinant fusion proteins in plants — unblocks: AcV5_tag/claim:origin_gp64 — barrier: 403
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 14513553 --doi 10.2144/03353st01`
- [ ] **PMID 21131970 / doi:10.1038/nmeth.1539** — Enhancing zinc-finger-nuclease activity with improved obligate heterodimeric architectures — unblocks: FokI_cleavage_domain/claim:improved_heterodimers — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 21131970 --doi 10.1038/nmeth.1539`
- [ ] **PMID 6295879 / doi:10.1016/0378-1119(82)90015-4** — The pUC plasmids, an M13mp7-derived system for insertion mutagenesis and sequencing with synthetic universal primers — unblocks: application — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6295879 --doi 10.1016/0378-1119(82)90015-4`
- [ ] **PMID 2985470 / doi:10.1016/0378-1119(85)90120-9** — Improved M13 phage cloning vectors and host strains: nucleotide sequences of the M13mp18 and pUC19 vectors — unblocks: conditions, origin — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2985470 --doi 10.1016/0378-1119(85)90120-9`
- [ ] **PMID 5339877 / doi:10.1016/0022-2836(67)90341-5** — Characterization by in vitro complementation of a peptide corresponding to an operator-proximal segment of the beta-galactosidase structural gene of Escherichia coli — unblocks: mechanism — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 5339877 --doi 10.1016/0022-2836(67)90341-5`
- [ ] **PMID 3943125 / doi:10.1016/0092-8674(86)90762-2** — Point mutations define a sequence flanking the AUG initiator codon that modulates translation by eukaryotic ribosomes — unblocks: strength, caveat_upstream_aug — barrier: paywall
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3943125 --doi 10.1016/0092-8674(86)90762-2`
- [ ] **PMID 7528374 / doi:10.1093/nar/22.23.4953** — Determination of the optimal aligned spacing between the Shine-Dalgarno sequence and the translation initiation codon of Escherichia coli mRNAs — unblocks: placement — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 7528374 --doi 10.1093/nar/22.23.4953`
- [ ] **PMID 3502707 / doi:10.1128/JVI.61.5.1639-1646.1987** — Evidence that the packaging signal of Moloney murine leukemia virus extends into the gag region — unblocks: MoMLV_gag_5_region/claim:boundary (which gag span the extended packaging signal needs) — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3502707 --doi 10.1128/JVI.61.5.1639-1646.1987`
- [ ] **PMID 7624312 / doi:10.1073/pnas.92.15.6733** — Effects of retroviral vector design on expression of human adenosine deaminase in murine bone marrow transplant recipients engrafted with genetically modified cells — unblocks: MoMLV_env_splice_acceptor_region/claim:mfg_vectors — barrier: not-in-pmc
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 7624312 --doi 10.1073/pnas.92.15.6733`
- [ ] **PMID 3806670 / doi:10.1016/0022-2836(86)90257-3** — unblocks: 186_attP/host_integration_locus — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3806670 --doi 10.1016/0022-2836(86)90257-3`
- [ ] **PMID 12963335 / doi:10.1016/s1046-5928(03)00168-2** — unblocks: FactorXa_site/context_dependence — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 12963335 --doi 10.1016/s1046-5928(03)00168-2`
- [ ] **PMID 9041642 / doi:10.1002/pro.5560060216** — unblocks: GST/oligomeric_state — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9041642 --doi 10.1002/pro.5560060216`
- [ ] **PMID 11076863 / doi:10.1101/gr.143000** — unblocks: Gateway_attB1/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11076863 --doi 10.1101/gr.143000`
- [ ] **PMID 15489335 / doi:10.1101/gr.2973604** — unblocks: Gateway_attB1_ORFeome/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 15489335 --doi 10.1101/gr.2973604`
- [ ] **PMID 11739900 / doi:10.1093/protein/14.10.803** — unblocks: Myc/epitope_core — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11739900 --doi 10.1093/protein/14.10.803`
- [ ] **PMID 21922055 / doi:10.4161/trns.2.3.15671** — unblocks: NusA/domain_architecture — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 21922055 --doi 10.4161/trns.2.3.15671`
- [ ] **PMID 383387** — unblocks: P2/regulation — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 383387`
- [ ] **PMID 30478458** — unblocks: PCymRC/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 30478458`
- [ ] **PMID 6312420 / doi:10.1093/nar/11.18.6341** — unblocks: P_element_5_end/cis_requirements — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6312420 --doi 10.1093/nar/11.18.6341`
- [ ] **PMID 1938901 / doi:10.1128/jb.173.21.6998-7003.1991** — unblocks: T7_tag/origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1938901 --doi 10.1128/jb.173.21.6998-7003.1991`
- [ ] **PMID 3409865 / doi:10.1002/j.1460-2075.1988.tb02942.x** — unblocks: TEV_site/recognition_specificity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3409865 --doi 10.1002/j.1460-2075.1988.tb02942.x`
- [ ] **PMID 7763371 / doi:10.1038/nbt0293-187** — unblocks: Trx_tag/solubility_partner — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 7763371 --doi 10.1038/nbt0293-187`
- [ ] **PMID 16672368 / doi:10.1073/pnas.0511108103** — unblocks: enterokinase_site/off_target_caveat — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 16672368 --doi 10.1073/pnas.0511108103`
- [ ] **PMID 8376344** — unblocks: pSC101_ori/copy_number — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8376344`
- [ ] **PMID 23042999 / doi:10.1128/jb.01353-12** — unblocks: phi80_attP/sequence_feature — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 23042999 --doi 10.1128/jb.01353-12`
- [ ] **PMID 2549372** — unblocks: GmR/function — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2549372`
- [ ] **PMID 2160953 / doi:10.1016/s0021-9258(19)38811-8** — unblocks: HRV3C_site/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2160953 --doi 10.1016/s0021-9258(19)38811-8`
- [ ] **PMID 2843437 / doi:10.1016/0378-1119(88)90004-2** — unblocks: MBP/affinity_purification — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2843437 --doi 10.1016/0378-1119(88)90004-2`
- [ ] **PMID 31992583 / doi:10.1126/scisignal.aax9730** — unblocks: Myc/context_dependence — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 31992583 --doi 10.1126/scisignal.aax9730`
- [ ] **PMID 9092630** — unblocks: PLtetO-1/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9092630`
- [ ] **PMID 1088926** — unblocks: Plac/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1088926`
- [ ] **PMID 4913210** — unblocks: PlacUV5/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 4913210`
- [ ] **PMID 21261817** — unblocks: PtetA/inducer — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 21261817`
- [ ] **PMID 8453373** — unblocks: S-tag/binding_affinity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8453373`
- [ ] **PMID 1107998** — unblocks: Shine-Dalgarno_sequence/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1107998`
- [ ] **PMID 2199796 / doi:10.1016/0076-6879(90)85008-c** — unblocks: T7_tag/expression_system_origin — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2199796 --doi 10.1016/0076-6879(90)85008-c`
- [ ] **PMID 8179197 / doi:10.1006/abio.1994.1060** — unblocks: TEV_site/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8179197 --doi 10.1006/abio.1994.1060`
- [ ] **PMID 6295884** — unblocks: kanR_Tn5/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6295884`
- [ ] **PMID 10607913 / doi:10.1016/s0378-1119(99)00434-5** — unblocks: repA101ts/temperature_sensitive_replication — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10607913 --doi 10.1016/s0378-1119(99)00434-5`
- [ ] **PMID 3011407 / doi:10.1002/j.1460-2075.1986.tb04229.x** — unblocks: 186_attP/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3011407 --doi 10.1002/j.1460-2075.1986.tb04229.x`
- [ ] **doi:10.1038/nbt1188-1321** — unblocks: 6xHis/purification_use — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --doi 10.1038/nbt1188-1321`
- [ ] **PMID 1318232 / doi:10.1016/0014-5793(92)80458-s** — unblocks: CBP_tag/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1318232 --doi 10.1016/0014-5793(92)80458-s`
- [ ] **PMID 11694294 / doi:10.1016/s0165-022x(01)00213-5** — unblocks: FLAG/antibody_recognition — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11694294 --doi 10.1016/s0165-022x(01)00213-5`
- [ ] **PMID 6204768 / doi:10.1016/0092-8674(84)90412-4** — unblocks: HA/epitope_origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6204768 --doi 10.1016/0092-8674(84)90412-4`
- [ ] **PMID 3714487** — unblocks: PuroR/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3714487`
- [ ] **PMID 6294468** — unblocks: RSF_ori/boundaries — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6294468`
- [ ] **PMID 24012791 / doi:10.1016/j.pep.2013.08.021** — unblocks: Strep_tag/sequence_variant — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 24012791 --doi 10.1016/j.pep.2013.08.021`
- [ ] **PMID 8840785 / doi:10.1128/mr.60.3.512-538.1996** — unblocks: T7_tag/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8840785 --doi 10.1128/mr.60.3.512-538.1996`
- [ ] **PMID 11036651 / doi:10.1016/s0076-6879(00)26063-1** — unblocks: Trx_tag/host_range — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11036651 --doi 10.1016/s0076-6879(00)26063-1`
- [ ] **PMID 1372038 / doi:10.1099/0022-1317-73-3-653** — unblocks: V5_tag/portable_tag — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1372038 --doi 10.1099/0022-1317-73-3-653`
- [ ] **PMID 2658218 / doi:10.1016/0968-0004(89)90133-3** — unblocks: enterokinase_site/specificity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2658218 --doi 10.1016/0968-0004(89)90133-3`
- [ ] **PMID 16200065 / doi:10.1038/ng1650** — unblocks: miR-30a_loop/shrnamir — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 16200065 --doi 10.1038/ng1650`
- [ ] **PMID 1718749 / doi:10.1111/j.1432-1033.1991.tb16326.x** — unblocks: rrnBT1/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1718749 --doi 10.1111/j.1432-1033.1991.tb16326.x`
- [ ] **PMID 12536251 / doi:10.1007/s00253-002-1158-6** — unblocks: 6xHis/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 12536251 --doi 10.1007/s00253-002-1158-6`
- [ ] **PMID 11849927 / doi:10.1016/s0956-5663(01)00292-5** — unblocks: E-tag/epitope_detection — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11849927 --doi 10.1016/s0956-5663(01)00292-5`
- [ ] **PMID 11036647 / doi:10.1016/s0076-6879(00)26059-x** — unblocks: GST/host_range — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11036647 --doi 10.1016/s0076-6879(00)26059-x`
- [ ] **PMID 10452611 / doi:10.1110/ps.8.8.1668** — unblocks: MBP/solubility_partner — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10452611 --doi 10.1110/ps.8.8.1668`
- [ ] **PMID 17406446 / doi:10.1038/nprot.2006.289** — unblocks: NusA/purification_design — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 17406446 --doi 10.1038/nprot.2006.289`
- [ ] **PMID 3069586** — unblocks: Ptrc/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3069586`
- [ ] **PMID 9591127 / doi:10.2144/98245st01** — unblocks: T7_tag/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9591127 --doi 10.2144/98245st01`
- [ ] **PMID 1902522** — unblocks: T7lac/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1902522`
- [ ] **PMID 18429194 / doi:10.1002/0471140864.ps0607s10** — unblocks: Trx_tag/tag_removal — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 18429194 --doi 10.1002/0471140864.ps0607s10`
- [ ] **PMID 2450783** — unblocks: ZeoR/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2450783`
- [ ] **PMID 2984205 / doi:10.1074/jbc.260.7.4468** — unblocks: phi80_attP/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2984205 --doi 10.1074/jbc.260.7.4468`
- [ ] **PMID 1719220 / doi:10.1016/0022-2836(91)90737-q** — unblocks: rrnBT1T2/tandem_unit — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1719220 --doi 10.1016/0022-2836(91)90737-q`
- [ ] **PMID 2658304 / doi:10.1016/0042-6822(89)90445-5** — unblocks: AcV5_tag/antibody_recognition — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2658304 --doi 10.1016/0042-6822(89)90445-5`
- [ ] **PMID 325558** — unblocks: ColE1_589/boundaries — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 325558`
- [ ] **PMID 38852931 / doi:10.1016/j.jmb.2024.168649** — unblocks: FLAG/minimal_epitope — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 38852931 --doi 10.1016/j.jmb.2024.168649`
- [ ] **PMID 24050148 / doi:10.1021/sb400021j** — unblocks: HK022_attP/orthogonality — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 24050148 --doi 10.1021/sb400021j`
- [ ] **PMID 31613083 / doi:10.1021/acschembio.9b00539** — unblocks: HRV3C_site/recognition_specificity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 31613083 --doi 10.1021/acschembio.9b00539`
- [ ] **PMID 33166527 / doi:10.1016/j.jbiotec.2020.11.005** — unblocks: HRV3C_site/low_temperature_activity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 33166527 --doi 10.1016/j.jbiotec.2020.11.005`
- [ ] **PMID 6263495 / doi:10.1016/0092-8674(81)90332-9** — unblocks: NusA/transcription_elongation_factor — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6263495 --doi 10.1016/0092-8674(81)90332-9`
- [ ] **PMID 8636976 / doi:10.1006/jmbi.1996.0061** — unblocks: Strep_tag/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8636976 --doi 10.1006/jmbi.1996.0061`
- [ ] **PMID 12074568 / doi:10.1016/s0006-291x(02)00574-0** — unblocks: TEV_site/sequence_variant — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 12074568 --doi 10.1016/s0006-291x(02)00574-0`
- [ ] **doi:10.1074/jbc.m207224200** — unblocks: TEV_site/structural_basis — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --doi 10.1074/jbc.m207224200`
- [ ] **PMID 6307828** — unblocks: TetA/function — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6307828`
- [ ] **PMID 2163525** — unblocks: ermAM/function — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2163525`
- [ ] **PMID 8980235 / doi:10.1016/s0092-8674(00)81824-3** — unblocks: lambda_attP/mechanism_ihf_bend — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 8980235 --doi 10.1016/s0092-8674(00)81824-3`
- [ ] **PMID 18295880 / doi:10.1016/j.plasmid.2008.01.004** — unblocks: rep_pSC101/copy_number_e93 — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 18295880 --doi 10.1016/j.plasmid.2008.01.004`
- [ ] **PMID 9672201 / doi:10.1016/s0022-1759(98)00008-8** — unblocks: E-tag/epitope_origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9672201 --doi 10.1016/s0022-1759(98)00008-8`
- [ ] **PMID 3047011 / doi:10.1016/0378-1119(88)90005-4** — unblocks: GST/affinity_purification — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3047011 --doi 10.1016/0378-1119(88)90005-4`
- [ ] **PMID 38521339 / doi:10.1016/j.ijbiomac.2024.131066** — unblocks: HRV3C_site/gp_scar — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 38521339 --doi 10.1016/j.ijbiomac.2024.131066`
- [ ] **PMID 18533659 / doi:10.1021/cb800025k** — unblocks: HaloTag/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 18533659 --doi 10.1021/cb800025k`
- [ ] **PMID 3681984 / doi:10.1016/0022-2836(87)90418-9** — unblocks: Kozak_sequence/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3681984 --doi 10.1016/0022-2836(87)90418-9`
- [ ] **PMID 6323249 / doi:10.1016/0378-1119(83)90040-9** — unblocks: MCS_pUC18_19/origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6323249 --doi 10.1016/0378-1119(83)90040-9`
- [ ] **PMID 2828874** — unblocks: PT5_lacO/regulation — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2828874`
- [ ] **PMID 6269053** — unblocks: Pbla/regulation — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6269053`
- [ ] **PMID 11274392 / doi:10.1073/pnas.061028198** — unblocks: SBP_tag/origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11274392 --doi 10.1073/pnas.061028198`
- [ ] **PMID 22366317 / doi:10.1073/pnas.1115485109** — unblocks: SpyCatcher/conditions — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 22366317 --doi 10.1073/pnas.1115485109`
- [ ] **PMID 17571060 / doi:10.1038/nprot.2007.209** — unblocks: Strep_tag/purification_use — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 17571060 --doi 10.1038/nprot.2007.209`
- [ ] **PMID 11809930 / doi:10.1093/protein/14.12.993** — unblocks: TEV_site/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11809930 --doi 10.1093/protein/14.12.993`
- [ ] **PMID 3013626 / doi:10.1002/j.1460-2075.1986.tb04306.x** — unblocks: VSVG_tag/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3013626 --doi 10.1002/j.1460-2075.1986.tb04306.x`
- [ ] **PMID 6352053 / doi:10.1016/0092-8674(83)90384-7** — unblocks: VSVG_tag/cytoplasmic_tail_origin — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6352053 --doi 10.1016/0092-8674(83)90384-7`
- [ ] **PMID 24373158 / doi:10.1111/jipb.12152** — unblocks: hammerhead_ribozyme/rgr_self_processing — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 24373158 --doi 10.1111/jipb.12152`
- [ ] **PMID 10801973 / doi:10.1073/pnas.090527097** — unblocks: phiC31_attP/minimal_site — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10801973 --doi 10.1073/pnas.090527097`
- [ ] **PMID 6183660** — unblocks: rop/copy_number — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6183660`
- [ ] **PMID 9047344 / doi:10.1016/s0378-1119(96)00680-4** — unblocks: CBP_tag/binding_affinity — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9047344 --doi 10.1016/s0378-1119(96)00680-4`
- [ ] **PMID 27113782 / doi:10.1016/j.jtbi.2016.04.016** — unblocks: E-tag/scfv_linker_stability — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 27113782 --doi 10.1016/j.jtbi.2016.04.016`
- [ ] **PMID 11910072 / doi:10.1126/science.1068999** — unblocks: H1_promoter/sirna — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11910072 --doi 10.1126/science.1068999`
- [ ] **PMID 2455217 / doi:10.1128/mcb.8.5.2159-2165.1988** — unblocks: HA/epitope_detection — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2455217 --doi 10.1128/mcb.8.5.2159-2165.1988`
- [ ] **PMID 19464373 / doi:10.1016/j.pep.2009.05.010** — unblocks: HaloTag/sequence_variant — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 19464373 --doi 10.1016/j.pep.2009.05.010`
- [ ] **PMID 16168669 / doi:10.1016/j.pep.2005.06.012** — unblocks: NusA/solubility_mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 16168669 --doi 10.1016/j.pep.2005.06.012`
- [ ] **PMID 6326054** — unblocks: Pbla/strength_class — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6326054`
- [ ] **PMID 15914191 / doi:10.1016/j.jim.2005.01.020** — unblocks: S-tag/host_range — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 15914191 --doi 10.1016/j.jim.2005.01.020`
- [ ] **PMID 11036648** — unblocks: Strep_tag/affinity — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 11036648`
- [ ] **PMID 10489448 / doi:10.1107/s0907444999010392** — unblocks: Trx_tag/redox_active_site — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10489448 --doi 10.1107/s0907444999010392`
- [ ] **PMID 9192998 / doi:10.1006/jmbi.1997.1015** — unblocks: rrnBT1/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9192998 --doi 10.1006/jmbi.1997.1015`
- [ ] **PMID 3029390 / doi:10.1016/0022-2836(86)90459-6** — unblocks: sopC/partition_repeats — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3029390 --doi 10.1016/0022-2836(86)90459-6`
- [ ] **PMID 3443622 / doi:10.1016/s0021-9673(00)93969-4** — unblocks: 6xHis/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 3443622 --doi 10.1016/s0021-9673(00)93969-4`
- [ ] **PMID 2547971 / doi:10.1016/0022-2836(89)90238-6** — unblocks: HK022_attP/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2547971 --doi 10.1016/0022-2836(89)90238-6`
- [ ] **PMID 6088507** — unblocks: MBP/ligand — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6088507`
- [ ] **PMID 10796988** — unblocks: Strep_tag/position_flexibility — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 10796988`
- [ ] **PMID 1713260 / doi:10.1099/0022-1317-72-7-1551** — unblocks: V5_tag/epitope_mapping — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 1713260 --doi 10.1099/0022-1317-72-7-1551`
- [ ] **PMID 7770060 / doi:10.1007/bf00293154** — unblocks: cer/proteins — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 7770060 --doi 10.1007/bf00293154`
- [ ] **PMID 5570436** — unblocks: enterokinase_site/function — barrier: metadata_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 5570436`
- [ ] **PMID 12086629 / doi:10.1016/s1097-2765(02)00541-5** — unblocks: miR-30a_loop/designed_mirna — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 12086629 --doi 10.1016/s1097-2765(02)00541-5`
- [ ] **PMID 6186390** — unblocks: p15A/copy_number — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6186390`
- [ ] **PMID 2821282 / doi:10.1016/0022-2836(87)90486-4** — unblocks: rrnBT1/factor_enhancement — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 2821282 --doi 10.1016/0022-2836(87)90486-4`
- [ ] **PMID 6202587 / doi:10.1016/0378-1119(84)90137-9** — unblocks: rrnBT1T2/mechanism — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6202587 --doi 10.1016/0378-1119(84)90137-9`
- [ ] **PMID 6213446** — unblocks: tL3/boundaries — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 6213446`
- [ ] **PMID 9054972 / doi:10.1006/jmbi.1996.0774** — unblocks: L5_attP/arm_sites — barrier: abstract_only
      full-text not machine-accessible; deposit it: `python tools/papers.py add <pdf> --pmid 9054972 --doi 10.1006/jmbi.1996.0774`
