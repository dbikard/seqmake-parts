# Plasmidpedia beside other resources

Many places hold plasmids and parts. This page says what each is for, and what is different here.

| Resource | What it is | Go there to |
|---|---|---|
| [Addgene](https://www.addgene.org) | a repository of plasmids as DNA, with their sequences and papers | order a plasmid, or see who used it |
| [iGEM Registry](https://registry.igem.org) | parts contributed by iGEM teams | find a BioBrick and what its makers measured |
| [GenBank](https://www.ncbi.nlm.nih.gov/genbank/) | the archive of deposited sequences | find the record of a sequence |
| [UniProt](https://www.uniprot.org) | proteins and what is known of them | read about a protein |
| [SynBioHub](https://synbiohub.org) | a server for designs in the SBOL standard | store and share designs |
| [JBEI-ICE](https://github.com/JBEI/ice) | a registry that a lab installs | keep an inventory of strains, plasmids and samples |
| [BioParts](https://doi.org/10.1021/acssynbio.1c00263) | a search over many of these at once | find where a part is registered |
| [pLannotate](http://plannotate.barricklab.org) | a program that annotates plasmids | annotate against large public databases |
| Benchling, SnapGene, Geneious, ApE | programs to design and draw | do the daily work. Our parts can be [loaded into them](https://plasmidpedia.github.io/downloads/) |

These answer "where can I find this part?". Plasmidpedia answers "what is this stretch of my plasmid, where does it begin and
end, and what is known about it?".

- **Each part is defined once.** One name, one sequence traced to a public record, its variants as parts of their own with
  their differences marked.
- **What a part does is data.** Each statement names its paper, quotes it, and says whether a second reader checked it. In most
  places this is free text.
- **It is made of files.** There is no account and no server: the catalog is a folder under version control, built into a
  website, GenBank files, JSON and RDF. Anybody can copy it, correct it or build on it.
- **Much of it is written by AI agents**, under the responsibility of people, and it says so. That is why every statement
  carries its source and its status.

What it does not do: it holds no DNA, no lab inventory and no private designs, and it is far smaller than an archive.

For the use of standards (SBOL3, Sequence Ontology, permanent addresses), see [`RDF.md`](RDF.md).
