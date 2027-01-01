---
description: File what a person put into sourcing/incoming/ - papers and supplements into the library on this computer, sequence files with the part they belong to - and say which statements can now be checked.
argument-hint: (none - works on what is in sourcing/incoming/)
allowed-tools: Bash, Read, WebFetch, WebSearch, Workflow
---

A person has put files into `sourcing/incoming/`. Everything under `sourcing/` stays on this computer: only what a file shows,
such as a citation, ever goes into the catalog.

**A paper** (`.pdf`)

1. Find out which paper it is. `plasmidpedia papers requests` lists the ones we want, and it is nearly always one of them. Use
   the file name, else the first page. Never guess a PMID or a DOI: leave the file where it is and ask.
2. Take the number the parts cite (`grep -rl "<number>" parts stories`), and file it:
   `plasmidpedia papers add <file> --pmid <number> --doi <doi> --title "<title>" --move`. This also takes the paper off the list.

**A supplement** (`MOESM`, `.sm.`, `_si_`, a table, a zip) goes with its paper, whether we hold the paper or not:
`plasmidpedia papers add <files> --supplement --pmid <number> --note "<what it holds>" --move`.

**A sequence** (`.dna`, `.gb`, `.fasta`, `.txt`): `plasmidpedia sequences classify <file>` says which of two things it is.

- A plasmid or a map that *carries* a part shows where that part lies. File it with `plasmidpedia sequences add <file> --name
  <name> --move`, then compare: `plasmidpedia find-source --slug <part> --carrier-name <name>`. It is no part itself, and a map
  that nobody else can fetch is no `sequence_source`: look for the public record that holds the same bases.
- A bare sequence is meant to become a part: `/add-part`.

Then `plasmidpedia papers verify` must find no fault. Say what was filed and which statements wait for it
(`plasmidpedia papers coverage`), and offer to read those again with `/cross-check`. Do not start that unasked: it costs tokens.
