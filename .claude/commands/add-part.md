---
description: Add a part, or improve what the catalog says of one - find the public record of its sequence, read the literature, place its features, check everything a second time, merge, run the checks and prepare a pull request.
argument-hint: <a part, or several that belong together, in your own words>
allowed-tools: Bash, Read, Write, Edit, Grep, Glob, WebSearch, WebFetch, Workflow
---

What is asked: **$ARGUMENTS**

It is written the way a person says it: a name, several parts of one family, an accession, a paper, a pasted sequence. You
find out what is meant. Never ask for JSON. @AUTHORING.md holds every rule, and @FORMAT.md every field.

1. **See what the catalog has.** Look for the name and its synonyms in `parts/`, and run `plasmidpedia overlap --slug <slug>`
   (or `--seq`). The part may exist under another name, or lie inside another one. Decide with AUTHORING.md, "Is it a part?".
   Say in a line what you will do.

2. **Research it.** Call the Workflow tool with `name: "annotate-part"` and, as `args`, the slug, or
   `{ "name": "...", "sequence": "...", "refs": ["<accession or paper>"] }`, or for a family
   `{ "source": "<the paper they share>", "parts": [...] }`. It writes nothing. It returns for each part a proposed `part`,
   the `faults` that are left, and what is `for_a_person`.
   For a small addition, such as one fact from a paper you have open, do it by hand as CONTRIBUTING.md says.

3. **Put it into the catalog.**
   - New: `plasmidpedia new` starts the file (`--like <a similar part>` files it, `--from <record>` takes the bases from the
     record). Fill in the rest from the proposal. `--pmid` adds a paper to `data/papers.json`.
   - It exists: write the proposal to a file outside the repository, then
     `plasmidpedia merge-part --into parts/<slug>.json --proposed <file>`, and again with `--write` when the report is right.
     Verified statements are kept, and another sequence is refused.
   - A protein: `plasmidpedia uniprot <slug>` brings its domains and active sites.

4. **Check.** `plasmidpedia changes record` if a part that was there has a new name or sequence, then `plasmidpedia check`. Correct the cause
   of a failure, never the check.

5. **Stop for a person** when AUTHORING.md section 10 says so: the source is not confirmed, a fault is left, or the name, the
   ends or the splitting of a part is in question. Show what you found and the one thing to decide.

6. **Prepare the pull request.** Commit on a branch, show the change with the words of its sources, and wait for a yes: a push
   is public and in the name of the person you work for. Somebody without write access pushes to their fork
   (`gh repo fork --remote`). Say what the part is, where its sequence comes from and what each statement rests on. Give the
   address of the pull request.

Papers that could not be opened are in `wanted_papers`. Put each on the list (`plasmidpedia papers request --pmid <number>
--unblocks <slug>/<statement>`) and say that somebody with access can file a copy with `/incoming`; it stays on their computer.
