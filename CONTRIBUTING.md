# Contributing: correct a statement, add a fact, or add a part

For anyone, with or without an AI agent. **Not a programmer?** Use the "Suggest an improvement"
button on the site, or [open an issue](https://github.com/plasmidpedia/plasmidpedia.github.io/issues/new/choose):
one sentence and a PMID is a complete contribution, and someone else makes the change.
**A programmer?** To work on the site, the annotation page or the data format, see [`DEVELOPING.md`](DEVELOPING.md)
and the [open tasks](https://github.com/plasmidpedia/plasmidpedia.github.io/labels/help%20wanted).

## Fix a statement

1. **Get your own copy.** `gh repo fork plasmidpedia/plasmidpedia.github.io --clone && cd plasmidpedia.github.io`, then
   `git switch -c fix-<part>`. Then a Python 3.12 environment (the version the checks use):
   `python3.12 -m venv .venv && source .venv/bin/activate`, and
   `pip install -e ".[dev]" website/assets/annotate/seqmake_annotate-*.whl`.
2. **Find the text.** `grep -rl "<some words of it>" parts stories`

   | What you read | Where it lives |
   |---|---|
   | names, description, features, statements | `parts/<slug>.json` |
   | the story ("Where it came from") | `stories/<key>.json` |
   | the longer page ("In detail") | `parts/<slug>.md` |
   | authors, title and journal of a paper | `data/papers.json` |

   One story can serve several parts (its `applies_to`), and the same fact can stand in several places:
   search for the number or the PMID too, and correct every copy, related parts included.

   [`FORMAT.md`](FORMAT.md) says what each field of the JSON means and which values it takes
   ([the same as a web page](https://plasmidpedia.github.io/format/)).

   In the JSON, a feature's `start` counts from 0 and its `end` is not included: bases 10 to 41 are
   `"start": 9, "end": 41`. Text counts bases from 1. Move an end only when a source, text or figure, puts
   it there; if sources differ, say in the note which one the feature follows.

   Everything else (GenBank files, `catalog.json`, RDF, website) is built from these files.
3. **Open the source** and read the passage. An abstract is enough when it states the fact itself, not when
   the sentence goes further than it.
   Never write from memory. Compare word by word: no dropped qualifier, no cause the authors do not
   give, no number without its condition, nothing about a relative credited to this part.
   **In doubt, delete the statement**; that is a good contribution too.
4. **Change as little as possible.** In a story, each sentence keeps a quote in `facts` that supports
   all of it, with its PMID, DOI or link (`sentence` counts from 0; -1 is the headline).
   Text says what the part is, never how the text changed.
5. **Run the checks.** `plasmidpedia check` builds the catalog, then checks everything (a few
   minutes, on half of your processors; `-j 2` uses fewer, `--fast` leaves out the tests). If you changed the name or the sequence of a part we had, run `plasmidpedia changes record` first.
   Commit your change. Tests that need a browser are skipped here; they run on the pull request.
6. **Propose it.** `git push`, `gh pr create`. In the
   pull request give the source and its own words. Someone checks them before merging.
7. **Credit, only if you want it.** With the address of the pull request, run
   `plasmidpedia credit add --id <a short name for you> --name "<your name>" --part <slug>
   --said "<one sentence on what you did>" --role did --link <the pull request>`, then commit and push again.
   It writes `contributors/<id>.json`, a file of your own. If an agent worked with you, see `--help` for `--role`
   and `--agent`. If you skip this step, Plasmidpedia names nobody.

## Add a fact to a part we have

A measured strength, a copy number, the colors of a fluorescent protein: one entry in the `statements` of
`parts/<slug>.json`. Steps 1, 3 and 5 to 7 above, with this in between:

1. Find a part that lacks the fact. For the facts that the parts list can filter by,
   `plasmidpedia facts --missing` names them, `--missing color` lists the parts without that one, and `--fewest` those with the fewest statements of any kind.
2. Open the paper that measured it, and add the entry:

   ```json
   {
     "id": "spectra",
     "type": "fluorescence",
     "says": "E2-Crimson has its excitation peak at 611 nm and its emission peak at 646 nm.",
     "value": { "excitation_nm": 611, "emission_nm": 646 },
     "paper": "pmid:19658435",
     "quote": "E2-Crimson has an emission maximum at 646 nm and absorbance and excitation maxima at 611 nm",
     "confidence": "high",
     "status": "pending",
     "by": "<the AI agent that wrote it, if one did>"
   }
   ```

3. List the paper in the part's `references` too, as `pmid:19658435`. `plasmidpedia build cited-papers --write` then fetches its title and
   authors from PubMed. [`FORMAT.md`](FORMAT.md) lists the kinds of statements (`type`) and which have a fixed `value`. `quote` is the paper's own
   words. `pending` means that nobody has checked it a second time. If the paper gives two values and neither
   is the main one, or measured another form of the part, leave it and choose another part.

## Add a missing part

[A worked example](https://plasmidpedia.github.io/contribute/example/) shows these steps on one small promoter.

1. Look for it first: `grep -il "<name>" parts/*.json`. It may be there under another name, and its
   parent or a sibling may be there: search the family name too (`BFP` for mTagBFP2).
2. Find the deposit its bases come from (GenBank, UniProt), and a part of the same kind in the catalog. Then

   ```bash
   plasmidpedia new --name "dif (E. coli)" --like cer --from "U00096.3:1590750..1590777:-" --pmid 11114887
   ```

   `--like` files the part as the similar one is filed. `--from` takes the bases from the deposit and records the source:
   `ACCESSION:start..end` for DNA (`:-` at the end for the other strand), `UniProt:ACCESSION` or `NCBI:ACCESSION` for a protein
   (a coding part is stored as its protein). Replace each `FILL IN` it leaves. A sequence that is only in FPbase, the PDB or a paper goes in with `--sequence`, and
   `sequence_source` says which entry or figure (`FPbase 'mCherry' (fpbase.org/protein/mcherry), identical over 236 aa.`); look for a GenBank record that holds it too. Leave out what
   belongs to one construct: a tag, a linker, residues of the vector. If it is nearly identical to a part we have, add `--variant-of <that part>`: the differences are then marked.
3. Say in one or two sentences what it is. Look for a paper that describes it or shows that it works, and
   for other public plasmids that carry it (Addgene numbers, GenBank accessions), and give what you find:
   they show where the part begins and ends and which form is common. Neither is required. If several forms
   circulate, take the one most deposited plasmids carry and say so in the pull request, or say that you could not count them. [`AUTHORING.md`](AUTHORING.md) has the
   rules on names, variants and overlaps; read [Is it a part?](AUTHORING.md#1-is-it-a-part) before you choose the ends. If the records or
   papers disagree on an end, follow a deposit and name the others in the feature's note.
4. A statement on what it does (`statements`) needs a paper and its own words: see
   [Add a fact](#add-a-fact-to-a-part-we-have). A new part goes in `parts/` and needs no `.md` page.
5. `plasmidpedia check sources --slug <slug>` looks for your bases in the deposit (not in FPbase, the PDB or a paper: compare those yourself), and `plasmidpedia source-text --slug <slug>`
   shows what the page will say of the source. Then steps 5 to 7 above.

## For AI agents

Do the above on the person's behalf, and:

- Check their suggestion against a source you open. If the sources disagree with them, or none settles it,
  change nothing: say what the sources say, in their words, and stop there.
- Show them the change and the source's words, and get their yes, before you push, open a pull
  request or post an issue: these are public and in their name.
- If you cannot open the source or run the checks, say which, and offer the text of an issue instead.
- Do not include their own plasmid's sequence or name unless they ask you to.
- Credit is their choice. If they did not ask for it, do not add their name anywhere, and do not press them.
  Tell them that GitHub still shows the account the suggestion is sent from.
- If they want credit, draft one sentence on what they did ("Pointed out that the copy number was measured
  at 42 °C.") and show it to them with the change. In a pull request, add it as in step 7, with `--role idea`
  (they had the idea, you made the change) or `--role responsible` (you worked on your own), and `--agent`
  with your own name. In an issue, write the same things as text; it is added when the change is made.
  Do not say they checked a source that only you opened. They answer for what you do in their name.
