# Working on Plasmidpedia itself

For people who want to improve the website, the annotation page, the data format or the checks.
To correct or add a part, [`CONTRIBUTING.md`](CONTRIBUTING.md) is enough. Looking for something to do? The
[open tasks](https://github.com/plasmidpedia/plasmidpedia.github.io/labels/help%20wanted) say what is needed and where to start.

## How it fits together

There is no server and no database. Every part is one JSON file; scripts turn these files into everything else,
and GitHub Pages serves the result.

```
parts/<status>/<slug>.json ──build_gb──► .gb ──build_catalog──► catalog.json, index.json, llms.txt, downloads
        (written)                         │
stories/*.json, replicons.json,           ├──build_rdf──► catalog.ttl, catalog.jsonld, vocabulary.ttl
collections.json, schema/*.json           │
        (written)                         └──build_site──► site/ (the website, and the bundle the annotation page loads)
```

| Where | What |
|---|---|
| `parts/`, `stories/`, `replicons.json`, `collections.json` | the data, written by people and their agents |
| `schema/` | what the data may contain: JSON Schemas and the lists of types, hosts, substances and statements. [`FORMAT.md`](FORMAT.md) is written from them |
| `tools/build_*.py` | the scripts above |
| `tools/check_*.py`, `tools/validate_parts.py`, `tools/shapes.ttl` | the checks every change passes |
| `tools/site_templates/` | pages, style and scripts of the site; plain HTML, CSS and JavaScript, no framework |
| `tools/site_templates/annotate/` | the annotation page |
| `docs/assets/` | built elsewhere and copied here: the map viewer, the annotation engine, fonts |
| `tests/` | the tests |
| `guides/` | longer guides on one subject each: see the [README](README.md#contributing) |

[All scripts, one line each](#the-scripts-in-tools), are at the end of this page.

## The annotation page

A visitor's sequence is annotated in their browser and is not sent anywhere.
`page.js` starts a worker (`worker.js`), which runs Python in the browser with [Pyodide](https://pyodide.org/).
There `annotate_page.py` calls the engine, `seqmake-annotate`, which places the parts on the sequence.
The modules beside it then prepare what the page says:

| Module | Its job |
|---|---|
| `record.py` | what the others read from an annotated sequence |
| `naming.py` | which of several similar parts gives a feature its name |
| `genes.py` | genes with introns, in two pieces, cut short |
| `design.py` | features that follow from where parts lie, such as the guide in front of its scaffold |
| `tidying.py` | what does not belong on the map |
| `stretches.py` | what no part explains, and the reading frames there |
| `proteins.py` | naming a reading frame from Swiss-Prot |
| `compare.py` | the visitor's own annotation |
| `insights.py` | runs the others in order and gathers what they return; start reading here |
| `findings.py` | the statements about the parts: differences, pieces, repeats, broken genes |
| `facts.py` | the origins, markers and stories |
| `check.py` | a last look: labels are read again from the sequence |

These modules also run in ordinary Python, which is how `tests/annotate_page/` tries them. The build takes every `.py`
file of the folder; a new one only needs its line in this table. The order of the calls in `insights()` matters: some
mark the features that later ones read.

**The page reports what it finds on the sequence.** It names features and measures differences. It does not
guess what a plasmid is for or what will happen in a cell. A new rule has to help many plasmids and harm none; one
that serves a single plasmid is better solved by adding the missing part.

**The engine and the map viewer are shared with seqmake** and are not edited here. The engine is under Apache-2.0 and
its Python source is inside the wheel in `docs/assets/annotate/` (a wheel is a zip file). The viewer comes as one built file.
If you find a fault in either, open an issue with a public sequence that shows it.

## Set up and run

Python 3.12, the version the checks use:

```bash
git clone https://github.com/plasmidpedia/plasmidpedia.github.io && cd plasmidpedia.github.io
python3.12 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt pytest ruff playwright docs/assets/annotate/seqmake_annotate-*.whl
python tools/setup_git.py            # once: generated files then never conflict in a merge

python tools/build_catalog.py && python tools/build_site.py
python tools/fetch_pyodide.py        # only for the annotation page
python tools/fetch_proteins.py       # only for its "Find this protein" button
python -m http.server -d site        # http://127.0.0.1:8000
```

`build_site.py` empties `site/`, so run the two `fetch` scripts again after it; they keep a copy of what they
downloaded in `~/.cache/`.

## Test

```bash
ruff check
python tools/check_all.py -j 4                     # rebuilds what is generated, then every check and test (about ten minutes)
pytest -q tests/annotate_page/test_naming.py -k fusion    # one file, or a few tests
```

The tests that open a browser also need `python -m playwright install chromium` and the built site; without them they are
skipped here, but CI runs them. A fault that is fixed gets a test that fails without the fix.

To see what a change does to the annotation page, put some plasmids in a folder (GenBank files of public ones will do) and
compare with the current site. After a change that only moves code, nothing may differ:

```bash
python tools/compare_page.py <folder>              # every statement, before and after
```

## Rules that keep it working

- Generated files are never edited by hand. Change what they are made from, rebuild, and commit both.
- A change of the format goes through `schema/`, then `python tools/build_format.py --bump minor "what changed"`.
  Programs read these files: a field that others use is not renamed or removed without a new major version.
- A new `cat:` term in the RDF needs its definition in `tools/vocabulary.py`. Look for a standard term first.
- Links to a part are permanent. A part that is renamed or withdrawn keeps its address
  (`tools/retire_part.py`, `tools/changes.py`).
- The site loads nothing from other sites, and nothing a visitor pastes leaves the page. The exception is
  the visit counter, described on the [Privacy page](https://plasmidpedia.github.io/privacy/).
- Text on the site is for people at the bench: plain words, short sentences.

## Propose a change

Work on a branch of your fork, commit the rebuilt files with your change, and open a pull request
(the commands are in steps 1, 5 and 6 of [`CONTRIBUTING.md`](CONTRIBUTING.md#fix-a-statement)). For something larger, open an issue first and say what you would like to do, so that
nobody works for nothing. AI agents are welcome; the person who sends the change answers for it.
`main` is protected: a change is merged when both checks pass, and the site is updated a few minutes later.

## The scripts in `tools/`

Each one says more in its first lines.

**Build what is generated.** `check_all.py` runs the first four in order, then every check.

| Script | What it is for |
|---|---|
| `build_gb.py` | each part's GenBank file, from its JSON |
| `build_format.py` | `FORMAT.md`, from the schema |
| `build_catalog.py` | `catalog.json`, `index.json`, `llms.txt` |
| `build_rdf.py` | `catalog.ttl`, `catalog.jsonld`, `vocabulary.ttl` |
| `build_site.py` | the website, in `site/` |
| `readme_counts.py` | the numbers in the README |
| `named_proteins.py` | `named_proteins.json`: published relatives of our fluorescent proteins, from FPbase |
| `cited.py` | `papers.json`: the papers behind the compatibility and copy numbers of origins |

**Check.** The first is all you need. The `verify_` scripts use the network, so CI does not run them.

| Script | What it is for |
|---|---|
| `check_all.py` | everything CI runs, in one command |
| `validate_parts.py` | every part follows the schema |
| `compare_page.py` | what the annotation page says about a folder of plasmids, before and after a change |
| `check_library.py` | names are unique, overlaps declared, sequences sourced |
| `check_descriptions.py` | descriptions are written for a person |
| `check_content.py` | wording and stray content |
| `check_links.py` | links between Markdown files |
| `check_requests.py` | the list of wanted papers |
| `check_story_quotes.py` | the quotes in the stories, looked up in their sources |
| `verify_sources.py` | the cited deposit contains the part's sequence |
| `verify_references.py` | title, authors, year and DOI of each reference; `--write` corrects them |

**Write or change a part.**

| Script | What it is for |
|---|---|
| `new_part.py` | a new part's file, ready to fill in |
| `source_finder.py` | the oldest good deposit that holds a sequence |
| `blast.py` | the same through NCBI BLAST |
| `addgene.py` | search and fetch Addgene plasmids (needs a token) |
| `catalog_overlap.py` | what a sequence shares with the parts we have |
| `import_uniprot_features.py` | domains and active sites of a protein, from UniProt |
| `promoter_boxes.py` | the -35 and -10 boxes of a promoter, by fixed criteria |
| `variant_features.py` | the changes that make a part a variant of another |
| `completeness.py` | facts a part lacks and similar parts have |
| `papers.py` | your own library of papers, to check statements against |
| `sequences.py` | your own library of plasmid maps that are not public |
| `retire_part.py` | withdraw a part, keeping its address |
| `changes.py` | record renamed, changed and retired parts in `changes.json` |

**Apply what an agent or a reviewer found.**

| Script | What it is for |
|---|---|
| `merge_part.py` | a proposed part, into the existing one |
| `publish_part.py` | a proposal, as a new part |
| `apply_cross_check.py` | the outcome of checking statements against their sources |
| `review_text.py` | a first look at the text of parts |
| `apply_review.py` | the corrections of a text review |

**Used by the scripts above.** They hold one subject each; most are not run by themselves.

| Script | What it is for |
|---|---|
| `part_json.py` | a part's JSON, to and from GenBank |
| `so_terms.py` | feature types and their Sequence Ontology terms |
| `part_types.py` | the type of a part, in a biologist's words |
| `key_facts.py` | the facts a part is chosen by: inducer, copy number, colors |
| `part_filters.py` | the filters of the parts list |
| `replicons.py` | compatibility of origins |
| `origin_table.py` | the page that compares origins |
| `residue_numbering.py` | how papers number the residues of a protein |
| `source_text.py` | what a part page says first about its source |
| `contributors.py` | who contributed what |
| `vocabulary.py` | our own RDF terms and their definitions |
| `worked_example.py` | the worked example of the Contribute page |
| `env.py` | settings from `.env` |
| `store_location.py` | where your papers and maps are kept |

**Website pieces and releases.**

| Script | What it is for |
|---|---|
| `build_exports.py` | the files for SnapGene, Benchling, Geneious, ApE and pLannotate |
| `prepare_catalog.py` | the parts as the annotation engine loads them |
| `cut_sites.py` | the restriction sites of cloning sites |
| `make_cards.py` | the picture shown when a part is shared |
| `make_logo.py` | the logo |
| `fetch_pyodide.py` | Python for the browser, for the annotation page |
| `build_proteins.py` | the Swiss-Prot files behind "Find this protein" |
| `fetch_proteins.py` | the same files, downloaded into `site/` |
| `vendor_annotate_wheel.py` | a new version of the annotation engine (maintainers) |
| `release.py` | a catalog release (maintainers) |
| `setup_git.py` | git settings, once after cloning |
