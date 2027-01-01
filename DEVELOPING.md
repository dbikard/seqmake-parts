# Working on Plasmidpedia itself

For people who want to improve the website, the annotation page, the data format or the checks.
To correct or add a part, [`CONTRIBUTING.md`](CONTRIBUTING.md) is enough. Looking for something to do? The
[open tasks](https://github.com/plasmidpedia/plasmidpedia.github.io/labels/help%20wanted) say what is needed and where to start.

## How it fits together

There is no server and no database. People write parts, one JSON file each. One Python program turns them into
everything else, and GitHub Pages serves the result.

```
written by people and their agents      plasmidpedia build      plasmidpedia site

parts/  stories/  data/  schema/  ───►  built/  ───────────────►  site/
contributors/  website/  ───────────────────────────────────────►
```

`built/` holds the catalog in its other forms: a GenBank file for each part, `catalog.json`, `index.json`, `llms.txt` and the RDF.
Neither folder is kept in git. GitHub builds the site anew after each change of `main`, and a release is a copy of `built/` on the
branch `releases`.

| Folder | What is in it |
|---|---|
| `parts/` | the parts: `<slug>.json`, and for some a longer text, `<slug>.md` |
| `stories/` | where parts come from; one story can serve several parts |
| `data/` | facts that concern several parts: compatibility of origins, collections, retired and renamed parts |
| `schema/` | what the data may contain: JSON Schemas and the lists of types, hosts, substances and statements. [`FORMAT.md`](FORMAT.md) is written from them |
| `contributors/` | who did what, one file per person |
| **`plasmidpedia/`** | the program that runs on your computer |
| **`website/`** | what runs in the visitor's browser |
| `tests/` | the tests |
| `guides/` | longer guides on one subject each: see the [README](README.md#contributing) |

`plasmidpedia help` lists every command with what it is for. Each command is one module of the program:

| `plasmidpedia/` | What it does |
|---|---|
| `parts.py`, `paths.py` | where the parts and the folders are, how a part is read and written; nothing else looks for files by itself |
| `cli.py` | the list of commands |
| `model/` | what a part is: types and ontologies, variants, key facts, how residues are numbered, compatibility of origins |
| `sources/` | looking things up: GenBank, UniProt, PubMed, Addgene, your own library of papers |
| `check/` | the checks. `everything.py` is the one to run |
| `author/` | help to write, change or retire a part |
| `build/` | what goes in `built/`, and `FORMAT.md` |
| `website/` | the website. `site.py` puts the pages together; `layout.py` is their common frame |
| `maintain/` | releases, and new versions of the engine |

The order matters: a package uses only those above it in this table (`tests/test_architecture.py`).

| `website/` | What is in it |
|---|---|
| `pages/` | pages, style and scripts; plain HTML, CSS and JavaScript, no framework |
| `annotate/` | the annotation page |
| `assets/` | built elsewhere and copied here: the map viewer, the annotation engine, fonts |

## The annotation page

A visitor's sequence is annotated in their browser and is not sent anywhere.
`page/engine.js` starts a worker (`worker.js`), which runs Python in the browser with [Pyodide](https://pyodide.org/).
There `annotate_page.py` calls the engine, `seqmake-annotate`, which places the parts on the sequence, the Python modules
beside it prepare what the page says, and the JavaScript modules in `page/` show it.

| In `page/` | Its job |
|---|---|
| `main.js` | takes a plasmid, shows its result, and follows clicks and keys; start reading here |
| `state.js` | what the page holds; `text.js` and `status.js` are small helpers |
| `engine.js` | the worker: starting it, giving it a plasmid, hearing its answers |
| `features.js` | the engine's result made into the features of the map and the items of the list |
| `viewer.js` | the map above the sequence, and the choice of open reading frames |
| `card.js` | a card of the list: its title, and what it says when open |
| `copy.js`, `changes.js` | in a card: how this copy differs from the part |
| `notes.js`, `protein.js` | in a card: what is known of a sub-feature, and of the protein of a reading frame |
| `below.js` | below the list: what belongs to no feature, and the visitor's own file compared |

The Python modules:

| Module | Its job |
|---|---|
| `insights.py` | runs the others in order and gathers what they return; start reading here |
| `record.py` | what the others share: reading an annotated sequence, and making a finding |
| **The map is corrected** | |
| `whole_genes.py` | genes that the engine found in pieces and that are whole |
| `exons.py` | genes with introns, drawn from start to end |
| `guides.py` | the guide in front of its scaffold, read from where the two lie |
| `naming.py` | which of several similar parts gives a feature its name |
| `check.py` | labels are read again from the sequence |
| `tidying.py` | what does not belong on the map |
| **What it says** | |
| `differences.py` | how a part differs from the catalog's sequence |
| `pieces.py` | parts of which only a stretch is here |
| `rest_of_piece.py` | ... and what became of the rest of them |
| `fluorescent.py` | fluorescent proteins in pieces: cut in two, turned round, dark |
| `markers.py` | resistance genes that are cut short or cannot be read |
| `loose_tags.py` | tags outside the reading frame of any protein |
| `repeats.py` | the same bases twice, short sites in a row, hairpins |
| `design.py` | unequal ITRs, joined att sites, Tet operators |
| `stretches.py` | what no part explains, and the reading frame that fills it |
| `frames.py` | the open reading frames: where each protein begins and ends, and which ones the map draws |
| `hairpins.py` | hairpins known by their shape: silencing ones, and those that a coat protein binds |
| `compare.py` | the visitor's own annotation beside the catalog's |
| `facts.py` | the origins, markers and stories |
| `proteins.py` | naming a reading frame from Swiss-Prot, when the visitor asks |

These modules also run in ordinary Python, which is how `tests/annotate_page/` tries them. The build takes every `.py`
file of the folder and every `.js` file of `page/`; a new one only needs its line in these tables. The order of the calls in `insights()` matters: some
mark the features that later ones read.

**The page reports what it finds on the sequence.** It names features and measures differences. It does not
guess what a plasmid is for or what will happen in a cell. A new rule has to help many plasmids and harm none; one
that serves a single plasmid is better solved by adding the missing part.

**The engine and the map viewer are shared with seqmake** and are not edited here. The engine is under Apache-2.0 and
its Python source is inside the wheel in `website/assets/annotate/` (a wheel is a zip file). The viewer comes as one built file.
If you find a fault in either, open an issue with a public sequence that shows it.

## Set up and run

Python 3.12, the version the checks use:

```bash
git clone https://github.com/plasmidpedia/plasmidpedia.github.io && cd plasmidpedia.github.io
python3.12 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]" website/assets/annotate/seqmake_annotate-*.whl
plasmidpedia setup-git               # once: quick checks before each push

plasmidpedia build                   # the catalog, in built/ (half a minute); again after a change to a part
plasmidpedia site --serve            # builds the website and shows it at http://127.0.0.1:8000; the first time it fetches 20 MB into ~/.cache/plasmidpedia
plasmidpedia site --serve --pages    # quicker: without what the annotation page needs
```

## Test

```bash
plasmidpedia check                   # builds the catalog, then every check and test (a few minutes)
plasmidpedia check --fast            # the same without the tests: enough when only parts or stories changed
pytest -q tests/annotate_page/test_naming.py -k fusion    # one file, or a few tests
```

The tests that open a browser (`tests/browser/`) also need `python -m playwright install chromium` and the built site; without them they are
skipped here, but GitHub runs them. A fault that is fixed gets a test that fails without the fix.

While you work, the tests for what you change are enough: GitHub runs everything on your pull request, in a few minutes. It leaves out the
browser tests when only parts, stories or guides changed, and runs them after the merge.

To see what a change does to the annotation page, put some plasmids in a folder (GenBank files of public ones will do) and
compare with the current site. After a change that only moves code, nothing may differ:

```bash
plasmidpedia check annotations <folder>     # every statement, before and after
```

## Two common changes

**Show something new of a part.** If people write it, it starts as a field in `schema/part.schema.json`. If it is calculated, such as the mass of
a protein, it starts in `entry()` of `plasmidpedia/build/catalog.py` and in `schema/catalog.schema.json`. The page of a part
(`plasmidpedia/website/part_page.py`) is made from that entry, not from the part's file. What only the page needs does not go into `index.json` or the RDF.
Then give the format a new version, as below.

**Change what the annotation page says.** Find the module in the table above, and a test like yours in `tests/annotate_page/`.

## Rules that keep it working

- A change of the format goes through `schema/`, then `plasmidpedia build format --bump minor "what changed"`.
  Programs read these files: a field that others use is not renamed or removed without a new major version.
- A new `cat:` term in the RDF needs its definition in `plasmidpedia/model/vocabulary.py`. Look for a standard term first.
- Links to a part are permanent. A part that is renamed or withdrawn keeps its address
  (`plasmidpedia retire`, `plasmidpedia changes`).
- A new script is a module of `plasmidpedia/` with a `main()` and a line in `plasmidpedia/cli.py`.
- The site loads nothing from other sites, and nothing a visitor pastes leaves the page. The exception is
  the visit counter, described on the [Privacy page](https://plasmidpedia.github.io/privacy/).
- Text on the site is for people at the bench: plain words, short sentences.

## Propose a change

Work on a branch of your fork and open a pull request
(the commands are in steps 1, 5 and 6 of [`CONTRIBUTING.md`](CONTRIBUTING.md#fix-a-statement)). For something larger, open an issue first and say what you would like to do, so that
nobody works for nothing. AI agents are welcome; the person who sends the change answers for it.
`main` is protected: a change is merged when both checks pass, and the site is updated a few minutes later.
