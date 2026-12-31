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
| `proposals/cross-check/CLAIM-MODEL.md` | how statements are scored, typed and corrected |
| `proposals/part-review/` | the findings of text reviews, as a record |
| `LANDSCAPE.md` | how this project relates to other parts resources |

The other files in `tools/` help to write parts: each one says what it does in its first lines and with `--help`.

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
| `findings.py`, `facts.py`, `insights.py` | what is said beside the map |
| `check.py` | a last look: labels are read again from the sequence |

These modules also run in ordinary Python, which is how `tests/annotate_page/` tries them.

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

`build_site.py` empties `site/`, so run the two `fetch` scripts again after it; they keep a copy of what they downloaded.

## Test

```bash
ruff check
python tools/check_all.py                          # rebuilds what is generated, then every check and test
pytest -q tests/annotate_page/test_naming.py -k fusion    # one file, or a few tests
```

The tests that open a browser also need `python -m playwright install chromium` and the built site; without them they are
skipped here, but CI runs them. A fault that is fixed gets a test that fails without the fix.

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

Small fixes: open a pull request. For something larger, open an issue first and say what you would like to do, so that
nobody works for nothing. AI agents are welcome; the person who sends the change answers for it.
`main` is protected: a change is merged when both checks pass, and the site is updated a few minutes later.
