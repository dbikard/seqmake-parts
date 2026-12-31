# Adding or maintaining many parts

**One correction, or one missing part?** Start with [`CONTRIBUTING.md`](../CONTRIBUTING.md): one page, by hand or
with your AI agent. This page is for people who add or maintain many parts.

The canonical record of each part is a
schema-validated `parts/<status>/<slug>.json`; the `.gb` is *generated* from it
(`tools/build_gb.py`) and prose lives in a sibling `<slug>.md`.

> **The rules for what a part is — how it is sourced, typed, annotated, validated,
> and promoted — live in one place: [`AUTHORING.md`](../AUTHORING.md)**, the single
> source of truth, written for the `/add-part` agent and human authors alike. This
> page covers only the *mechanics* of contributing; when in doubt, AUTHORING.md
> wins.

## Two ways to add a part

- **With an agent** — run the **`/add-part`** command (Claude Code). It executes
  the [`AUTHORING.md`](../AUTHORING.md) procedure end to end: source a cited sequence,
  annotate sub-features, write functional claims with provenance, then validate and
  build.
- **By hand** — follow that same procedure. `tools/new_part.py` scaffolds a
  schema-valid `<slug>.json` skeleton (main feature + SO `db_xref`) to start from;
  edit the JSON, never the generated `.gb`.

Parts are split by whether they have a curated documentation page: a **validated** part
(`parts/validated/`) clears the completeness bar *and* carries a curated `<slug>.md`; a
**candidate** (`parts/candidate/`) has no such page, however complete its record. The exact bar, the tiers, and
the separate per-claim **verification lifecycle** (`analysis_status`:
`pending → verified`, or `sources-pending` / `flagged`; plus `cross_checked`,
`confidence`, `usefulness`) are defined in [`AUTHORING.md`](../AUTHORING.md) and
[`proposals/cross-check/CLAIM-MODEL.md`](../proposals/cross-check/CLAIM-MODEL.md);
`tools/validate_parts.py` enforces the machine-checkable part of it. A `.gb` in
`parts/validated/` **must** have a `.md`; one in `parts/candidate/` **must not** —
the build flags misplaced files.

## Open a pull request

Commit the `<slug>.json`, its generated `.gb`, the curated `<slug>.md` (for a
validated part), and the regenerated `catalog.json` + `catalog.ttl` / `.jsonld`
together. CI validates the JSON against the schema, regenerates the `.gb` / catalog
/ RDF and fails if any committed artifact is stale, checks the SHACL shapes, and
runs the content + requests guards. The independent `cross-check` pass later
promotes claims to `analysis_status: verified` once their primary source is read.

## Regenerate locally

```bash
pip install -r requirements.txt
python tools/build_gb.py          # regenerate every .gb from its canonical JSON
python tools/build_catalog.py     # rebuild catalog.json, index.json, llms.txt + the downloads
python tools/build_rdf.py         # rebuild catalog.ttl + catalog.jsonld
python tools/build_site.py        # build the website into site/
python tools/fetch_pyodide.py     # only to try the annotate page: Pyodide into site/pyodide/
python -m http.server -d site     # preview the site at http://127.0.0.1:8000
```

Before committing, run the full gate suite in one command — it mirrors CI, so
"passes here" means "passes CI":

```bash
python tools/check_all.py
```

**The canonical record of each part is `parts/<status>/<slug>.json`** (validated
against [`schema/part.schema.json`](../schema/part.schema.json)); the `.gb`,
`catalog.json`, `catalog.ttl`, and `catalog.jsonld` are *generated* projections of
it. Never hand-edit a generated file — edit the JSON and regenerate. Prose stays in
the sibling `<slug>.md`. Commit the JSON and the regenerated artifacts together —
CI fails if any is stale. See [`RDF.md`](RDF.md) for the RDF model. The
website (`site/`) and the per-part downloads it serves (`docs/parts/files/`) are
generated too, but git-ignored: CI rebuilds them on deploy.

## Content guard

Part content is **lab-agnostic and tool-agnostic** — it describes what a part
*is*. `tools/check_content.py` enforces this over the canonical `parts/**/*.json`
(including the `functional_claims` prose that lives only there), the generated
`*.gb`, and the curated `*.md`, and it must pass before a push (it runs in CI and
as a `pre-push` hook). A part record must not:

- name a consuming tool;
- reference a specific *using* lab, person, or internal/unpublished plasmid
  lineage (naming the *originating* lab of a part — e.g. "the Bujard-lab pZ
  system" — is fine, like citing an author);
- define the part by negation/comparison ("this is not the …"). State what it
  *is*. (Legitimate scientific negation — "RNA-based control, no protein
  operator" — is fine.)

A second guard, `tools/check_requests.py`, keeps `sourcing/REQUESTS.md` to active
requests only (see [`sourcing/README.md`](../sourcing/README.md)). Enable both as a
local push guard once per clone:

```bash
git config core.hooksPath scripts/hooks   # runs the content + requests guards on push
```

## The website, the format and the code

[`DEVELOPING.md`](../DEVELOPING.md) says how the pieces fit together, how to run the site and how to test it.
[`FORMAT.md`](../FORMAT.md) says what every field of the files means.

## Scope & licensing

Keep parts **lab-agnostic** and generally useful. By contributing you agree to
release your contribution under **CC BY 4.0** (the catalog's license). Only
contribute sequences/annotations you have the right to share.

## Crediting a contributor

When a suggestion or pull request is merged and its author left a name, record it in the same change:

```bash
python tools/contributors.py add --id jdoe --name "Jane Doe" --orcid 0000-0002-1825-0097 \
  --part ColE1 --said "Corrected the copy number, from the 1988 paper." --role did --link <the issue or pull request>
```

`--said` is one plain sentence on what the person did. It is written with the change, not worked out from the
files afterwards, because the files do not show whose idea it was. The contributor sees it and agrees to it;
whoever merges checks that it fits the change and holds no praise. Whose idea it was, and how much an agent did,
is the contributor's word: nobody can verify it, the site says so, and both kinds of credit count the same. "Checked" is
the one word to be strict about: use it only when the contributor names the source and quotes the passage they read. One piece of work on many parts gets one sentence
(repeat `--part`). For work on the website and not on a part, say what of it: `--about search`.

`--role` is the person's part in it. An agent is always named beside the person who answers for its work, never alone:

| `--role` | The person | The page adds |
|---|---|---|
| `did` | did it themselves | nothing |
| `idea` | had the idea or spotted the mistake, and an agent made the change | "Change made by Claude." (`--agent Claude`) |
| `responsible` | let an agent work on its own | "Work done by Claude, under Jane Doe's responsibility." |

The name then shows on the part's page and on a page of its own, and the next release
(`tools/release.py prepare`) adds it to the authors in `CITATION.cff`. List only people who asked for it. If somebody left no name, do not ask for one: merge the change, thank them, and leave it there.
