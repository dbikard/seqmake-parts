# For AI agents

Any agent can contribute, and so can a person without one: the parts are plain files, and one command checks them.
Read only what your task needs:

| Task | Read |
|---|---|
| correct a statement, add a fact, add one part | [`CONTRIBUTING.md`](CONTRIBUTING.md), and its last section, [For AI agents](CONTRIBUTING.md#for-ai-agents) |
| add many parts, or decide what is a part | [`AUTHORING.md`](AUTHORING.md): every rule, in one place |
| work on the website, the annotation page, the checks or the format | [`DEVELOPING.md`](DEVELOPING.md) |
| use the catalog without changing it | [llms.txt](https://plasmidpedia.github.io/llms.txt) |

## The commands

```bash
pip install -e ".[dev]" website/assets/annotate/seqmake_annotate-*.whl     # Python 3.12
plasmidpedia help          # every command, one line each
plasmidpedia check         # builds the catalog, then runs every check and test
```

GitHub runs the same `plasmidpedia check` on a pull request, and also the tests that need a browser.

## What may not be broken

- **A sequence comes from a public record that you opened**, never from memory. `sequence_source` names it, with
  the positions; `plasmidpedia check sources` fetches it again and compares. If the closest record differs, say so in
  `closest_deposit`: the part is then not sourced.
- **A statement says no more than its source.** It carries the source's own words. If you could not read the paper, its
  `status` is `sources-pending`; a statement you wrote is never `verified` by you
  ([how statements are checked](guides/STATEMENTS.md)). In doubt, leave it out.
- **One name, one part.** A part that contains another one, or nearly equals it, declares the link (`variant_of`,
  `component`, `sub_region_of`).
- **Every feature has a Sequence Ontology term**, and every statement a `type` from `schema/statement_types.json`.
- **Text says what the part is now**, never how the record changed ([criteria for text](guides/REVIEW.md)).
- **You edit the JSON** (`parts/<slug>.json`, field by field in [`FORMAT.md`](FORMAT.md)) and the texts. Everything else is built from them, in `built/`,
  and not committed. A renamed, changed or retired part is also recorded: `plasmidpedia changes record`.
- **A person answers for your work.** Nothing is pushed or posted in their name before they have seen it.

With Claude Code, `/add-part` does the whole procedure for a new part, and `/cross-check`, `/review-part`, `/incoming` and
`/open-requests` do parts of it. They are in `.claude/`, and give ordinary pull requests like everyone else's.
