# Plasmidpedia, as released

The built catalog: each commit of this branch is one release, with its tag. Nobody edits these files; they are made from
what people write on the branch `main`, by `plasmidpedia release`.

| File | What it is |
|---|---|
| `parts/<slug>.gb`, `parts/<slug>.json` | each part, as GenBank and with everything we know of it (`FORMAT.md`) |
| `parts/<slug>.md` | a longer text, for some parts |
| `catalog.json`, `index.json` | all parts in one file, and a short entry for each |
| `catalog.ttl`, `catalog.jsonld`, `vocabulary.ttl` | the same as RDF |
| `changes.json` | parts renamed, changed or withdrawn, and in which release |

Website: https://plasmidpedia.github.io. Licence: CC BY 4.0.
