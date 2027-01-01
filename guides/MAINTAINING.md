# Maintaining the catalog

For people who add many parts, merge the work of others, or make a release. For one correction or one part,
[`CONTRIBUTING.md`](../CONTRIBUTING.md) is enough. What a part is, and how it is sourced, described and checked, is in
[`AUTHORING.md`](../AUTHORING.md), and only there.

## Where a part goes

A new part goes in `parts/candidate/`. When it also gets a longer text, `<slug>.md` (Origin, Properties, Use, References), all its
files move to `parts/validated/`. The folder says only that: it does not say how far the part was checked. Each statement says that
for itself ([`CLAIM-MODEL.md`](CLAIM-MODEL.md)).

## Merging a change

Commit the part's JSON together with what `plasmidpedia check` rebuilt. GitHub runs the same command on the pull request,
and fails when a rebuilt file was left out. After merging `main` into a branch, run `plasmidpedia check` again: git keeps one side
of a generated file, and the check rebuilds it from both.

## What a part may not mention

Part content is **lab-agnostic and tool-agnostic** — it describes what a part
*is*. `plasmidpedia check content` enforces this over the canonical `parts/**/*.json`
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

`plasmidpedia setup-git` makes git run this check, and two other quick ones, before every push.

## Releases

A release is a date (`2026.12.31`) listed in `releases.json` and tagged `v2026.12.31` on `main`. Whoever needs the same result
later uses the tag. `data/changes.json` says what was renamed, re-sequenced or retired since the one before.

```bash
plasmidpedia release prepare      # on a branch, then a pull request
plasmidpedia release tag          # on main, once it is merged
```

Tags only: a GitHub Release would also make a Zenodo deposit. A tag is never moved. `releases.json` stays at the top of
the repository, where the annotation engine reads it.

## From time to time

These look things up on the network, so no automatic check runs them:

| Command | When | What it does |
|---|---|---|
| `plasmidpedia check sources` | after many new parts | fetches each cited deposit and looks for the sequence in it |
| `plasmidpedia check references` | after many new parts | compares each reference with PubMed and Crossref; `--write` corrects it |
| `plasmidpedia check story-quotes` | after new stories | looks for each quote in its source |
| `plasmidpedia gaps` | looking for work | facts that a part lacks and similar parts have |
| `plasmidpedia build named-proteins` | after new fluorescent proteins | published relatives of ours, for the names on the annotation page |
| `plasmidpedia build swissprot` | a new Swiss-Prot release | the files behind "Find this protein", kept on the branch `proteins` |
| `plasmidpedia vendor-engine` | a new version of the annotation engine | copies it into `website/assets/annotate/` |

GitHub imports the UniProt features again each month, puts what changed on the branch `data/uniprot-refresh` and opens an issue: read
the changes, then open the pull request.

## License

Parts and texts are under **CC BY 4.0**. Only contribute sequences and annotations you have the right to share.

## Crediting a contributor

When a suggestion or pull request is merged and its author left a name, record it in the same change:

```bash
plasmidpedia credit add --id jdoe --name "Jane Doe" --orcid 0000-0002-1825-0097 \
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
(`plasmidpedia release prepare`) adds it to the authors in `CITATION.cff`. List only people who asked for it. If somebody left no name, do not ask for one: merge the change, thank them, and leave it there.
