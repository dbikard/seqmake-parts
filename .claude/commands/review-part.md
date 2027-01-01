---
description: Review the text of parts (description, notes, source, longer page) against schema/review_criteria.json and apply the agreed corrections. Text only - never a name, a sequence, a place or a statement.
argument-hint: <part slug> [more slugs]
allowed-tools: Bash, Read, Write, Workflow
---

Parts: **$ARGUMENTS**. Ask which, if none are given, and do not take the whole catalog at once. @guides/REVIEW.md has the procedure.

1. `plasmidpedia check text --part <slug>` for each.
2. Call the Workflow tool with `name: "review-part"` and the list of slugs as `args`. Save what it returns in a file outside the
   repository.
3. `plasmidpedia apply-review --findings <file>` and read the changes. Set `"apply": false` on a finding whose new text adds
   something that the page or its records do not say.
4. The same with `--write`. Leave out `--include-proposed` and `--accept-review` unless the person asked for them.
5. `plasmidpedia check`.

Report what was corrected, what was refused and why, and the findings that wait for a decision.
