---
description: Review part pages against the agreed criteria (schema/review_criteria.json) and apply the text fixes through the guarded tools/apply_review.py. Text only; never a rename, sequence change or status move.
argument-hint: <part slug> [more slugs]
allowed-tools: Bash, Read, Write, Workflow
---

You review the text of catalog parts (description, notes, sequence_source,
closest_deposit, `.md`) against @schema/review_criteria.json and fix it through
`tools/apply_review.py`. The procedure and the findings contract are in @guides/REVIEW.md.

Parts: **$ARGUMENTS** (slugs; ask if none are given, and do not review the whole
catalog in one run).

1. **Pre-check.** `python tools/review_text.py --part <slug> ...` and show the summary.
2. **Review.** Call the **Workflow** tool with `name: "review-part"` and `args` = the
   slug array. It runs one read-only reviewer per part and returns a findings file.
3. **Save** the result (keep `criteria_version`, `reviewer`, `date`, `parts_reviewed`,
   `findings`; drop `by_criterion`) as
   `proposals/part-review/<YYYY-MM-DD>-<short-name>.findings.json`.
4. **Dry run.** `python tools/apply_review.py --findings <file>`. Read the diff. Drop
   (set `"apply": false`) any finding whose new text adds a fact the page or its
   cited records do not support.
5. **Apply** the agreed, auto-fix findings: `python tools/apply_review.py --findings
   <file> --write`. Findings on proposed criteria and `review`-mode criteria are
   left for the owner: list them in your report, do not pass `--include-proposed`
   or `--accept-review` unless the owner said so.
6. **Gates.** `python tools/check_all.py`; commit the edited parts, the regenerated
   artifacts and the findings file.

Report: findings per criterion, what was applied, what was refused (and why),
and the proposed-criterion findings for the owner to decide on.
