---
description: Open in the browser the papers that statements still need to be checked against, so that a person can read them through their own access.
argument-hint: [--all] (every cited paper we do not hold, not only those on the list)
allowed-tools: Bash
---

1. `plasmidpedia papers requests` lists the wanted papers and what each is for. With `--urls` it gives their addresses only,
   and with `--urls --all` those of every paper that a statement cites and we do not hold.
2. Say how many there are and what they are for. Ask before you open more than eight.
3. Open each address with the first of these that works: `wslview`, `cmd.exe /c start "" "<address>"`, `open`, `xdg-open`. If
   none does, print the addresses.
4. Tell the person to put what they download into `sourcing/incoming/` and to run `/incoming`.
