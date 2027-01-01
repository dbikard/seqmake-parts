"""The restriction sites of short cloning sites, as the engine's own scan finds them.

For the pages of the multiple cloning sites (part_page.py calls it): the enzymes that cut
the part once and recognize six or more fixed bases, which are the ones people clone with.

Usage:  PYTHONPATH=<the engine wheel> python plasmidpedia/website/cut_sites.py < {"slug": "SEQUENCE"} > {"slug": [site, ...]}
"""
from __future__ import annotations

import json
import re
import sys
from dataclasses import asdict


def sites(seq: str) -> list[dict]:
    from seqmake.annotate.restriction_scan import get_neb_enzymes, scan_restriction_sites
    # the scan writes the end of the sequence as 0, as on a circle, and gives enzymes of one site in no fixed order
    found = [{**asdict(h), "recognition_end": h.recognition_end or len(seq)} for h in scan_restriction_sites(seq.upper(), get_neb_enzymes(), "linear")
            if h.n_cuts == 1 and re.fullmatch(r"[ACGT]{6,}", h.recognition_seq)]
    return sorted(found, key=lambda s: (s["recognition_start"], s["enzyme"]))


if __name__ == "__main__":
    json.dump({slug: sites(seq) for slug, seq in json.load(sys.stdin).items()}, sys.stdout)
