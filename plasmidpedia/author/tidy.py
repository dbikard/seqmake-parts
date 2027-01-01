"""Write part files in the layout that all of them have: the order of the fields, short lists on one line.

    plasmidpedia tidy            # every part that is not
    plasmidpedia tidy <slug>

Only the layout changes, and empty fields go. A change to a part then shows as that change alone.
"""
from __future__ import annotations

import argparse

from plasmidpedia.parts import part_files, read_file, untidy, write_part


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("slug", nargs="*")
    wanted = ap.parse_args().slug
    for f in untidy(f for f in part_files() if not wanted or f.stem in wanted):
        write_part(read_file(f))
        print(f"tidied {f.name}")
    return 0
