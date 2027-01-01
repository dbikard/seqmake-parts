"""Build the catalog in its other forms, in ``built/``: GenBank files, ``catalog.json``, ``index.json``, ``llms.txt``, RDF.

    plasmidpedia build

Nothing in ``built/`` is kept in git on ``main``. The website offers these files, and each release is a copy of them
(``plasmidpedia release``).
"""
from __future__ import annotations

from plasmidpedia.build import catalog, genbank_files, rdf


def main() -> None:
    genbank_files.main()
    catalog.main()
    rdf.main()
