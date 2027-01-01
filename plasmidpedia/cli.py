"""The command ``plasmidpedia``: every script of the project, by what it is for.

Each command is the ``main()`` of one module, which reads its own options (``plasmidpedia new --help``).
A new script needs a line here; ``tests/test_cli.py`` checks that none is missing.
"""
from __future__ import annotations

import importlib
import sys

GROUPS: dict[str, dict[str, tuple[str, str]]] = {
    "Every day": {
        "check": ("check.everything", "rebuild what is generated, then run every check and test"),
        "site": ("website.site", "build the website in site/; --serve shows it in your browser"),
        "new": ("author.new_part", "a new part's file, ready to fill in"),
    },
    "Write or change a part": {
        "facts": ("website.filters", "which facts the parts state; --missing color lists the parts without one"),
        "find-source": ("sources.finder", "the oldest good deposit that holds a sequence"),
        "overlap": ("author.overlap", "what a sequence shares with the parts we have"),
        "uniprot": ("author.uniprot", "domains and active sites of a protein, from UniProt"),
        "promoter-boxes": ("author.promoter_boxes", "the -35 and -10 boxes of a promoter, by fixed criteria"),
        "variants": ("author.variants", "the changes that make a part a variant of another"),
        "gaps": ("author.completeness", "facts a part lacks and similar parts have"),
        "retire": ("author.retire", "withdraw a part, keeping its address"),
        "changes": ("author.changes", "record renamed, changed and retired parts in data/changes.json"),
        "credit": ("model.contributors", "who contributed what"),
    },
    "Look things up (these use the network, or your own files)": {
        "papers": ("sources.papers", "your own library of papers, to check statements against"),
        "sequences": ("sources.sequences", "your own library of plasmid maps that are not public"),
        "addgene": ("sources.addgene", "search and fetch Addgene plasmids (needs a token)"),
        "blast": ("sources.blast", "find the deposits that hold a sequence, through NCBI BLAST"),
    },
    "Check one thing": {
        "check schema": ("check.schema", "every part follows the schema"),
        "check library": ("check.library", "names are unique, overlaps declared, sequences sourced"),
        "check descriptions": ("check.descriptions", "descriptions are written for a person"),
        "check content": ("check.content", "wording and stray content"),
        "check links": ("check.links", "links between Markdown files"),
        "check key-facts": ("model.key_facts", "the facts a part is chosen by: inducer, copy number, colors"),
        "check source-text": ("website.source_text", "what a part page says first about its source"),
        "check text": ("check.text", "a first look at the text of parts"),
        "check wanted-papers": ("check.wanted_papers", "your own list of wanted papers"),
        "check annotations": ("check.annotation_page", "what the annotation page says about your plasmids, before and after a change"),
        "check sources": ("check.sources", "the cited deposit contains the part's sequence (network)"),
        "check references": ("check.references", "title, authors, year and DOI of each reference; --write corrects them (network)"),
        "check story-quotes": ("check.story_quotes", "the quotes in the stories, looked up in their sources (network)"),
    },
    "Build one thing": {
        "build genbank": ("build.genbank_files", "each part's GenBank file, from its JSON"),
        "build format": ("build.format", "FORMAT.md, from the schema"),
        "build catalog": ("build.catalog", "catalog.json, index.json, llms.txt"),
        "build rdf": ("build.rdf", "catalog.ttl, catalog.jsonld, vocabulary.ttl"),
        "build readme": ("build.readme", "the numbers in the README"),
        "build cited-papers": ("build.cited_papers", "data/papers.json: the papers behind the facts on origins"),
        "build named-proteins": ("build.named_proteins", "data/named_proteins.json: published relatives of our fluorescent proteins"),
        "build logo": ("website.logo", "the logo"),
        "build swissprot": ("website.swissprot", "the Swiss-Prot files behind \"Find this protein\""),
    },
    "Apply what an agent or a reviewer found": {
        "merge-part": ("author.merge_part", "a proposed part, into the existing one"),
        "apply-cross-check": ("author.apply_cross_check", "the outcome of checking statements against their sources"),
        "apply-review": ("author.apply_review", "the corrections of a text review"),
    },
    "Maintainers": {
        "release": ("maintain.release", "a release of the catalog"),
        "vendor-engine": ("maintain.vendor_engine", "a new version of the annotation engine"),
        "setup-git": ("maintain.setup_git", "git settings, once after cloning"),
    },
}
COMMANDS = {name: entry for group in GROUPS.values() for name, entry in group.items()}


def overview() -> str:
    wide = max(map(len, COMMANDS)) + 2
    return "plasmidpedia <command> [options]\n" + "".join(
        f"\n{title}\n" + "".join(f"  {name:{wide}}{told}\n" for name, (_, told) in group.items())
        for title, group in GROUPS.items()) + "\nplasmidpedia <command> --help says more about one.\n"


def main() -> int:
    words = sys.argv[1:]
    if not words or words[0] in ("help", "-h", "--help"):
        print(overview(), end="")
        return 0
    name = next((n for n in (" ".join(words[:2]), words[0]) if n in COMMANDS), None)
    if name is None or (name == "check" and words[1:2] and not words[1].startswith("-")):
        print(f"no command {' '.join(words[:2])!r}; `plasmidpedia help` lists them", file=sys.stderr)
        return 2
    sys.argv = [f"plasmidpedia {name}", *words[len(name.split()):]]
    return importlib.import_module("plasmidpedia." + COMMANDS[name][0]).main() or 0
