"""Where everything is: the one place that knows the folders of the repository."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# What people write
PARTS = ROOT / "parts"
STORIES = ROOT / "stories"
DATA = ROOT / "data"
SCHEMA = ROOT / "schema"
CONTRIBUTORS = ROOT / "contributors"

# What runs in the browser
WEBSITE = ROOT / "website"
PAGES = WEBSITE / "pages"            # the pages, their style and scripts
ANNOTATE = WEBSITE / "annotate"      # the annotation page
ASSETS = WEBSITE / "assets"          # made elsewhere and copied here: map viewer, annotation engine, fonts

# What the program makes, not kept in git
BUILT = ROOT / "built"              # the catalog in its other forms: GenBank files, catalog.json, RDF. A release is a copy of it
SITE = ROOT / "site"
