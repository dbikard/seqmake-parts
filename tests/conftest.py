"""The tests read the built catalog."""
import pytest

from plasmidpedia.paths import BUILT


def pytest_sessionstart(session):
    if not (BUILT / "catalog.json").exists():
        pytest.exit("the tests read the built catalog: run plasmidpedia build first, or plasmidpedia check, which does both", returncode=2)
