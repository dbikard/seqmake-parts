import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
from release import next_version, stamp  # noqa: E402


def test_next_version_is_calendar_with_same_day_suffix():
    assert next_version("2026-12-03", []) == "2026.12.03"
    assert next_version("2026-12-03", ["2026.12.03"]) == "2026.12.03.1"
    assert next_version("2026-12-03", ["2026.12.03", "2026.12.03.1"]) == "2026.12.03.2"


def test_stamp_only_unreleased_changes():
    log = [{"slug": "a", "release": "2026.11.30"}, {"slug": "b"}, {"slug": "c", "release": None}]
    assert stamp(log, "2026.12.03") == 2
    assert [e["release"] for e in log] == ["2026.11.30", "2026.12.03", "2026.12.03"]


def test_vkey_orders_calendar_versions():
    from release import _vkey
    vs = ["2026.12.03.1", "2026.12.02", "2026.12.03"]
    assert sorted(vs, key=_vkey) == ["2026.12.02", "2026.12.03", "2026.12.03.1"]
