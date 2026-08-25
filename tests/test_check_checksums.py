"""Tests for check_checksums.py.

Covers a file that changed, a file that is absent, a name with no baseline row,
and the size comparison used for files too large to hash.
"""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import check_checksums as cc  # noqa: E402

CONTENT = "one\ttwo\nthree\tfour\n"
# Stands in for a baseline hash in the cases where the file is absent.
DIGEST = "6ff7be1eb6c8d9b3bd0a4c1c4a1a3b6f"


def write_baseline(directory, rows):
    path = directory / "baseline.tsv"
    lines = ["# recorded for the test", "name\tmd5\tsize\trecorded"]
    lines += ["\t".join(row) for row in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def write_input(directory, content=CONTENT):
    path = directory / "input.tsv"
    path.write_text(content)
    return path


def test_matching_file_reports_match(tmp_path):
    target = write_input(tmp_path)
    baseline = write_baseline(
        tmp_path, [("thing", cc.md5(target), "", "2026-08-25")])
    row = cc.check("thing", str(target), cc.read_baseline(baseline))
    assert row["status"] == cc.MATCH


def test_one_changed_byte_is_caught(tmp_path):
    target = write_input(tmp_path)
    baseline = write_baseline(
        tmp_path, [("thing", cc.md5(target), "", "2026-08-25")])
    target.write_text(CONTENT.replace("four", "five"))
    row = cc.check("thing", str(target), cc.read_baseline(baseline))
    assert row["status"] == cc.CHANGED
    assert row["observed"] != row["expected"]


def test_missing_file_is_not_a_silent_match(tmp_path):
    baseline = write_baseline(tmp_path, [("thing", DIGEST, "", "2026-08-25")])
    row = cc.check("thing", str(tmp_path / "absent.tsv"),
                   cc.read_baseline(baseline))
    assert row["status"] == cc.MISSING


def test_a_name_with_no_baseline_row_says_so(tmp_path):
    target = write_input(tmp_path)
    baseline = write_baseline(tmp_path, [("other", DIGEST, "", "2026-08-25")])
    row = cc.check("thing", str(target), cc.read_baseline(baseline))
    assert row["status"] == cc.UNCHECKED


def test_a_row_with_only_a_size_is_compared_on_size(tmp_path):
    target = write_input(tmp_path)
    size = str(target.stat().st_size)
    baseline = write_baseline(tmp_path, [("big", "", size, "2026-08-25")])
    assert cc.check("big", str(target), cc.read_baseline(baseline))["status"] \
        == cc.MATCH
    # Same length, different content. The size comparison does not catch it.
    target.write_text(CONTENT.replace("four", "fivx"))
    assert cc.check("big", str(target), cc.read_baseline(baseline))["status"] \
        == cc.MATCH
    target.write_text(CONTENT + "extra\n")
    assert cc.check("big", str(target), cc.read_baseline(baseline))["status"] \
        == cc.CHANGED


def test_main_writes_a_row_per_file_and_warns(tmp_path, capsys):
    target = write_input(tmp_path)
    baseline = write_baseline(
        tmp_path, [("thing", cc.md5(target), "", "2026-08-25"),
                   ("gone", DIGEST, "", "2026-08-25")])
    target.write_text(CONTENT.replace("one", "ONE"))
    output = tmp_path / "status.tsv"
    cc.main(["--baseline", str(baseline), "--output", str(output),
             "--file", f"thing={target}",
             "--file", f"gone={tmp_path / 'absent.tsv'}"])
    table = pd.read_table(output)
    assert list(table["name"]) == ["thing", "gone"]
    assert sorted(table["status"]) == [cc.CHANGED, cc.MISSING]
    printed = capsys.readouterr().out
    assert "WARNING" in printed
    assert "2 of 2 inputs differ" in printed


def test_main_stays_quiet_when_everything_matches(tmp_path, capsys):
    target = write_input(tmp_path)
    baseline = write_baseline(
        tmp_path, [("thing", cc.md5(target), "", "2026-08-25")])
    cc.main(["--baseline", str(baseline), "--output", str(tmp_path / "s.tsv"),
             "--file", f"thing={target}"])
    assert "WARNING" not in capsys.readouterr().out


def test_the_shipped_baseline_parses_and_names_are_unique():
    baseline = cc.read_baseline(ROOT / "config" / "single_cell_checksums.tsv")
    assert baseline.index.is_unique
    # Every row carries one of the two comparisons and a date.
    assert ((baseline["md5"] != "") | (baseline["size"] != "")).all()
    assert (baseline["recorded"] != "").all()
