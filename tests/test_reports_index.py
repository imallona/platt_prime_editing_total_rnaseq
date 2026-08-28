"""Tests for build_reports_index.py."""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import build_reports_index as bi  # noqa: E402

METADATA = ROOT / "config" / "reports.tsv"


@pytest.fixture
def metadata():
    return pd.read_csv(METADATA, sep="\t", comment="#")


def test_every_metadata_row_names_a_report_rule(metadata):
    """A row whose html no rule writes would link to nothing."""
    produced = set()
    for path in (ROOT / "workflow" / "rules").glob("*.smk"):
        text = path.read_text()
        for name in metadata["report"]:
            if f'"{name}"' in text:
                produced.add(name)
    missing = sorted(set(metadata["report"]) - produced)
    assert not missing, f"in config/reports.tsv, written by no rule: {missing}"


def test_only_built_reports_are_linked(metadata, tmp_path):
    built = ["alignment_qc.html", "multiqc.html"]
    for name in built:
        (tmp_path / name).write_text("x")
    known = bi.rows_to_render(metadata, built)
    page = bi.render(known, [str(tmp_path / n) for n in built], "abc123")
    assert "alignment_qc.html" in page
    assert "cnmf_programs.html" not in page


def test_a_report_without_a_row_is_listed_as_ungrouped(metadata, tmp_path):
    (tmp_path / "surprise.html").write_text("x")
    known = bi.rows_to_render(metadata, ["surprise.html"])
    assert known["group"].tolist() == ["Ungrouped"]
    page = bi.render(known, [str(tmp_path / "surprise.html")], "abc123")
    assert "surprise.html" in page


def test_groups_keep_the_order_of_the_file(metadata, tmp_path):
    present = metadata["report"].tolist()
    for name in present:
        (tmp_path / name).write_text("x")
    known = bi.rows_to_render(metadata, present)
    page = bi.render(known, [str(tmp_path / n) for n in present], "abc123")
    positions = [page.index(f"<h2>{group}")
                 for group in metadata["group"].drop_duplicates()]
    assert positions == sorted(positions)


def test_a_title_with_markup_is_escaped(tmp_path):
    (tmp_path / "x.html").write_text("x")
    known = pd.DataFrame({"report": ["x.html"], "group": ["G"],
                          "title": ["<script>"], "description": [""]})
    page = bi.render(known, [str(tmp_path / "x.html")], "abc123")
    assert "<script>" not in page
    assert "&lt;script&gt;" in page
