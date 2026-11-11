"""Tests for build_reports_index.py."""

import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import build_reports_index as bi  # noqa: E402

METADATA = ROOT / "config" / "reports.tsv"


@pytest.fixture
def metadata():
    return pd.read_csv(METADATA, sep="\t", comment="#")


@pytest.fixture
def built_rows(metadata):
    """The rows this workflow writes; a URL row is linked, not built."""
    return metadata[~metadata["report"].map(bi.is_external)]


def test_every_metadata_row_names_a_report_rule(built_rows):
    """A row whose html no rule writes would link to nothing."""
    produced = set()
    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    for path in (ROOT / "workflow" / "rules").glob("*.smk"):
        text = path.read_text()
        # The MOFA reports are named after the fits in the config.
        if '"{fit}.html"' in text:
            produced.update(fit + ".html" for fit in config["expression"]["mofa"]["fits"])
        for name in built_rows["report"]:
            if f'"{name}"' in text:
                produced.add(name)
    missing = sorted(set(built_rows["report"]) - produced)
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
    built = known[~known["report"].map(bi.is_external)]
    assert built["group"].tolist() == ["Ungrouped"]
    page = bi.render(known, [str(tmp_path / "surprise.html")], "abc123")
    assert "surprise.html" in page


def test_an_external_row_is_linked_without_being_built(metadata, tmp_path):
    """The screen reanalysis lives on the group server, not in this run."""
    external = metadata[metadata["report"].map(bi.is_external)]
    assert not external.empty, "no URL row in config/reports.tsv"
    known = bi.rows_to_render(metadata, [])
    page = bi.render(known, [], "abc123")
    for url in external["report"]:
        assert url in page
    assert "elsewhere, not built here" in page


def test_groups_keep_the_order_of_the_file(metadata, built_rows, tmp_path):
    present = built_rows["report"].tolist()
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


def test_only_the_figure_reports_are_released(metadata, built_rows, tmp_path):
    present = built_rows["report"].tolist()
    for name in present:
        (tmp_path / name).write_text("x")
    known = bi.rows_to_render(metadata, present)
    page = bi.render(known, [str(tmp_path / n) for n in present], "abc123")
    assert page.count("(released)") == 2
    assert "Assembled figures</a> <span class='released'>" in page
    assert "Agreed figures</a> <span class='released'>" in page
    assert page.count("(controlled)") == len(known) - 2
