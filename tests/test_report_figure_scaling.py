"""Figures whose panel count comes from the data size their height from it too.

A height fixed for one run's panel count squashes the next run's panels, and the
report still renders, so nothing catches it except looking at the figure. These
are the chunks whose panels or rows are one per edit, per programme, per pair or
per condition.

The check is on the chunk header rather than on the rendered figure, since
rendering needs the cluster's data.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "workflow" / "report"

# report file -> chunk labels whose height has to grow with the data.
SCALED = {
    "cryptic_acceptors.Rmd": ["shift", "logo-cryptic-bits", "logo-cryptic-prob",
                              "distance-against-noise", "cluster"],
    "cnmf_programs.Rmd": ["spread-figure", "fitness-figure", "bulk-figure",
                          "sc-bulk-figure", "sc-bulk-scatter", "splicing-figure",
                          "splicing-scatter"],
    "uv_cll_comparison.Rmd": ["liftover-figure", "genotype-figure"],
    "splicing_calibration.Rmd": ["counts", "false-rate", "cstat-tradeoff"],
    "splicing_sashimi.Rmd": ["competing"],
}

HELPERS = ("panel_height", "row_height")


def chunk_header(text, label):
    match = re.search(r"^```\{r " + re.escape(label) + r"(,[^}]*)?\}$", text,
                      re.M)
    return match.group(0) if match else None


CASES = [(report, label) for report, labels in SCALED.items()
         for label in labels]


def test_the_helpers_are_defined_where_every_report_sources_them():
    theme = (REPORTS / "theme.R").read_text()
    for helper in HELPERS:
        assert f"{helper} <- function" in theme


@pytest.mark.parametrize("report,label", CASES,
                         ids=[f"{r.split('.')[0]}:{c}" for r, c in CASES])
def test_the_height_is_computed_from_the_data(report, label):
    header = chunk_header((REPORTS / report).read_text(), label)
    assert header is not None, f"{report} has no chunk named {label}"
    assert "fig.height" in header, header
    assert any(helper in header for helper in HELPERS), header


def test_a_helper_never_returns_less_than_its_minimum():
    """Read off theme.R rather than run R: the floors are the readable part."""
    theme = (REPORTS / "theme.R").read_text()
    assert "max(minimum," in theme
    assert theme.count("max(minimum,") == len(HELPERS)
