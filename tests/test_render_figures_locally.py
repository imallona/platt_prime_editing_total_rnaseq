"""The local render script sets every parameter agreed_figures.Rmd declares.

A parameter left out falls back to the Rmd default, a path relative to a
results tree that is not there, and the panel silently becomes a placeholder.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RMD = ROOT / "workflow" / "report" / "agreed_figures.Rmd"
SCRIPT = ROOT / "workflow" / "scripts" / "render_figures_locally.R"


def rmd_parameters():
    block = RMD.read_text().split("params:", 1)[1].split("\n---", 1)[0]
    return [name for name in re.findall(r"^  (\w+):", block, re.M)]


def script_parameters():
    body = SCRIPT.read_text().split("params = list(", 1)[1]
    return re.findall(r"^    (\w+) =", body, re.M)


def test_every_rmd_parameter_is_set():
    assert set(rmd_parameters()) - set(script_parameters()) == set()


def test_no_parameter_the_rmd_does_not_know():
    assert set(script_parameters()) - set(rmd_parameters()) == set()


def test_the_page_sizes_are_written_down():
    header = SCRIPT.read_text().split("option <- function", 1)[0]
    for size in ("180 x 172.5", "180 x 214", "210 x 178.7", "210 x 297"):
        assert size in header
