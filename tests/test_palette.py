"""The shared palette covers every category the tables contain.

A category with no entry is drawn in the fallback colour, or shares one with
another category. Nothing fails; the figure is just wrong.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import build_track_hub as bth  # noqa: E402

PALETTE = ROOT / "config" / "palette.tsv"
CONDITIONS = ROOT / "config" / "conditions.tsv"


@pytest.fixture
def palette():
    return bth.read_palette(PALETTE)


@pytest.fixture
def conditions():
    return pd.read_table(CONDITIONS, dtype=str)


def test_every_condition_has_its_own_colour(palette, conditions):
    missing = set(conditions["condition_id"]) - set(palette["condition"])
    assert not missing, f"no palette entry for {sorted(missing)}"


def test_every_consequence_and_group_has_a_colour(palette, conditions):
    assert not set(conditions["consequence"]) - set(palette["consequence"])
    assert not set(conditions["group"]) - set(palette["group"])


def test_condition_colours_are_distinct(palette):
    values = list(palette["condition"].values())
    assert len(set(values)) == len(values)


def data_rows():
    return [line.split("\t") for line in PALETTE.read_text().splitlines()
            if not line.startswith("#")][1:]


def test_no_scope_names_a_key_twice():
    keys = [(row[0], row[1]) for row in data_rows()]
    assert len(set(keys)) == len(keys)


def test_every_value_is_a_six_digit_hex():
    bad = [row for row in data_rows() if not re.fullmatch(r"#[0-9a-f]{6}", row[2])]
    assert not bad, f"not lowercase six digit hex: {bad}"


def test_the_hex_survives_the_comment_lines(palette):
    # A comment character would truncate every value, since the hex starts with
    # the same one.
    assert palette["condition"]["K700E"] == "204,0,0"


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs R")
def test_the_r_loader_reads_the_same_values():
    script = (
        f'source("{ROOT}/workflow/report/palette.R");'
        f'p <- read_palette("{PALETTE}");'
        'v <- palette_scope(p, "condition");'
        'cat(v[["K700E"]], palette_fallback(p))'
    )
    out = subprocess.run(["Rscript", "-e", script], capture_output=True,
                         text=True, check=True).stdout.split()
    assert out == ["#cc0000", "#660099"]
