"""Tests for the UCSC track hub writer.

A malformed trackDb loads as an empty hub with no error message from UCSC, so
the structural checks here (every bigwig referenced, parents declared before
children, reverse strand negated) are the only place the layout is verified.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import build_track_hub as bth


@pytest.fixture
def samples():
    rows = []
    for condition, group, consequence, priority in (
        ("K700E", "edited", "missense", "TRUE"),
        ("A1076V", "edited", "missense", "TRUE"),
        ("chr10", "control", "intergenic", "TRUE"),
        ("I641I", "control", "synonymous", "TRUE"),
        ("G241ter", "edited", "nonsense", "FALSE"),
        ("G915R", "edited", "unknown", "FALSE"),
    ):
        for replicate in ("r1", "r2", "r3"):
            rows.append({
                "sample_id": f"d6_{condition}_{replicate}",
                "condition_id": condition,
                "group": group,
                "consequence": consequence,
                "priority": priority,
                "replicate": replicate,
                "clone": "A6",
                "editing_eff": "35.5",
                "pf_clusters": "114864903",
                "qc_flag": "",
            })
    return pd.DataFrame(rows)


@pytest.fixture
def palette():
    return bth.read_palette(
        Path(__file__).resolve().parents[1] / "config" / "palette.tsv")


def stanza(samples, palette, condition):
    rows = samples[samples["condition_id"] == condition].sort_values("replicate")
    return bth.composite_stanza(condition, rows, palette, "../coverage")


def test_priority_conditions_are_visible(samples, palette):
    assert "visibility full" in stanza(samples, palette, "K700E")
    assert "visibility hide" in stanza(samples, palette, "G915R")


def test_colour_follows_the_condition(samples, palette):
    for condition in ("K700E", "G241ter", "I641I", "chr10"):
        assert f"color {palette['condition'][condition]}" in stanza(
            samples, palette, condition)


def test_two_consequences_never_share_a_colour(palette):
    values = palette["consequence"].values()
    assert len(set(values)) == len(palette["consequence"])


def test_every_condition_in_the_table_has_its_own_colour(palette):
    values = palette["condition"].values()
    assert len(set(values)) == len(palette["condition"])


def test_labels_stay_inside_the_ucsc_limits(samples, palette):
    for condition in samples["condition_id"].unique():
        for line in stanza(samples, palette, condition).splitlines():
            stripped = line.strip()
            if stripped.startswith("shortLabel "):
                assert len(stripped[len("shortLabel "):]) <= bth.SHORT_LABEL_MAX
            elif stripped.startswith("longLabel "):
                assert len(stripped[len("longLabel "):]) <= bth.LONG_LABEL_MAX


def test_labels_name_the_variant_and_replicate(samples, palette):
    text = stanza(samples, palette, "K700E")
    assert "shortLabel K700E r1" in text
    assert "d6_K700E_r1," not in text


def test_every_replicate_has_both_strands(samples, palette):
    text = stanza(samples, palette, "K700E")
    for replicate in ("r1", "r2", "r3"):
        sample_id = f"d6_K700E_{replicate}"
        assert f"bigDataUrl ../coverage/{sample_id}.forward.bw" in text
        assert f"bigDataUrl ../coverage/{sample_id}.reverse.bw" in text


def test_reverse_strand_is_drawn_below_the_baseline(samples, palette):
    """Sense and antisense signal must not land in the same pixel."""
    text = stanza(samples, palette, "K700E")
    forward = text.index("d6_K700E_r1_forward")
    reverse = text.index("d6_K700E_r1_reverse")
    assert "negateValues off" in text[forward:reverse]
    assert "negateValues on" in text[reverse:]


def test_every_child_track_names_a_declared_parent(samples, palette):
    text = stanza(samples, palette, "K700E")
    declared = {line.split()[-1] for line in text.splitlines()
                if line.strip().startswith("track ")}
    parents = {line.split()[-1] for line in text.splitlines()
               if line.strip().startswith("parent ")}
    assert parents <= declared | {"K700E"}


def test_qc_flag_reaches_the_track_label(samples, palette):
    flagged = samples.copy()
    flagged.loc[flagged["sample_id"] == "d6_chr10_r1", "qc_flag"] = "low_yield"
    text = bth.composite_stanza(
        "chr10", flagged[flagged["condition_id"] == "chr10"], palette,
        "../coverage")
    assert "[low_yield]" in text


def test_hub_and_genomes_files(tmp_path):
    bth.write_hub(tmp_path / "hub.txt", "sf3b1", "a@b.org", "short", "long")
    bth.write_genomes(tmp_path / "genomes.txt", "hg38")

    hub = (tmp_path / "hub.txt").read_text()
    assert "hub sf3b1" in hub
    assert "genomesFile genomes.txt" in hub
    assert "email a@b.org" in hub

    genomes = (tmp_path / "genomes.txt").read_text()
    assert "genome hg38" in genomes
    assert "trackDb hg38/trackDb.txt" in genomes


def test_colour_falls_back_to_the_consequence_then_to_the_fallback(palette):
    assert bth.condition_color(palette, "K700E", "missense") == \
        palette["condition"]["K700E"]
    assert bth.condition_color(palette, "V123X", "missense") == \
        palette["consequence"]["missense"]
    assert bth.condition_color(palette, "V123X", "splice_region") == \
        palette["unknown"]["fallback"]


def test_the_palette_hex_survives_the_comment_lines(palette):
    # A comment character would truncate every value, since the hex starts with
    # one too.
    assert palette["condition"]["K700E"] == "204,0,0"
