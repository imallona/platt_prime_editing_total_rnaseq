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


def stanza(samples, condition):
    rows = samples[samples["condition_id"] == condition].sort_values("replicate")
    return bth.composite_stanza(condition, rows, "../coverage")


def test_priority_conditions_are_visible(samples):
    assert "visibility full" in stanza(samples, "K700E")
    assert "visibility hide" in stanza(samples, "G915R")


def test_colour_follows_the_consequence(samples):
    for condition, consequence in (("K700E", "missense"),
                                   ("G241ter", "nonsense"),
                                   ("I641I", "synonymous"),
                                   ("chr10", "intergenic")):
        assert f"color {bth.CONSEQUENCE_COLORS[consequence]}" in stanza(
            samples, condition)


def test_two_consequences_never_share_a_colour():
    assert len(set(bth.CONSEQUENCE_COLORS.values())) == len(bth.CONSEQUENCE_COLORS)


def test_unknown_consequence_falls_back(samples):
    assert f"color {bth.OTHER_COLOR}" in stanza(samples, "G915R")


def test_labels_stay_inside_the_ucsc_limits(samples):
    for condition in samples["condition_id"].unique():
        for line in stanza(samples, condition).splitlines():
            stripped = line.strip()
            if stripped.startswith("shortLabel "):
                assert len(stripped[len("shortLabel "):]) <= bth.SHORT_LABEL_MAX
            elif stripped.startswith("longLabel "):
                assert len(stripped[len("longLabel "):]) <= bth.LONG_LABEL_MAX


def test_labels_name_the_variant_and_replicate(samples):
    text = stanza(samples, "K700E")
    assert "shortLabel K700E r1" in text
    assert "d6_K700E_r1," not in text


def test_every_replicate_has_both_strands(samples):
    text = stanza(samples, "K700E")
    for replicate in ("r1", "r2", "r3"):
        sample_id = f"d6_K700E_{replicate}"
        assert f"bigDataUrl ../coverage/{sample_id}.forward.bw" in text
        assert f"bigDataUrl ../coverage/{sample_id}.reverse.bw" in text


def test_reverse_strand_is_drawn_below_the_baseline(samples):
    """Sense and antisense signal must not land in the same pixel."""
    text = stanza(samples, "K700E")
    forward = text.index("d6_K700E_r1_forward")
    reverse = text.index("d6_K700E_r1_reverse")
    assert "negateValues off" in text[forward:reverse]
    assert "negateValues on" in text[reverse:]


def test_every_child_track_names_a_declared_parent(samples):
    text = stanza(samples, "K700E")
    declared = {line.split()[-1] for line in text.splitlines()
                if line.strip().startswith("track ")}
    parents = {line.split()[-1] for line in text.splitlines()
               if line.strip().startswith("parent ")}
    assert parents <= declared | {"K700E"}


def test_qc_flag_reaches_the_track_label(samples):
    flagged = samples.copy()
    flagged.loc[flagged["sample_id"] == "d6_chr10_r1", "qc_flag"] = "low_yield"
    text = bth.composite_stanza(
        "chr10", flagged[flagged["condition_id"] == "chr10"], "../coverage")
    assert "[low_yield]" in text


def test_hub_and_genomes_files(tmp_path):
    bth.write_hub(tmp_path / "hub.txt", "sf3b1", "a@b.org", "short", "long")
    bth.write_genomes(tmp_path / "genomes.txt", "GRCh38")

    hub = (tmp_path / "hub.txt").read_text()
    assert "hub sf3b1" in hub
    assert "genomesFile genomes.txt" in hub
    assert "email a@b.org" in hub

    genomes = (tmp_path / "genomes.txt").read_text()
    assert "genome GRCh38" in genomes
    assert "trackDb GRCh38/trackDb.txt" in genomes


def test_colour_falls_back_by_group_for_an_unlisted_consequence():
    assert bth.condition_color("missense", "edited") == \
        bth.CONSEQUENCE_COLORS["missense"]
    assert bth.condition_color("splice_region", "control") == bth.CONTROL_COLOR
    assert bth.condition_color("splice_region", "edited") == bth.OTHER_COLOR
