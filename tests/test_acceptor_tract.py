"""The tract features and the test against the background, on planted data.

The faults this guards against are silent: a window anchored on the wrong base,
which puts every feature off the tract; the event's own second acceptor counted
as a competing AG, which every A3SS event has by construction; and a background
that differs from the called events in coverage rather than in sequence.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import acceptor_tract as at  # noqa: E402

UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN = 50, 3, 25, 40, 5


def window(intron, exon="GTA"):
    """A window of the shape the extractor returns: intron then first exon bases."""
    assert len(intron) == UPSTREAM
    return intron + exon


def test_features_read_the_tract_between_the_margins():
    # 40 upstream bases of pyrimidines, then a purine run, then the AG.
    intron = "A" * 10 + "C" * 33 + "GGG" + "TT" + "AG"
    out = at.features(window(intron), UPSTREAM, NEAR, FAR, MARGIN)
    # The far window is positions -40 to -6, here 33 C and the first two G.
    assert out["pyrimidine_fraction_far"] == pytest.approx(33 / 35)
    assert out["purine_interruptions"] == 2
    assert out["longest_pyrimidine_run"] == 33
    # The near window is -25 to -6, here 18 C and the same two G.
    assert out["pyrimidine_fraction_near"] == pytest.approx(18 / 20)


def test_a_competing_ag_is_measured_from_the_acceptor():
    intron = "C" * 20 + "AG" + "T" * 26 + "AG"
    out = at.features(window(intron), UPSTREAM, NEAR, FAR, MARGIN)
    assert out["ag_free_nt"] == 26


def test_the_events_own_second_acceptor_is_not_a_competing_ag():
    # The partner acceptor sits 28 nt upstream, which is the AG planted here.
    intron = "C" * 20 + "AG" + "T" * 26 + "AG"
    kept = at.features(window(intron), UPSTREAM, NEAR, FAR, MARGIN, skip=28)
    # With that one skipped there is no other AG in the window, so the floor.
    assert kept["ag_free_nt"] == UPSTREAM - 2


def test_no_competing_ag_returns_the_window_length():
    intron = "C" * 48 + "AG"
    out = at.features(window(intron), UPSTREAM, NEAR, FAR, MARGIN)
    assert out["ag_free_nt"] == UPSTREAM - 2


def mats_table():
    """Four A3SS events on both strands, two used long in the controls."""
    return pd.DataFrame({
        "ID": [1, 2, 3, 4],
        "chr": ["chr1", "chr1", "chr2", "chr2"],
        "strand": ["+", "-", "+", "-"],
        "longExonStart_0base": [1000, 2000, 3000, 4000],
        "longExonEnd": [1100, 2100, 3100, 4100],
        "shortES": [1020, 2000, 3020, 4000],
        "shortEE": [1100, 2080, 3100, 4080],
        "flankingES": [500, 2500, 2500, 4500],
        "flankingEE": [600, 2600, 2600, 4600],
        "IncLevel1": ["0.9", "0.1", "0.9", "0.1"],
        "IncLevel2": ["0.8,0.9", "0.1,0.2", "0.8,0.9", "0.1,0.2"],
        "IncLevelDifference": [0.2, -0.2, 0.2, -0.2],
        "informative": [100, 100, 100, 100],
    })


def test_the_scored_acceptor_is_the_one_the_controls_use():
    table = mats_table()
    rows = at.site_rows(table, "E_vs_c", set(), UPSTREAM, DOWNSTREAM)
    by = rows.set_index("event_id")
    # Control PSI 0.85 means the long form, whose acceptor on the plus strand
    # is the long exon start and on the minus strand the long exon end - 1.
    assert by.loc["1", "form"] == "long"
    assert by.loc["1", "anchor"] == 1000
    assert by.loc["2", "form"] == "short"
    assert by.loc["2", "anchor"] == 2079
    # A short anchor has the long acceptor upstream of it, a partner to skip.
    assert np.isnan(by.loc["1", "partner_offset"])
    assert by.loc["2", "partner_offset"] == 20


def test_windows_are_named_once_per_genomic_interval():
    table = mats_table()
    rows = at.site_rows(table, "E_vs_c", set(), UPSTREAM, DOWNSTREAM)
    other = at.site_rows(table, "F_vs_c", set(), UPSTREAM, DOWNSTREAM)
    both = pd.concat([rows, other], ignore_index=True)
    assert len(at.bed(both)) == len(rows)


def sites_and_sequences(called_tract, background_tract, n=30):
    """Sites of one contrast with the sequence planted per group."""
    rows, sequences = [], {}
    for index in range(2 * n):
        called = index < n
        name = f"chr1:{index}-{index + 53}+"
        intron = (called_tract if called else background_tract) * 50
        sequences[name] = window(intron[:UPSTREAM - 2] + "AG")
        rows.append({"contrast": "E_vs_c", "event_id": str(index),
                     "event_key": name, "window": name, "chrom": "chr1",
                     "strand": "+", "anchor": index, "form": "long",
                     "partner_offset": np.nan, "control_psi": 0.9,
                     "delta_psi": 0.2, "informative": 100 + index,
                     "called": called})
    return pd.DataFrame(rows), sequences


def test_a_tract_difference_is_found_and_signed():
    sites, sequences = sites_and_sequences("A", "C")
    table, rate = at.annotate(sites, sequences, UPSTREAM, DOWNSTREAM,
                              NEAR, FAR, MARGIN)
    assert rate == 1.0
    summary = at.summarise(table, draws=200, seed=1, bins=5)
    row = summary[(summary["feature"] == "pyrimidine_fraction_far")
                  & (summary["background"] == "all")].iloc[0]
    # Purine tracts called, pyrimidine tracts not: the effect is negative.
    assert row["rank_biserial"] == pytest.approx(-1.0)
    assert row["p_permutation"] < 0.01
    assert row["median_difference"] == pytest.approx(-1.0)


def test_no_difference_gives_no_effect():
    sites, sequences = sites_and_sequences("C", "C")
    table, _ = at.annotate(sites, sequences, UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN)
    summary = at.summarise(table, draws=200, seed=1, bins=5)
    row = summary[(summary["feature"] == "pyrimidine_fraction_far")
                  & (summary["background"] == "all")].iloc[0]
    assert row["rank_biserial"] == pytest.approx(0.0)
    assert row["p_permutation"] > 0.5


def test_an_anchor_off_the_acceptor_is_refused():
    sites, sequences = sites_and_sequences("C", "C")
    shifted = {name: window("C" * UPSTREAM) for name in sequences}
    with pytest.raises(SystemExit, match="AG"):
        at.annotate(sites, shifted, UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN)


def test_a_fasta_that_does_not_match_the_bed_is_refused():
    sites, _ = sites_and_sequences("C", "C")
    with pytest.raises(SystemExit, match="fasta"):
        at.annotate(sites, {}, UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN)


def test_the_matched_background_follows_the_called_coverage():
    sites, sequences = sites_and_sequences("A", "C")
    table, _ = at.annotate(sites, sequences, UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN)
    # Called events carry the low coverage half, so a matched background is
    # drawn from the same bins and is no larger than the called set.
    matched = at.matched_background(table, bins=5, seed=1)
    assert len(matched) <= int(table["called"].sum())
    assert not matched["called"].any()


def test_a_contrast_with_no_called_events_has_no_p_value():
    sites, sequences = sites_and_sequences("C", "C")
    sites["called"] = False
    table, _ = at.annotate(sites, sequences, UPSTREAM, DOWNSTREAM, NEAR, FAR, MARGIN)
    summary = at.summarise(table, draws=100, seed=1, bins=5)
    assert summary["p_permutation"].isna().all()
    assert summary["q"].isna().all()
