"""Tests for acceptor_direction_profile.py.

The statistics are written here rather than taken from scipy, which the utils
environment does not carry, so both are checked against values computed by hand.
The rest guards the joins: a cohort read with the wrong direction convention, or
a background that includes the gene it is the background for, would both give a
plot that looks right.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import acceptor_direction_profile as adp  # noqa: E402


def test_the_wilson_interval_matches_a_hand_computed_one():
    """8 of 10 gives 0.4901 to 0.9433 at the 95 percent level."""
    low, high = adp.wilson(8, 10)
    assert low == pytest.approx(0.4901, abs=1e-4)
    assert high == pytest.approx(0.9433, abs=1e-4)


def test_the_wilson_interval_stays_inside_zero_and_one():
    assert adp.wilson(0, 5)[0] == 0.0
    assert adp.wilson(5, 5)[1] == 1.0


def test_an_empty_count_gives_no_interval():
    low, high = adp.wilson(0, 0)
    assert low != low and high != high, "not a number, rather than an error"


def test_fisher_matches_a_hand_computed_two_by_two():
    """The tea tasting table, 3 of 4 against 1 of 4, is p 0.4857."""
    odds, p = adp.fisher(3, 4, 1, 4)
    assert p == pytest.approx(0.4857, abs=1e-3)
    assert odds == pytest.approx(9.0)


def test_fisher_on_a_table_with_no_difference_gives_one():
    _, p = adp.fisher(5, 10, 5, 10)
    assert p == pytest.approx(1.0)


def test_fisher_separates_the_observed_contrast():
    """16 of 49 upstream against 753 of 1492 is the E902K result."""
    odds, p = adp.fisher(16, 49, 753, 1492)
    assert p < 0.05
    assert odds < 1, "fewer upstream than the background"


def test_an_empty_arm_gives_no_test():
    odds, p = adp.fisher(0, 0, 5, 10)
    assert odds != odds and p != p


def test_the_edits_are_split_by_the_heat_window():
    direction = pd.DataFrame([
        {"contrast": "K700E_vs_ctrl", "window_upstream": 8, "window_downstream": 2},
        {"contrast": "G915R_vs_ctrl", "window_upstream": 1, "window_downstream": 9},
        {"contrast": "P363P_vs_ctrl", "window_upstream": 0, "window_downstream": 0},
    ])
    conditions = pd.DataFrame([
        {"condition_id": "K700E", "protein_change": "K700E"},
        {"condition_id": "G915R", "protein_change": "G915R"},
        {"condition_id": "P363P", "protein_change": "P363P"},
    ])
    rows = list(adp.edit_rows(direction, conditions, (643, 840)))
    assert [row["group"] for row in rows] == ["K700E", "G915R"], \
        "an edit with no window events is left out"
    assert rows[0]["kind"] == "HEAT 4-8 edit"
    assert rows[1]["kind"] == "other edit"
    assert rows[0]["fraction_upstream"] == pytest.approx(0.8)


def test_a_positive_cll_dpsi_is_an_upstream_gain():
    events = pd.DataFrame({"short_read_dpsi": [12.0, -3.0, 8.0, None]})
    row = next(adp.cll_rows(events, "short_read_dpsi"))
    assert (row["n_upstream"], row["n_total"]) == (2, 3)


def uveal_fixtures():
    pairs = pd.DataFrame([
        {"pair_id": "gained_up", "minor_upstream": True},
        {"pair_id": "gained_down", "minor_upstream": False},
        {"pair_id": "unchanged", "minor_upstream": True},
    ])
    usage = pd.DataFrame(
        [{"pair_id": p, "sample": s, "psi_minor": v}
         for p, s, v in [("gained_up", "A1", 0.5), ("gained_up", "A2", 0.1),
                         ("gained_down", "A1", 0.6), ("gained_down", "A2", 0.1),
                         ("unchanged", "A1", 0.2), ("unchanged", "A2", 0.2)]])
    sdrf = pd.DataFrame([
        {"Source Name": "one", "b": "", "c": "", "d": "", "genotype": "R625H",
         "file": "A1.junctions.bed"},
        {"Source Name": "two", "b": "", "c": "", "d": "",
         "genotype": "wild type genotype", "file": "A2.junctions.bed"},
    ])
    return pairs, usage, sdrf


def test_a_uveal_pair_counts_only_when_the_minor_acceptor_gains():
    pairs, usage, sdrf = uveal_fixtures()
    row = next(adp.uveal_rows(pairs, usage, sdrf, min_delta=0.1))
    assert row["group"] == "R625"
    assert row["n_total"] == 2, "the unchanged pair is not a gain"
    assert row["n_upstream"] == 1


def test_a_higher_uveal_threshold_keeps_fewer_pairs():
    pairs, usage, sdrf = uveal_fixtures()
    row = next(adp.uveal_rows(pairs, usage, sdrf, min_delta=0.45))
    assert row["n_total"] == 1


def test_the_uveal_genotypes_come_from_the_junction_file_names():
    _, _, sdrf = uveal_fixtures()
    assert adp.sdrf_genotypes(sdrf) == {"A1": "R625", "A2": "wild type"}


def test_a_uveal_table_without_wild_type_tumours_is_refused():
    pairs, usage, sdrf = uveal_fixtures()
    sdrf.loc[sdrf["genotype"].str.startswith("wild"), "genotype"] = "K666T"
    with pytest.raises(SystemExit, match="no wild type"):
        list(adp.uveal_rows(pairs, usage, sdrf, min_delta=0.1))


def pancan_fixture():
    return pd.DataFrame([
        {"factor": "SF3B1", "group": "E902K mut", "cohort": "BLCA",
         "comparison": "SF3B1 E902K mut vs. WT in BLCA", "direction": "upstream",
         "a3ss_called": True},
        {"factor": "SF3B1", "group": "E902K mut", "cohort": "BLCA",
         "comparison": "SF3B1 E902K mut vs. WT in BLCA",
         "direction": "downstream", "a3ss_called": True},
        {"factor": "SF3B1", "group": "E902K mut", "cohort": "BLCA",
         "comparison": "SF3B1 E902K mut vs. WT in BLCA", "direction": "upstream",
         "a3ss_called": False},
        {"factor": "U2AF1", "group": "hotspot mut", "cohort": "LUAD",
         "comparison": "U2AF1 hotspot mut vs. WT in LUAD",
         "direction": "downstream", "a3ss_called": True},
        {"factor": "RBM10", "group": "LoF mut", "cohort": "BLCA",
         "comparison": "RBM10 LoF mut vs. WT in BLCA", "direction": "upstream",
         "a3ss_called": True},
    ])


def test_only_the_called_pairs_count_and_the_gene_is_not_its_own_background():
    rows = list(adp.pancan_rows(pancan_fixture(), "SF3B1"))
    gene = next(row for row in rows if row["kind"] == "cohort")
    background = next(row for row in rows if row["kind"] == "background")
    assert (gene["n_upstream"], gene["n_total"]) == (1, 2), \
        "the uncalled pair is left out"
    assert (background["n_upstream"], background["n_total"]) == (1, 2)
    assert "SF3B1" not in background["cohort"]


def test_the_named_contrasts_are_all_tested():
    profile = pd.DataFrame([
        adp.counted("this project", "K700E", "HEAT 4-8 edit", "HAP1", 8, 10),
        adp.counted("this project", "G915R", "other edit", "HAP1", 1, 10),
        adp.counted("pan-cancer", "E902K mut", "cohort", "BLCA", 16, 49),
        adp.counted("pan-cancer", adp.BACKGROUND, "background", "U2AF1", 753, 1492),
    ])
    table = adp.tests(profile)
    contrasts = set(table["contrast"])
    assert "E902K mut against the pan-cancer background" in contrasts
    assert "HEAT 4-8 edits against the pan-cancer background" in contrasts
    assert "HEAT 4-8 edits against other edits" in contrasts
    assert "HEAT 4-8 edits against E902K mut" in contrasts
    assert list(table.columns) == adp.TEST_COLUMNS
    assert (table["p_value"] <= 1).all()


def test_a_profile_with_no_background_still_tests_the_edits():
    profile = pd.DataFrame([
        adp.counted("this project", "K700E", "HEAT 4-8 edit", "HAP1", 8, 10),
        adp.counted("this project", "G915R", "other edit", "HAP1", 1, 10),
    ])
    contrasts = set(adp.tests(profile)["contrast"])
    assert contrasts == {"HEAT 4-8 edits against other edits"}
