"""The logo information estimator and its null.

The failure this guards against is silent and was in the report: the plug-in
information content is biased upward at small n, so the edits with the fewest
called events draw the most decorated logos and read as the most selected. Every
test here is a property of the estimator rather than a fixed number, except the
bias itself, which has a closed form to check against.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import logo_information as li  # noqa: E402

BASES = ("A", "C", "G", "T")
UNIFORM = np.full(4, 0.25)


def counts_from(sequences):
    """Base counts per position, bases as rows, the way the script builds them."""
    return li.position_counts(li.sequence_matrix(sequences))


def uniform_draws(n_windows, positions, draws, seed=1):
    generator = np.random.default_rng(seed)
    return generator.multinomial(n_windows, UNIFORM,
                                 size=(draws, positions)).transpose(2, 0, 1)


def test_a_column_of_one_base_carries_the_whole_two_bits():
    for n_windows in (3, 12, 1000):
        counts = counts_from(["A"] * n_windows)
        assert li.information_bits(counts) == pytest.approx([2.0])


def test_an_evenly_split_column_carries_none():
    counts = counts_from(["A", "C", "G", "T"] * 250)
    assert li.information_bits(counts) == pytest.approx([0.0], abs=1e-12)


def test_information_stays_inside_zero_and_two_bits():
    counts = uniform_draws(7, 40, 200, seed=3)
    values = li.information_bits(counts)
    assert values.min() >= 0.0
    assert values.max() <= li.MAX_BITS


def test_the_plug_in_estimate_carries_the_closed_form_bias():
    """Unselected positions should read as zero and do not.

    The expectation of the plug-in information under no preference is about
    (K - 1) / (2 n ln 2) bits, which is what the report's low count edits are
    showing instead of conservation.
    """
    for n_windows in (12, 30, 140):
        observed = li.information_bits(uniform_draws(n_windows, 20, 4000,
                                                     seed=n_windows)).mean()
        expected = 3 / (2 * n_windows * np.log(2))
        assert observed == pytest.approx(expected, rel=0.12), n_windows


def test_the_correction_removes_most_of_the_bias():
    counts = uniform_draws(12, 20, 4000, seed=11)
    naive = li.information_bits(counts).mean()
    corrected = (li.information_bits(counts) - li.miller_madow_bias(counts)).mean()
    assert abs(corrected) < 0.25 * abs(naive)


def test_the_correction_never_raises_a_position():
    counts = uniform_draws(9, 30, 300, seed=5)
    assert (li.miller_madow_bias(counts) >= 0).all()


def test_the_correction_leaves_a_fully_selected_position_alone():
    """One base seen means K is one, so there is nothing to subtract."""
    counts = counts_from(["A"] * 12)
    assert li.miller_madow_bias(counts) == pytest.approx([0.0])


def test_the_null_band_falls_as_the_window_count_rises():
    generator = np.random.default_rng(2)
    bands = [np.quantile(li.null_information(UNIFORM, n, 30, 2000, generator),
                         0.95)
             for n in (12, 30, 140)]
    assert bands[0] > bands[1] > bands[2]


def test_the_null_is_drawn_from_the_composition_it_is_given():
    """A GC rich window set gets a GC rich null, not a uniform one."""
    generator = np.random.default_rng(4)
    skewed = np.array([0.05, 0.45, 0.45, 0.05])
    flat = li.null_information(UNIFORM, 40, 30, 2000, generator).mean()
    biased = li.null_information(skewed, 40, 30, 2000, generator).mean()
    assert biased > flat


def test_rarefaction_at_the_full_depth_returns_the_observed_value():
    matrix = li.sequence_matrix(["ACGT", "ACGT", "AAGT"])
    generator = np.random.default_rng(0)
    values = li.rarefied_information(matrix, 3, 5, generator)
    expected = li.information_bits(li.position_counts(matrix))
    assert values == pytest.approx(np.tile(expected, (5, 1)))


def test_rarefaction_puts_a_large_and_a_small_edit_on_the_same_level():
    """Two edits from one process differ by n alone, and rarefaction says so."""
    generator = np.random.default_rng(7)
    letters = np.array(list(BASES))
    def windows(n):
        return ["".join(letters[generator.integers(0, 4, 30)]) for _ in range(n)]
    small = li.sequence_matrix(windows(12))
    large = li.sequence_matrix(windows(140))

    naive_small = li.information_bits(li.position_counts(small)).sum()
    naive_large = li.information_bits(li.position_counts(large)).sum()
    assert naive_small > 2 * naive_large

    rarefied_small = li.rarefied_information(small, 12, 400, generator).sum(axis=1)
    rarefied_large = li.rarefied_information(large, 12, 400, generator).sum(axis=1)
    gap = abs(rarefied_small.mean() - rarefied_large.mean())
    assert gap < 3 * rarefied_large.std(ddof=1)


def test_adjusted_p_is_monotone_and_never_below_the_raw_p():
    p_values = np.array([0.001, 0.02, 0.03, 0.4, 0.9, 0.5])
    adjusted = li.benjamini_hochberg(p_values)
    assert (adjusted >= p_values - 1e-12).all()
    assert (adjusted <= 1.0).all()
    order = np.argsort(p_values)
    assert (np.diff(adjusted[order]) >= -1e-12).all()


def test_the_offsets_skip_zero_and_span_the_window():
    offsets = li.window_offsets(55, 50)
    assert len(offsets) == 55
    assert offsets[0] == -50
    assert offsets[-1] == 5
    assert 0 not in offsets
    assert (np.diff(offsets) > 0).all()


def synthetic_windows(path, per_edit, width=30, upstream=25, seed=13):
    """One AG at the acceptor, random everywhere else, at two window counts.

    Any position other than the AG is unselected by construction, so a position
    called over the null outside the AG is a false positive of the test itself.
    """
    generator = np.random.default_rng(seed)
    letters = np.array(list(BASES))
    rows = []
    for edit, count in per_edit.items():
        for index in range(count):
            sequence = list(letters[generator.integers(0, 4, width)])
            sequence[upstream - 2:upstream] = ["A", "G"]
            rows.append({"contrast": f"{edit}_vs_intergenic",
                         "role": "cryptic", "sequence": "".join(sequence)})
    # A control contrast the script has to leave out, and a role it has to skip.
    rows.append({"contrast": "chr10_vs_chr6a", "role": "cryptic",
                 "sequence": "A" * width})
    rows.append({"contrast": "K700E_vs_intergenic", "role": "canonical",
                 "sequence": "C" * width})
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def run_main(tmp_path, per_edit, draws=2000):
    windows = synthetic_windows(tmp_path / "windows.tsv", per_edit)
    positions = tmp_path / "positions.tsv"
    totals = tmp_path / "totals.tsv"
    li.main(["--windows", str(windows), "--positions-output", str(positions),
             "--totals-output", str(totals), "--upstream", "25",
             "--draws", str(draws), "--min-events", "10"])
    return pd.read_table(positions), pd.read_table(totals)


def test_the_ag_clears_the_null_and_the_rest_of_the_window_does_not(tmp_path):
    positions, _ = run_main(tmp_path, {"K700E": 140, "K666R": 12})
    for edit, frame in positions.groupby("edit"):
        ag = frame[frame["position"].isin(li.AG_POSITIONS)]
        assert (ag["q_value"] <= 0.05).all(), edit
        rest = frame[~frame["position"].isin(li.AG_POSITIONS)]
        assert (rest["q_value"] <= 0.05).sum() == 0, edit


def test_the_small_edit_looks_more_conserved_only_before_correction(tmp_path):
    positions, totals = run_main(tmp_path, {"K700E": 140, "K666R": 12})
    totals = totals.set_index("edit")
    assert totals.loc["K666R", "total_bits"] > totals.loc["K700E", "total_bits"]
    assert totals.loc["K666R", "positions_over_null_outside_ag"] == 0
    assert totals.loc["K700E", "positions_over_null_outside_ag"] == 0
    gap = abs(totals.loc["K666R", "total_rarefied_bits"]
              - totals.loc["K700E", "total_rarefied_bits"])
    assert gap < 3 * totals.loc["K700E", "total_rarefied_sd"]


def test_the_tables_hold_together(tmp_path):
    positions, totals = run_main(tmp_path, {"K700E": 140, "K666R": 12})
    assert list(positions.columns) == li.POSITION_COLUMNS
    assert list(totals.columns) == li.TOTAL_COLUMNS
    assert set(positions["edit"]) == {"K666R", "K700E"}
    assert (positions["information_corrected_bits"]
            <= positions["information_bits"] + 1e-12).all()
    assert positions["p_value"].between(0, 1, inclusive="right").all()
    assert (positions["n_bases"] <= positions["n_windows"]).all()
    assert (positions["rarefied_q025"] <= positions["rarefied_bits"] + 1e-12).all()
    assert (positions["rarefied_bits"] <= positions["rarefied_q975"] + 1e-12).all()
    assert (totals["depth"] == 12).all()
    summed = positions.groupby("edit")["information_bits"].sum()
    assert totals.set_index("edit")["total_bits"].to_numpy() == \
        pytest.approx(summed.to_numpy())


def test_a_run_with_no_edit_over_the_floor_says_so(tmp_path):
    with pytest.raises(SystemExit, match="no edit reaches"):
        run_main(tmp_path, {"K700E": 4}, draws=50)


def test_the_script_runs_from_the_command_line(tmp_path):
    windows = synthetic_windows(tmp_path / "windows.tsv", {"K700E": 20})
    result = subprocess.run(
        [sys.executable, str(ROOT / "workflow" / "scripts" / "logo_information.py"),
         "--windows", str(windows), "--upstream", "25", "--draws", "200",
         "--positions-output", str(tmp_path / "p.tsv"),
         "--totals-output", str(tmp_path / "t.tsv")],
        capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rarefied to 20 windows" in result.stdout


def test_the_pooled_null_leaves_the_edit_out():
    """A constant pool gives zero spread, which the tested edit cannot supply."""
    matrices = {"A": li.sequence_matrix(["ACGT", "TGCA", "GGTT"]),
                "B": li.sequence_matrix(["AAAA"] * 3)}
    generator = np.random.default_rng(0)
    values = li.pooled_total_null(matrices, "A", 50, generator)
    assert values == pytest.approx(np.full(50, 4 * li.MAX_BITS))


def test_the_pooled_null_needs_a_second_edit():
    matrices = {"A": li.sequence_matrix(["ACGT"])}
    assert len(li.pooled_total_null(matrices, "A", 10,
                                    np.random.default_rng(0))) == 0


def test_an_edit_drawn_from_the_pool_is_not_called_conserved(tmp_path):
    """Every synthetic edit shares one process, so no p should be extreme."""
    _, totals = run_main(tmp_path, {"K700E": 140, "K666R": 12, "W658C": 40})
    assert (totals["pooled_total_p"] > 0.05).all()


def test_an_edit_with_a_motif_of_its_own_clears_the_pooled_null(tmp_path):
    windows = synthetic_windows(tmp_path / "windows.tsv",
                                {"K700E": 140, "W658C": 40})
    table = pd.read_table(windows)
    # Twelve windows whose first ten bases are fixed, which no other edit has.
    extra = pd.DataFrame({
        "contrast": "K666R_vs_intergenic", "role": "cryptic",
        "sequence": ["C" * 10 + "".join(row) for row in
                     np.random.default_rng(1).choice(list(BASES), (12, 20))]})
    extra["sequence"] = [s[:23] + "AG" + s[25:] for s in extra["sequence"]]
    pd.concat([table, extra]).to_csv(windows, sep="\t", index=False)

    positions = tmp_path / "p.tsv"
    totals_path = tmp_path / "t.tsv"
    li.main(["--windows", str(windows), "--positions-output", str(positions),
             "--totals-output", str(totals_path), "--upstream", "25",
             "--draws", "2000", "--min-events", "10"])
    totals = pd.read_table(totals_path).set_index("edit")
    assert totals.loc["K666R", "pooled_total_p"] <= 1 / 2000 * 2
    assert totals.loc["K700E", "pooled_total_p"] > 0.05
