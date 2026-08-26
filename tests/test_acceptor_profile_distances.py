"""Tests for the acceptor profile distance.

The properties the tree rests on are checked here rather than read off the
dendrogram: identical profiles are at zero, the correction takes out a
difference that is composition alone, and a positional difference survives it.

The rarefaction is checked by construction, since a distance that still depended
on how many windows an edit has would order the tree by event count.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import acceptor_profile_distances as apd

SEED = 7


def repeat(sequence, times):
    return [sequence] * times


def matrix_of(sequences):
    return apd.sequence_matrix(sequences)


def test_identical_profiles_are_at_zero():
    matrix = matrix_of(repeat("ACGTACGT", 20))
    profile = apd.corrected_profile(matrix)
    assert apd.jensen_shannon(profile, profile) == pytest.approx(0.0)


def test_divergence_is_bounded_by_one_bit():
    left = apd.profile(matrix_of(repeat("AAAA", 20)))
    right = apd.profile(matrix_of(repeat("CCCC", 20)))
    assert 0.0 < apd.jensen_shannon(left, right) <= 1.0


def test_divergence_is_symmetric():
    left = apd.corrected_profile(matrix_of(repeat("ACGT", 10) + repeat("AAAA", 5)))
    right = apd.corrected_profile(matrix_of(repeat("TTTT", 10) + repeat("ACGT", 5)))
    assert apd.jensen_shannon(left, right) == pytest.approx(
        apd.jensen_shannon(right, left))


def columns_of(pattern, positions=4):
    """Windows whose every position carries the same base counts.

    One window per character of `pattern`, so the composition is the pattern and
    no position holds anything the composition does not already give.
    """
    return matrix_of([base * positions for base in pattern])


def test_the_correction_removes_a_pure_composition_difference():
    """One edit GC rich, one AT rich, neither with positional structure.

    Each position of each edit carries that edit's own composition, so the
    corrected profiles are flat and what is left of the distance is a fraction
    of the raw one.
    """
    gc_rich = columns_of("ACCCCGGGGT")
    at_rich = columns_of("AAAACGTTTT")
    assert apd.gc_content(gc_rich) == pytest.approx(0.8)
    assert apd.gc_content(at_rich) == pytest.approx(0.2)
    raw = apd.jensen_shannon(apd.profile(gc_rich), apd.profile(at_rich))
    corrected = apd.jensen_shannon(apd.corrected_profile(gc_rich),
                                   apd.corrected_profile(at_rich))
    assert raw > 0.1
    assert corrected < 0.1 * raw


def test_a_positional_difference_survives_the_correction():
    """Same composition in both, the two bases swapped between positions."""
    left = matrix_of(repeat("AC", 40))
    right = matrix_of(repeat("CA", 40))
    assert apd.jensen_shannon(apd.profile(left), apd.profile(right)) > 0.85
    assert apd.jensen_shannon(apd.corrected_profile(left),
                              apd.corrected_profile(right)) > 0.85


def test_composition_is_taken_over_every_position():
    counts = apd.position_counts(matrix_of(["AACC", "AACC"]))
    assert apd.composition(counts) == pytest.approx([0.5, 0.5, 0.0, 0.0],
                                                    abs=0.03)


def test_gc_content_counts_g_and_c_over_every_position():
    assert apd.gc_content(matrix_of(["ACGT", "ACGT"])) == pytest.approx(0.5)
    assert apd.gc_content(matrix_of(["GGGG"])) == pytest.approx(1.0)


def test_unknown_bases_are_dropped_rather_than_counted():
    counts = apd.position_counts(matrix_of(["ANGT"]))
    assert counts[:, 1].sum() == 0
    assert counts[:, 0].sum() == 1


def test_rarefaction_uses_the_common_depth_and_reports_its_spread():
    generator = np.random.default_rng(SEED)
    small = matrix_of(repeat("ACGT", 10) + repeat("AAAA", 2))
    large = matrix_of(repeat("ACGT", 100) + repeat("AAAA", 20))
    mean, sd = apd.rarefied_distance(small, large, depth=12, draws=50,
                                     generator=generator)
    assert 0.0 <= mean <= 1.0
    assert sd > 0


def test_subsample_returns_the_whole_matrix_when_the_depth_is_larger():
    generator = np.random.default_rng(SEED)
    matrix = matrix_of(repeat("ACGT", 5))
    assert apd._subsample(matrix, 50, generator).shape[0] == 5


def test_the_noise_floor_of_an_identical_edit_is_zero():
    """Every window the same, so any two resamples give the same profile."""
    matrix = matrix_of(repeat("ACGT", 60))
    mean, _ = apd.noise_floor(matrix, depth=30, draws=50,
                              generator=np.random.default_rng(SEED))
    assert mean == pytest.approx(0.0, abs=1e-9)


def test_the_noise_floor_grows_as_the_depth_falls():
    """A mixed edit, resampled deep and shallow. Fewer windows, more scatter."""
    matrix = matrix_of([base * 4 for base in "ACGT"] * 25)
    deep, _ = apd.noise_floor(matrix, depth=90, draws=60,
                              generator=np.random.default_rng(SEED))
    shallow, _ = apd.noise_floor(matrix, depth=6, draws=60,
                                 generator=np.random.default_rng(SEED))
    assert shallow > deep > 0


def test_only_the_edits_that_clear_the_floor_are_kept():
    import pandas as pd
    windows = pd.DataFrame({
        "condition_id": ["K700E"] * 12 + ["A708V"] * 3 + ["chr10"] * 12,
        "role": ["cryptic"] * 27,
        "is_edit": [True] * 15 + [False] * 12,
        "sequence": ["ACGT"] * 27,
    })
    matrices = apd.edit_matrices(windows, "cryptic", min_events=10)
    assert list(matrices) == ["K700E"]


def test_distance_table_holds_every_pair_once():
    matrices = {name: matrix_of(repeat(seq, 20)) for name, seq in
                (("a", "ACGT"), ("b", "TGCA"), ("c", "ACGA"))}
    table = apd.distance_table(matrices, depth=20, draws=5, seed=SEED)
    assert len(table) == 3
    assert set(zip(table["edit_a"], table["edit_b"], strict=True)) == {("a", "b"), ("a", "c"),
                                                          ("b", "c")}
    assert (table["js_bits"] >= 0).all()
    assert list(table.columns) == apd.DISTANCE_COLUMNS
    assert (table["gc_difference"] >= 0).all()


def test_noise_table_carries_one_row_per_edit_with_its_depth():
    matrices = {name: matrix_of(repeat(seq, 20)) for name, seq in
                (("a", "ACGT"), ("b", "TGCA"))}
    table = apd.noise_table(matrices, depth=12, draws=5, seed=SEED)
    assert list(table["edit"]) == ["a", "b"]
    assert (table["depth"] == 12).all()
    assert (table["n_windows"] == 20).all()


def test_main_refuses_when_one_edit_clears_the_floor(tmp_path):
    import pandas as pd
    windows = pd.DataFrame({
        "contrast": ["K700E_vs_intergenic"] * 12,
        "role": ["cryptic"] * 12,
        "sequence": ["ACGT"] * 12,
    })
    path = tmp_path / "windows.tsv"
    windows.to_csv(path, sep="\t", index=False)
    with pytest.raises(SystemExit):
        apd.main(["--windows", str(path), "--distances", str(tmp_path / "d.tsv"),
                  "--noise", str(tmp_path / "n.tsv"), "--draws", "2"])


def test_main_writes_both_tables(tmp_path):
    import pandas as pd
    windows = pd.DataFrame({
        "contrast": ["K700E_vs_intergenic"] * 12 + ["A708V_vs_intergenic"] * 15
                    + ["chr10_vs_chr6a"] * 12,
        "role": ["cryptic"] * 39,
        "sequence": ["ACGTT"] * 12 + ["TTGCA"] * 15 + ["AAAAA"] * 12,
    })
    path = tmp_path / "windows.tsv"
    windows.to_csv(path, sep="\t", index=False)
    distances, noise = tmp_path / "d.tsv", tmp_path / "n.tsv"
    apd.main(["--windows", str(path), "--distances", str(distances),
              "--noise", str(noise), "--draws", "5"])
    written = pd.read_table(distances)
    assert len(written) == 1
    assert set(written.iloc[0][["edit_a", "edit_b"]]) == {"K700E", "A708V"}
    # The control contrast is not an edit and stays out of both tables.
    assert "chr10" not in set(pd.read_table(noise)["edit"])


def test_distance_table_is_reproducible_from_the_seed():
    matrices = {name: matrix_of(repeat(seq, 40)) for name, seq in
                (("a", "ACGTAC"), ("b", "TGCATG"))}
    first = apd.distance_table(matrices, depth=15, draws=20, seed=SEED)
    second = apd.distance_table(matrices, depth=15, draws=20, seed=SEED)
    assert first["js_bits"].tolist() == second["js_bits"].tolist()
