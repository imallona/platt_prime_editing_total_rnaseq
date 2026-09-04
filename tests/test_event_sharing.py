"""Sharing of called splicing events between edits.

The failure mode is that a Jaccard between a 400 event edit and a 12 event edit
is small whatever they share, so a clustering on it groups the edits by how many
events they called. The tests below pin the bound, pin the rarefied answer that
removes it, and check the null on sets that do and do not share by construction.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import event_sharing as es  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]


def mats_row(index, called):
    """One deeply covered event, called or not according to its p value."""
    start = 1000 * index
    return [str(index), f"ENSG{index}", f"G{index}", "chr1", "+",
            str(start), str(start + 100), str(start - 90), str(start - 50),
            "40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10",
            "0.0001" if called else "0.9", "0.01",
            "0.8,0.8,0.8", "0.4,0.4,0.4,0.4,0.4,0.4",
            "0.4" if called else "0.01"]


def write_mats(directory, contrast, called_indices, universe, event="SE"):
    """One MATS file whose called rows are `called_indices` out of `universe`."""
    path = directory / "all_reads" / contrast
    path.mkdir(parents=True, exist_ok=True)
    rows = [mats_row(index, index in set(called_indices))
            for index in range(universe)]
    file_path = path / f"{event}.MATS.JC.txt"
    pd.DataFrame(rows, columns=COLUMNS).to_csv(file_path, sep="\t", index=False)
    return file_path


def test_jaccard_is_symmetric_and_bounded():
    left, right = {1, 2, 3}, {3, 4}
    assert es.jaccard(left, right) == es.jaccard(right, left)
    assert 0 <= es.jaccard(left, right) <= 1
    assert es.jaccard(left, left) == 1
    assert es.jaccard({1}, {2}) == 0
    assert es.jaccard(set(), set()) == 0


def test_jaccard_never_beats_the_overlap_coefficient():
    generator = np.random.default_rng(0)
    for _ in range(50):
        left = set(generator.choice(40, size=generator.integers(1, 20),
                                    replace=False).tolist())
        right = set(generator.choice(40, size=generator.integers(1, 20),
                                     replace=False).tolist())
        assert es.jaccard(left, right) <= es.overlap_coefficient(left, right)


def test_jaccard_never_beats_the_size_ratio():
    """The artefact, stated as a bound: 12 events and 400 cannot reach 0.03."""
    small, large = set(range(12)), set(range(400))
    assert es.jaccard(small, large) <= 12 / 400
    assert es.overlap_coefficient(small, large) == 1.0


def test_the_overlap_coefficient_is_what_shows_containment():
    """A 12 event list inside a 400 event one: Jaccard says 0.03, this says 1."""
    small, large = set(range(12)), set(range(400))
    assert es.jaccard(small, large) == pytest.approx(0.03)
    assert es.overlap_coefficient(small, large) == 1.0


def test_the_size_matched_null_is_what_makes_a_small_jaccard_readable():
    """0.03 is small on its own and large against two lists of 12 and 400."""
    generator = np.random.default_rng(1)
    drawn = es.null_jaccard(set(range(2000)), 12, 400, 500, generator)
    assert es.jaccard(set(range(12)), set(range(400))) == pytest.approx(0.03)
    assert np.quantile(drawn, 0.95) < 0.03


def test_the_null_knows_the_universe_it_draws_from():
    """Two sets of ten out of twenty share more than two out of two thousand."""
    generator = np.random.default_rng(4)
    tight = es.null_jaccard(set(range(20)), 10, 10, 500, generator).mean()
    loose = es.null_jaccard(set(range(2000)), 10, 10, 500, generator).mean()
    assert tight > loose
    assert loose < 0.02


def test_adjusted_p_is_monotone_and_never_below_the_raw_p():
    p_values = np.array([0.001, 0.02, 0.4, 0.9])
    adjusted = es.benjamini_hochberg(p_values)
    assert (adjusted >= p_values - 1e-12).all()
    assert (adjusted <= 1).all()
    assert (np.diff(adjusted) >= -1e-12).all()


def test_the_control_calls_are_subtracted_and_the_floor_applied():
    sets = {"K700E_vs_intergenic": {1, 2, 3, 4},
            "I641I_vs_intergenic": {1, 2},
            "chr10_vs_chr6a": {4}}
    usable = es.usable_sets(sets, min_events=3, background="chr10_vs_chr6a")
    assert usable == {"K700E": {1, 2, 3}}


def run_main(tmp_path, per_contrast, universe, draws=500):
    paths = [write_mats(tmp_path, contrast, called, universe)
             for contrast, called in per_contrast.items()]
    pairs = tmp_path / "pairs.tsv"
    sets_path = tmp_path / "sets.tsv"
    es.main(["--mats", *map(str, paths), "--pairs-output", str(pairs),
             "--sets-output", str(sets_path), "--fdr", "0.05",
             "--min-delta-psi", "0.1", "--min-reads-per-replicate", "10",
             "--min-events", "5", "--draws", str(draws)])
    return pd.read_table(pairs), pd.read_table(sets_path)


def test_two_edits_sharing_every_event_are_called_and_two_disjoint_are_not(tmp_path):
    pairs, sets_table = run_main(tmp_path, {
        "K700E_vs_intergenic": range(0, 30),
        "W658C_vs_intergenic": range(0, 30),
        "G915R_vs_intergenic": range(60, 90),
        "chr10_vs_chr6a": [],
    }, universe=400)

    pooled = pairs[pairs["event"] == es.POOLED].set_index(["edit_a", "edit_b"])
    assert pooled.loc[("K700E", "W658C"), "jaccard"] == 1.0
    assert pooled.loc[("K700E", "W658C"), "q_value"] < 0.05
    assert pooled.loc[("G915R", "K700E"), "n_shared"] == 0
    assert pooled.loc[("G915R", "K700E"), "q_value"] > 0.05
    assert set(sets_table["edit"]) == {"K700E", "W658C", "G915R"}


def test_the_pooled_set_is_the_classes_together(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", range(0, 20), 200,
                        event=name) for name in ("SE", "A3SS")]
    paths += [write_mats(tmp_path, "W658C_vs_intergenic", range(10, 30), 200,
                         event=name) for name in ("SE", "A3SS")]
    pairs_path = tmp_path / "pairs.tsv"
    es.main(["--mats", *map(str, paths), "--pairs-output", str(pairs_path),
             "--sets-output", str(tmp_path / "sets.tsv"), "--fdr", "0.05",
             "--min-delta-psi", "0.1", "--min-reads-per-replicate", "10",
             "--min-events", "5", "--draws", "200"])
    pairs = pd.read_table(pairs_path).set_index("event")
    assert set(pairs.index) == {"SE", "A3SS", es.POOLED}
    # The same 20 called and 10 shared in each class, so pooling doubles both.
    assert pairs.loc["SE", "n_a"] == 20
    assert pairs.loc[es.POOLED, "n_a"] == 40
    assert pairs.loc[es.POOLED, "n_shared"] == 2 * pairs.loc["SE", "n_shared"]
    assert pairs.loc[es.POOLED, "jaccard"] == pytest.approx(
        pairs.loc["SE", "jaccard"])


def test_the_pair_table_holds_together(tmp_path):
    pairs, sets_table = run_main(tmp_path, {
        "K700E_vs_intergenic": range(0, 60),
        "W658C_vs_intergenic": range(40, 55),
        "K741E_vs_intergenic": range(50, 70),
        "chr10_vs_chr6a": [],
    }, universe=400)
    assert list(pairs.columns) == es.PAIR_COLUMNS
    assert list(sets_table.columns) == es.SET_COLUMNS
    assert (pairs["n_shared"] <= pairs[["n_a", "n_b"]].min(axis=1)).all()
    assert (pairs["jaccard"] <= pairs["size_bound"] + 1e-12).all()
    assert (pairs["jaccard"] <= pairs["overlap_coefficient"] + 1e-12).all()
    assert pairs["jaccard"].between(0, 1).all()
    assert pairs["null_mean"].between(0, 1).all()
    assert pairs["p_value"].between(0, 1, inclusive="right").all()


def test_a_run_with_no_pair_says_so(tmp_path):
    with pytest.raises(SystemExit, match="no event class"):
        run_main(tmp_path, {"K700E_vs_intergenic": range(0, 30)}, universe=100,
                 draws=50)
