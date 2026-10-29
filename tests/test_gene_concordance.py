"""Tests for the screen against bulk gene level concordance.

The joins are what fails silently here. The two datasets name an edit
differently, so a broken name join gives an empty matrix rather than an error,
and the screen columns are renamed to the bulk's names before the matrix is
built, so an off-by-one there would call the wrong pair matched.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import gene_concordance as gc


def write(path, frame, index_name="gene"):
    frame.index.name = index_name
    frame.to_csv(path, sep="\t")
    return path


@pytest.fixture
def names(tmp_path):
    path = tmp_path / "names.tsv"
    path.write_text("# a comment the reader skips\n"
                    "condition_id\tscreen_variant\n"
                    "G241ter\tG241*\n"
                    "K700E\tK700E\n"
                    "chr10\tinter_chr10\n")
    return path


def edger_table(tmp_path, condition, frame):
    path = tmp_path / f"edger_dge_results_{condition}_vs_intergenic.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def test_the_condition_comes_from_the_file_name():
    assert gc.condition_of("a/b/edger_dge_results_K700E_vs_intergenic.tsv") \
        == "K700E"
    assert gc.condition_of("edger_dge_results_chr10_vs_chr6a.tsv") == "chr10"


def test_a_symbol_on_several_ids_keeps_the_most_expressed(tmp_path):
    path = edger_table(tmp_path, "K700E", pd.DataFrame({
        "gene_name": ["DUP", "DUP", "OTHER"],
        "logFC": [1.0, -5.0, 0.5], "logCPM": [8.0, 1.0, 4.0],
        "FDR": [0.01, 0.2, 0.4]}))
    fold, fdr = gc.read_bulk([path])
    assert fold.loc["DUP", "K700E"] == 1.0
    assert fdr.loc["DUP", "K700E"] == 0.01


def test_the_star_names_join_through_the_table(names):
    assert gc.read_pairs(names)["G241ter"] == "G241*"


def test_spearman_matrix_is_a_rank_correlation():
    left = pd.DataFrame({"a": [1.0, 2, 3, 4, 5]})
    right = pd.DataFrame({"a": [2.0, 4, 8, 16, 32], "b": [5.0, 4, 3, 2, 1]})
    matrix = gc.spearman_matrix(left, right)
    assert matrix.loc["a", "a"] == pytest.approx(1.0)
    assert matrix.loc["a", "b"] == pytest.approx(-1.0)


def test_the_diagonal_is_the_matched_pair():
    matrix = pd.DataFrame([[0.9, 0.1], [0.2, 0.8]],
                          index=["K700E", "G241ter"],
                          columns=["K700E", "G241ter"])
    table = gc.pair_table(matrix, "responsive", 10)
    matched = table[table["pair"] == "matched"]
    assert set(matched["screen_edit"]) == {"K700E", "G241ter"}
    assert sorted(matched["rho"]) == [0.8, 0.9]


def test_the_pair_column_is_words_so_a_reader_cannot_mistype_it():
    matrix = pd.DataFrame([[0.9]], index=["K700E"], columns=["K700E"])
    assert set(gc.pair_table(matrix, "all", 3)["pair"]) == {"matched"}


def test_sign_agreement_counts_only_genes_called_on_both_sides():
    index = ["UP", "DOWN", "SCREEN_ONLY", "NEITHER"]
    screen_lfc = pd.DataFrame({"K700E": [1.0, -1.0, 2.0, 0.1]}, index=index)
    screen_padj = pd.DataFrame({"K700E": [0.01, 0.01, 0.01, 0.9]}, index=index)
    bulk_lfc = pd.DataFrame({"K700E": [1.0, 1.0, 2.0, 0.1]}, index=index)
    bulk_fdr = pd.DataFrame({"K700E": [0.01, 0.01, 0.9, 0.9]}, index=index)
    signs = gc.sign_agreement(screen_lfc, screen_padj, bulk_lfc, bulk_fdr,
                              ["K700E"], cut=0.05)
    assert signs.loc[0, "genes_called_both"] == 2
    assert signs.loc[0, "same_sign"] == 1
    assert signs.loc[0, "fraction_same_sign"] == pytest.approx(0.5)


def test_sign_pairs_cross_every_screen_edit_with_every_bulk_edit():
    index = ["A", "B"]
    screen_lfc = pd.DataFrame({"E1": [1.0, 1.0], "E2": [-1.0, 1.0]}, index=index)
    bulk_lfc = pd.DataFrame({"E1": [1.0, 1.0], "E2": [1.0, 1.0]}, index=index)
    called = pd.DataFrame({"E1": [0.01, 0.01], "E2": [0.01, 0.01]}, index=index)
    pairs = gc.sign_agreement_pairs(screen_lfc, called, bulk_lfc, called,
                                    ["E1", "E2"], cut=0.05).set_index(
        ["screen_edit", "bulk_edit"])
    assert len(pairs) == 4
    assert pairs.loc[("E1", "E1"), "pair"] == "matched"
    assert pairs.loc[("E2", "E1"), "fraction_same_sign"] == pytest.approx(0.5)


def test_an_edit_calling_nothing_on_both_sides_gives_no_fraction():
    index = ["A"]
    frame = lambda v: pd.DataFrame({"K700E": v}, index=index)
    signs = gc.sign_agreement(frame([1.0]), frame([0.9]), frame([1.0]),
                              frame([0.9]), ["K700E"], cut=0.05)
    assert signs.loc[0, "genes_called_both"] == 0
    assert np.isnan(signs.loc[0, "fraction_same_sign"])


@pytest.fixture
def run_inputs(tmp_path, names):
    genes = [f"G{i}" for i in range(12)]
    rng = np.random.default_rng(0)
    screen = pd.DataFrame(rng.normal(size=(12, 3)), index=genes,
                          columns=["G241*", "K700E", "inter_chr10"])
    padj = pd.DataFrame(0.001, index=genes,
                        columns=["G241*", "K700E", "inter_chr10"])
    bulk = {}
    for condition, column in (("G241ter", "G241*"), ("K700E", "K700E")):
        bulk[condition] = edger_table(tmp_path, condition, pd.DataFrame({
            "gene_name": genes, "logFC": screen[column].values,
            "logCPM": np.arange(12.0), "FDR": 0.001}))
    bulk["chr10"] = edger_table(tmp_path, "chr10", pd.DataFrame({
        "gene_name": genes, "logFC": rng.normal(size=12),
        "logCPM": np.arange(12.0), "FDR": 0.001}))
    return {
        "screen_lfc": write(tmp_path / "lfc.tsv", screen),
        "screen_padj": write(tmp_path / "padj.tsv", padj),
        "differential": list(bulk.values()),
        "names": names,
        "outputs": [tmp_path / n for n in ("pairs.tsv", "signs.tsv",
                                           "genes.tsv", "responsive.tsv",
                                           "sign_pairs.tsv")],
    }


def run(inputs, controls=("chr10",)):
    gc.main(["--screen-lfc", str(inputs["screen_lfc"]),
             "--screen-padj", str(inputs["screen_padj"]),
             "--differential", *[str(p) for p in inputs["differential"]],
             "--names", str(inputs["names"]),
             "--controls", *controls,
             "--pairs-output", str(inputs["outputs"][0]),
             "--signs-output", str(inputs["outputs"][1]),
             "--genes-output", str(inputs["outputs"][2]),
             "--responsive-output", str(inputs["outputs"][3]),
             "--sign-pairs-output", str(inputs["outputs"][4])])
    return pd.read_table(inputs["outputs"][0])


def test_a_screen_edit_matches_its_own_bulk_edit_and_not_the_other(run_inputs):
    """The bulk fold changes are copied from the screen, so matched is 1."""
    pairs = run(run_inputs)
    matched = pairs[(pairs["pair"] == "matched")
                    & (pairs["gene_set"] == "all")]
    assert set(matched["screen_edit"]) == {"G241ter", "K700E"}
    assert matched["rho"].min() == pytest.approx(1.0)


def test_a_control_condition_is_left_out(run_inputs):
    pairs = run(run_inputs)
    assert "chr10" not in set(pairs["bulk_edit"])


def test_a_broken_name_join_says_so(run_inputs, tmp_path):
    empty = tmp_path / "wrong_names.tsv"
    empty.write_text("condition_id\tscreen_variant\nK700E\tnot_a_column\n")
    run_inputs["names"] = empty
    with pytest.raises(SystemExit):
        run(run_inputs)


def test_the_responsive_table_carries_both_platforms_per_gene_and_edit(run_inputs):
    """One row per gene and edit, and the two fold changes side by side."""
    run(run_inputs)
    table = pd.read_table(run_inputs["outputs"][3])
    assert list(table.columns) == ["gene", "condition_id", "bulk_lfc",
                                   "screen_lfc"]
    assert set(table["condition_id"]) == {"G241ter", "K700E"}
    assert len(table) == 2 * table["gene"].nunique()
    # The fixture copies the bulk fold changes from the screen, so the two
    # columns agree row for row and a transposed join would show up here.
    assert table["bulk_lfc"].to_numpy() == pytest.approx(
        table["screen_lfc"].to_numpy())


def test_the_responsive_table_is_the_responsive_set_and_not_every_gene(run_inputs,
                                                                      tmp_path):
    """One gene called by nobody drops out of the set the correlation uses."""
    quiet = pd.read_table(run_inputs["differential"][0])
    quiet.loc[quiet["gene_name"] == "G0", "FDR"] = 0.9
    for path in run_inputs["differential"]:
        table = pd.read_table(path)
        table.loc[table["gene_name"] == "G0", "FDR"] = 0.9
        table.to_csv(path, sep="\t", index=False)
    run(run_inputs)
    table = pd.read_table(run_inputs["outputs"][3])
    assert "G0" not in set(table["gene"])
