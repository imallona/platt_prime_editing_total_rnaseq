"""Tests for the cNMF program names and their bulk scores.

Two joins carry the risk here and neither fails loudly. The program columns of
the top gene table are matched to the usage columns by position, so an off-by-one
would put every label on the wrong program. The program genes are symbols and
the counts are Ensembl ids, so a broken symbol join returns an empty score rather
than an error.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import program_bulk_scores as pbs
import program_labels as pl


@pytest.fixture
def markers(tmp_path):
    path = tmp_path / "markers.tsv"
    path.write_text(
        "# a comment line the reader skips\n"
        "label\tgenes\n"
        "S phase\tUHRF1,E2F1,WDR76,MCM5\n"
        "G2/M\tTOP2A,CDK1,PLK1,AURKA\n"
        "heat shock\tHSPA1A,HSPA1B,DNAJB1\n")
    return pl.read_markers(path)


def top_gene_table(columns):
    """One column per program, numbered from 1 as cNMF writes them."""
    return pd.DataFrame(columns, index=range(1, len(next(iter(columns.values()))) + 1))


def test_markers_are_read_past_the_comment_header(markers):
    assert set(markers) == {"S phase", "G2/M", "heat shock"}
    assert "UHRF1" in markers["S phase"]


def test_programs_are_numbered_from_zero_in_column_order():
    table = top_gene_table({"1": ["A", "B"], "2": ["C", "D"], "3": ["E", "F"]})
    genes = pl.program_genes(table, depth=2)
    assert list(genes) == ["program_0", "program_1", "program_2"]
    assert genes["program_1"] == ["C", "D"]


def test_deprecated_symbols_lose_their_prefix():
    table = top_gene_table({"1": ["DEPRECATED_HSPA1A", "DNAJB1"]})
    assert pl.program_genes(table, depth=2)["program_0"] == ["HSPA1A", "DNAJB1"]


def test_a_hit_near_the_top_outscores_a_hit_near_the_bottom(markers):
    early = pl.score_label(["TOP2A"] + ["X"] * 9, markers["G2/M"])
    late = pl.score_label(["X"] * 9 + ["TOP2A"], markers["G2/M"])
    assert early > late


def test_each_program_takes_the_label_its_genes_belong_to(markers):
    table = top_gene_table({
        "1": ["UHRF1", "E2F1", "WDR76", "MCM5"],
        "2": ["TOP2A", "CDK1", "PLK1", "AURKA"],
        "3": ["HSPA1A", "HSPA1B", "DNAJB1", "BAG3"],
    })
    labels = pl.label_programs(table, markers, depth=4, min_hits=2)
    assert dict(zip(labels["program"], labels["label"], strict=True)) == {
        "program_0": "S phase",
        "program_1": "G2/M",
        "program_2": "heat shock",
    }
    assert labels.loc[0, "display"] == "program_0 (S phase)"


def test_a_program_matching_nothing_keeps_its_number(markers):
    table = top_gene_table({"1": ["AAA", "BBB", "CCC", "DDD"]})
    labels = pl.label_programs(table, markers, depth=4, min_hits=2)
    assert labels.loc[0, "label"] == "unnamed"
    assert labels.loc[0, "display"] == "program_0"


def test_one_marker_gene_is_not_enough_to_name_a_program(markers):
    table = top_gene_table({"1": ["TOP2A", "BBB", "CCC", "DDD"]})
    labels = pl.label_programs(table, markers, depth=4, min_hits=2)
    assert labels.loc[0, "label"] == "unnamed"


def test_a_program_count_mismatch_stops_the_run(tmp_path, markers):
    top = tmp_path / "top.tsv"
    top_gene_table({"1": ["UHRF1", "E2F1"], "2": ["TOP2A", "CDK1"]}) \
        .to_csv(top, sep="\t")
    usage = tmp_path / "usage.tsv"
    pd.DataFrame({"barcode": ["c1"], "program_0": [0.5], "program_1": [0.3],
                  "program_2": [0.2]}).to_csv(usage, sep="\t", index=False)
    markers_path = tmp_path / "markers.tsv"
    markers_path.write_text("label\tgenes\nS phase\tUHRF1,E2F1\n")
    with pytest.raises(SystemExit):
        pl.main(["--top-genes", str(top), "--markers", str(markers_path),
                 "--usage", str(usage), "--output", str(tmp_path / "out.tsv")])


@pytest.fixture
def counts():
    """Six libraries, four genes, one of them flat across every library."""
    return pd.DataFrame(
        {"lib1": [100, 10, 500, 50], "lib2": [110, 12, 500, 50],
         "lib3": [90, 8, 500, 50], "lib4": [10, 100, 500, 50],
         "lib5": [12, 110, 500, 50], "lib6": [8, 90, 500, 50]},
        index=["ENSG1.1", "ENSG2.1", "ENSG3.1", "ENSG4.1"])


@pytest.fixture
def symbols():
    return pd.DataFrame({"gene_name": ["UP", "DOWN", "FLAT", "FLAT"]},
                        index=["ENSG1.1", "ENSG2.1", "ENSG3.1", "ENSG4.1"])


@pytest.fixture
def expression(counts, symbols):
    return pbs.z_scores(pbs.log_cpm(pbs.counts_by_symbol(counts, symbols)))


def test_star_summary_rows_are_not_treated_as_genes(symbols):
    counts = pd.DataFrame({"lib1": [5, 100]},
                          index=["N_unmapped", "ENSG1.1"])
    by_symbol = pbs.counts_by_symbol(counts, symbols)
    assert list(by_symbol.index) == ["UP"]


def test_two_ids_with_one_symbol_are_summed(counts, symbols):
    by_symbol = pbs.counts_by_symbol(counts, symbols)
    assert by_symbol.loc["FLAT", "lib1"] == 550


def test_a_gene_with_no_variance_is_dropped_before_scoring():
    """A z-score of a constant gene is a division by zero, not a zero."""
    values = pd.DataFrame({"lib1": [1.0, 5.0], "lib2": [2.0, 5.0]},
                          index=["MOVES", "FLAT"])
    scored = pbs.z_scores(values)
    assert list(scored.index) == ["MOVES"]


def test_z_scores_are_taken_per_gene_across_libraries(counts, symbols):
    scored = pbs.z_scores(pbs.log_cpm(pbs.counts_by_symbol(counts, symbols)))
    assert scored.loc["UP"].mean() == pytest.approx(0.0, abs=1e-9)
    assert scored.loc["UP"].std(ddof=1) == pytest.approx(1.0)
    # The libraries where UP is high are the ones where DOWN is low.
    assert scored.loc["UP", "lib1"] > 0
    assert scored.loc["DOWN", "lib1"] < 0


def test_the_score_separates_the_libraries_the_program_is_high_in(expression):
    scores = pbs.score_libraries(expression, {"program_0": ["UP"]})
    by_library = dict(zip(scores["sample_id"], scores["score"], strict=True))
    assert by_library["lib1"] > 0 > by_library["lib4"]
    assert (scores["genes_used"] == 1).all()


def test_genes_absent_from_the_annotation_are_counted_not_dropped_silently(
        expression):
    scores = pbs.score_libraries(expression,
                                 {"program_0": ["UP", "NOT_A_GENE"]})
    assert (scores["genes_used"] == 1).all()
    assert (scores["genes_wanted"] == 2).all()


def test_a_program_with_no_measurable_gene_is_left_out(expression):
    scores = pbs.score_libraries(
        expression,
        {"program_0": ["UP"], "program_1": ["NOT_A_GENE", "ALSO_NOT"]})
    assert set(scores["program"]) == {"program_0"}


def test_conditions_come_from_the_sample_table(expression):
    scores = pbs.score_libraries(expression, {"program_0": ["UP"]})
    samples = pd.DataFrame({"sample_id": ["lib1", "lib2", "lib3"],
                            "condition_id": ["K700E", "K700E", "chr10"]})
    joined = pbs.with_conditions(scores, samples)
    assert set(joined["condition_id"]) == {"K700E", "chr10"}
    # The libraries missing from the sample table are dropped rather than kept
    # with no condition.
    assert len(joined) == 3


def test_log_cpm_normalises_the_library_size():
    counts = pd.DataFrame({"small": [1, 1], "large": [100, 100]},
                          index=["A", "B"])
    values = pbs.log_cpm(counts)
    assert values.loc["A", "small"] == pytest.approx(values.loc["A", "large"])
    assert values.loc["A", "small"] == pytest.approx(np.log2(5e5 + 1))


@pytest.fixture
def wide_expression():
    """Two hundred genes over eight libraries, spanning a wide expression range."""
    rng = np.random.default_rng(0)
    values = pd.DataFrame(rng.normal(size=(200, 8)),
                          index=[f"G{i}" for i in range(200)],
                          columns=[f"lib{i}" for i in range(8)])
    return values.add(np.linspace(0, 10, 200), axis=0)


def test_a_null_set_matches_the_program_on_size_and_expression(wide_expression):
    bins = pbs.expression_bins(wide_expression)
    present = list(wide_expression.index[::40])
    drawn = pbs.matched_null_sets(present, bins, np.random.default_rng(1),
                                  draws=3)
    assert len(drawn) == 3
    for gene_set in drawn:
        assert len(gene_set) == len(present)
        assert not set(gene_set) & set(present)
        assert sorted(bins.loc[gene_set]) == sorted(bins.loc[present])


def test_a_depleted_bin_borrows_from_its_neighbour(wide_expression):
    """The whole lowest bin is the program, so the null has to look next door."""
    bins = pbs.expression_bins(wide_expression)
    present = list(bins.index[bins == bins.min()])
    drawn = pbs.matched_null_sets(present, bins, np.random.default_rng(1),
                                  draws=1)
    assert len(drawn[0]) == len(present)
    assert set(bins.loc[drawn[0]]) == {bins.min() + 1}


def test_the_null_is_reproducible_from_the_seed(wide_expression):
    genes = {"program_0": list(wide_expression.index[::40])}
    first = pbs.score_null_sets(wide_expression, genes, draws=4, seed=7)
    second = pbs.score_null_sets(wide_expression, genes, draws=4, seed=7)
    pd.testing.assert_frame_equal(first, second)
    assert first["draw"].nunique() == 4
    assert len(first) == 4 * wide_expression.shape[1]
