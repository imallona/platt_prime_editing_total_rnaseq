"""Tests for the per-gene table under the programme scores.

The join is the risk: a programme gene absent from the differential expression
table, or a gene with no cryptic acceptor, has to come back as a dropped row and
a zero rather than as a silent NA that a plot then draws as a gap.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import programme_gene_effects as pge


@pytest.fixture
def expression():
    rows = []
    for condition, logfc in (("K700E", 1.5), ("A708V", -0.2)):
        for gene, fdr in (("UHRF1", 0.001), ("TOP2A", 0.9), ("SUGP1", 0.02)):
            rows.append({"gene_name": gene, "logFC": logfc, "FDR": fdr,
                         "condition_id": condition,
                         "contrast": f"{condition}_vs_intergenic"})
    return pd.DataFrame(rows)


@pytest.fixture
def cryptic():
    return pd.DataFrame([
        {"condition_id": "K700E", "gene_symbol": "SUGP1", "cryptic_events": 3},
    ])


def test_the_condition_comes_off_the_contrast_name():
    assert pge.condition_of("K700E_vs_intergenic") == "K700E"
    assert pge.condition_of("chr10_vs_chr6a") == "chr10"


def test_deprecated_symbols_lose_their_prefix():
    table = pd.DataFrame({"1": ["DEPRECATED_HSPA1A", "DNAJB1"]})
    assert pge.programme_genes(table, 2)["program_0"] == ["HSPA1A", "DNAJB1"]


def test_programmes_keep_the_column_order_of_the_top_gene_table():
    table = pd.DataFrame({"1": ["A"], "2": ["B"], "3": ["C"]})
    assert list(pge.programme_genes(table, 1)) == ["program_0", "program_1",
                                                   "program_2"]


def test_one_row_per_programme_gene_and_edit(expression, cryptic):
    genes = {"program_0": ["UHRF1", "TOP2A"], "program_1": ["SUGP1"]}
    effects = pge.gene_effects(genes, expression, cryptic)
    assert len(effects) == 6
    assert list(effects.columns) == pge.COLUMNS
    assert set(effects["condition_id"]) == {"K700E", "A708V"}


def test_a_gene_in_two_programmes_appears_under_each(expression, cryptic):
    genes = {"program_0": ["UHRF1"], "program_1": ["UHRF1"]}
    effects = pge.gene_effects(genes, expression, cryptic)
    assert sorted(effects["programme"].unique()) == ["program_0", "program_1"]
    assert len(effects) == 4


def test_a_gene_without_a_cryptic_acceptor_counts_zero_not_missing(expression,
                                                                   cryptic):
    genes = {"program_0": ["UHRF1", "SUGP1"]}
    effects = pge.gene_effects(genes, expression, cryptic)
    assert effects["cryptic_events"].isna().sum() == 0
    sugp1 = effects[(effects["gene"] == "SUGP1")
                    & (effects["condition_id"] == "K700E")]
    assert sugp1["cryptic_events"].item() == 3
    uhrf1 = effects[effects["gene"] == "UHRF1"]
    assert (uhrf1["cryptic_events"] == 0).all()


def test_a_programme_gene_absent_from_the_annotation_is_dropped(expression,
                                                               cryptic):
    genes = {"program_0": ["UHRF1", "NOT_A_GENE"]}
    effects = pge.gene_effects(genes, expression, cryptic)
    assert set(effects["gene"]) == {"UHRF1"}


def test_no_programme_gene_gives_the_columns_and_no_rows(expression, cryptic):
    assert list(pge.gene_effects({}, expression, cryptic).columns) == pge.COLUMNS


def test_cryptic_counts_are_distinct_events_per_gene_and_edit():
    sites = pd.DataFrame({
        "contrast": ["K700E_vs_intergenic"] * 3 + ["A708V_vs_intergenic"],
        "role": ["cryptic", "cryptic", "canonical", "cryptic"],
        "gene_symbol": ["SUGP1", "SUGP1", "SUGP1", "SUGP1"],
        "event_id": [1, 2, 3, 4],
    })
    counts = pge.cryptic_counts(sites)
    assert counts.loc[counts["condition_id"] == "K700E",
                      "cryptic_events"].item() == 2
    assert counts.loc[counts["condition_id"] == "A708V",
                      "cryptic_events"].item() == 1


def test_the_same_event_counted_once_per_gene():
    sites = pd.DataFrame({
        "contrast": ["K700E_vs_intergenic"] * 2,
        "role": ["cryptic", "cryptic"],
        "gene_symbol": ["SUGP1", "SUGP1"],
        "event_id": [7, 7],
    })
    assert pge.cryptic_counts(sites)["cryptic_events"].item() == 1


def test_the_contrast_name_comes_from_the_file(tmp_path):
    path = tmp_path / "edger_dge_results_K700E_vs_intergenic.tsv"
    pd.DataFrame({"gene_name": ["UHRF1"], "logFC": [1.0], "FDR": [0.01],
                  "logCPM": [5.0]}).to_csv(path, sep="\t", index=False)
    table = pge.read_differential_expression([str(path)])
    assert table["condition_id"].item() == "K700E"
    assert table["contrast"].item() == "K700E_vs_intergenic"
    assert "logCPM" not in table.columns


def test_no_differential_tables_gives_an_empty_frame_with_columns():
    table = pge.read_differential_expression([])
    assert len(table) == 0
    assert "logFC" in table.columns
