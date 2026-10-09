"""Tests for cnmf_usage.py.

Covers the three joins it makes: usage barcodes carry a day suffix and guide
assignments do not, and the guide reaches a variant name through a third table.
Also covers the two cell subsets and the per-cell spread.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import cnmf_usage as cu  # noqa: E402

PROGRAMMES = ["program_0", "program_1"]


def write_usage(directory):
    """Six cells over two days, so the day filter has something to remove."""
    rows = [
        ("cell1-d6", 0.4, 0.6), ("cell2-d6", 0.5, 0.5), ("cell3-d6", 0.6, 0.4),
        ("cell4-d6", 0.1, 0.9), ("cell5-d6", 0.2, 0.8),
        ("cell1-d4", 0.9, 0.1),
    ]
    path = directory / "usage.tsv"
    pd.DataFrame(rows, columns=["barcode", *PROGRAMMES]).to_csv(
        path, sep="\t", index=False)
    return path


def write_assignments(directory):
    """cell6 carries two guides and cell7 was not tested, so both are dropped."""
    rows = [
        ("cell1", 1, "gA", "true"), ("cell2", 1, "gA", "true"),
        ("cell3", 1, "gB", "true"), ("cell4", 1, "gB", "true"),
        ("cell5", 1, "gB", "true"), ("cell6", 2, "gA|gB", "true"),
        ("cell7", 1, "gA", "false"),
    ]
    path = directory / "assignments.tsv"
    pd.DataFrame(rows, columns=["cell", "moi", "assignment", "tested"]).to_csv(
        path, sep="\t", index=False)
    return path


def write_pegrna(directory):
    path = directory / "pegrna.csv"
    path.write_text("target_name;aa_name;category\n"
                    "gA;K700E;nonsynonymous\ngB;T358A;nonsynonymous\n")
    return path


def write_annotations(directory):
    """cell1 and cell3 perturbed; cell5 is on another day and must not leak."""
    rows = [
        ("cell1-d6", "d6", "K700E", "KO"), ("cell2-d6", "d6", "K700E", "NP"),
        ("cell3-d6", "d6", "T358A", "KO"), ("cell4-d6", "d6", "T358A", "NP"),
        ("cell5-d4", "d4", "T358A", "KO"),
    ]
    path = directory / "annotations.tsv"
    pd.DataFrame(rows, columns=["barcode", "day", "perturbation",
                                "mixscape_class_global"]).to_csv(
        path, sep="\t", index=False)
    return path


def test_read_usage_keeps_one_day_and_strips_the_suffix(tmp_path):
    usage = cu.read_usage(write_usage(tmp_path), "d6")
    assert list(usage.index) == ["cell1", "cell2", "cell3", "cell4", "cell5"]
    assert list(usage.columns) == PROGRAMMES


def test_read_guides_drops_multiplets_and_untested(tmp_path):
    names = cu.read_variant_names(write_pegrna(tmp_path))
    guides = cu.read_guides(write_assignments(tmp_path), names)
    assert dict(guides) == {"cell1": "K700E", "cell2": "K700E",
                            "cell3": "T358A", "cell4": "T358A",
                            "cell5": "T358A"}


def test_read_guides_drops_a_guide_missing_from_the_name_table(tmp_path):
    guides = cu.read_guides(write_assignments(tmp_path), {"gA": "K700E"})
    assert set(guides) == {"K700E"}


def test_summarise_means_and_counts(tmp_path):
    usage = cu.read_usage(write_usage(tmp_path), "d6")
    names = cu.read_variant_names(write_pegrna(tmp_path))
    guides = cu.read_guides(write_assignments(tmp_path), names)
    out = cu.summarise(usage, guides, cu.ALL_CELLS)
    k700e = out[(out["variant"] == "K700E") & (out["program"] == "program_0")]
    assert k700e["mean_usage"].iloc[0] == 0.45
    assert k700e["n_cells"].iloc[0] == 2
    t358a = out[(out["variant"] == "T358A") & (out["program"] == "program_0")]
    assert t358a["n_cells"].iloc[0] == 3


def test_per_cell_spread_is_pooled_over_variants(tmp_path):
    usage = cu.read_usage(write_usage(tmp_path), "d6")
    names = cu.read_variant_names(write_pegrna(tmp_path))
    guides = cu.read_guides(write_assignments(tmp_path), names)
    spread = cu.per_cell_spread(usage, guides, cu.ALL_CELLS)
    assert set(spread["program"]) == set(PROGRAMMES)
    assert spread["n_cells_total"].unique().tolist() == [5]
    expected = pd.Series([0.4, 0.5, 0.6, 0.1, 0.2]).std(ddof=1)
    assert abs(spread.loc[spread["program"] == "program_0",
                          "sd_per_cell"].iloc[0] - expected) < 1e-12


def run_main(tmp_path, with_annotations):
    usage_out = tmp_path / "usage_by_variant.tsv"
    spread_out = tmp_path / "spread.tsv"
    argv = ["--usage", str(write_usage(tmp_path)),
            "--assignments", str(write_assignments(tmp_path)),
            "--pegrna-names", str(write_pegrna(tmp_path)),
            "--day", "d6",
            "--usage-output", str(usage_out),
            "--spread-output", str(spread_out)]
    if with_annotations:
        argv += ["--annotations", str(write_annotations(tmp_path))]
    cu.main(argv)
    return pd.read_table(usage_out), pd.read_table(spread_out)


def test_days_are_pooled_with_the_assignments_of_each_day(tmp_path):
    """cell1 carries gA on d6 and gB on d4, so the day decides its variant."""
    d4 = tmp_path / "assignments_d4.tsv"
    pd.DataFrame([("cell1", 1, "gB", "true")],
                 columns=["cell", "moi", "assignment", "tested"]).to_csv(
        d4, sep="\t", index=False)
    usage_out = tmp_path / "usage_all_days.tsv"
    cu.main(["--usage", str(write_usage(tmp_path)),
             "--assignments", str(d4), str(write_assignments(tmp_path)),
             "--pegrna-names", str(write_pegrna(tmp_path)),
             "--day", "d4", "d6",
             "--usage-output", str(usage_out),
             "--spread-output", str(tmp_path / "spread_all_days.tsv")])
    usage = pd.read_table(usage_out)
    first = usage[usage["program"] == PROGRAMMES[0]].set_index("variant")
    assert first.loc["K700E", "n_cells"] == 2
    assert first.loc["T358A", "n_cells"] == 4
    assert abs(first.loc["T358A", "mean_usage"] - (0.6 + 0.1 + 0.2 + 0.9) / 4) < 1e-12


def test_days_and_assignments_must_pair(tmp_path):
    with pytest.raises(ValueError):
        cu.main(["--usage", str(write_usage(tmp_path)),
                 "--assignments", str(write_assignments(tmp_path)),
                 "--pegrna-names", str(write_pegrna(tmp_path)),
                 "--day", "d4", "d6",
                 "--usage-output", str(tmp_path / "u.tsv"),
                 "--spread-output", str(tmp_path / "s.tsv")])


def test_main_without_annotations_writes_one_subset(tmp_path):
    usage, spread = run_main(tmp_path, with_annotations=False)
    assert usage["subset"].unique().tolist() == [cu.ALL_CELLS]
    assert spread["subset"].unique().tolist() == [cu.ALL_CELLS]


def test_main_with_annotations_adds_the_perturbed_subset(tmp_path):
    usage, _ = run_main(tmp_path, with_annotations=True)
    assert sorted(usage["subset"].unique()) == [cu.ALL_CELLS, cu.PERTURBED]
    perturbed = usage[usage["subset"] == cu.PERTURBED]
    # cell1 and cell3 are the KO calls on d6; cell5 is KO on d4 and stays out.
    assert perturbed["n_cells"].unique().tolist() == [1]
    assert sorted(perturbed["variant"].unique()) == ["K700E", "T358A"]


def test_perturbed_subset_is_a_subset_of_all_cells(tmp_path):
    usage, _ = run_main(tmp_path, with_annotations=True)
    totals = usage.groupby("subset")["n_cells"].max()
    assert totals[cu.PERTURBED] <= totals[cu.ALL_CELLS]
