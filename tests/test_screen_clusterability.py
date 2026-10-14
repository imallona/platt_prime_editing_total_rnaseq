"""screen_clusterability.py on synthetic cells: two planted groups and no groups.

Few draws, so the checks are on direction, not on exact p values. Skipped
without scipy and scikit-learn, which only the mofa environment carries.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("scipy")
pytest.importorskip("sklearn")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import screen_clusterability as sc  # noqa: E402

PROGRAMS = [f"program_{i}" for i in range(6)]


def usage_rows(rng, n, shift):
    """Cells whose usage sums to one, shifted toward the first programs."""
    base = rng.dirichlet(np.ones(len(PROGRAMS)) * 5, size=n)
    base[:, :2] *= 1 + shift
    return base / base.sum(axis=1, keepdims=True)


def write_inputs(directory, rng, planted):
    """Twelve variants plus two controls, 60 cells each, at day d6.

    With `planted`, half the variants sit on one side of the controls and half
    on the other, two groups; without it every variant is drawn from the
    control distribution.
    """
    variants = [f"V{i}" for i in range(12)]
    guides = {f"g{i}": v for i, v in enumerate(variants)}
    guides.update({"gc1": "inter_a", "gc2": "inter_b"})
    cells, usage, assignment = [], [], []
    for guide, variant in guides.items():
        shift = 0.0
        if planted and variant.startswith("V"):
            shift = 1.5 if int(variant[1:]) < 6 else -0.5
        rows = usage_rows(rng, 60, shift)
        for j, row in enumerate(rows):
            barcode = f"{guide}cell{j}"
            cells.append(barcode)
            usage.append([f"{barcode}-d6", *row])
            assignment.append([barcode, 1, guide, "True"])
    usage.append(["other-d4", *usage_rows(rng, 1, 0)[0]])
    pd.DataFrame(usage, columns=["barcode", *PROGRAMS]).to_csv(
        directory / "usage.tsv", sep="\t", index=False)
    pd.DataFrame(assignment, columns=["cell", "moi", "assignment", "tested"]).to_csv(
        directory / "assignments.tsv", sep="\t", index=False)
    names = pd.DataFrame({"target_name": list(guides), "aa_name": list(guides.values()),
                          "category": ["NTC" if v.startswith("inter") else "nonsynonymous"
                                       for v in guides.values()]})
    names.to_csv(directory / "pegrna.csv", sep=";", index=False)


def write_betas(directory, rng):
    """Four variant-days over the programs, one of them ungated."""
    rows = []
    for key in ("A|d4", "A|d6", "B|d6", "C*|d6"):
        for program in PROGRAMS:
            beta = rng.normal(0, 1)
            rows.append({"day": key.split("|")[1], "perturbation": key.split("|")[0],
                         "program": program, "beta": beta, "stderr": 0.2,
                         "pvalue_adj_bh": 0.5 if key == "B|d6" else 0.01})
    pd.DataFrame(rows).to_csv(directory / "betas.tsv", sep="\t", index=False)
    pd.DataFrame({"key": ["A|d4", "A|d6", "C*|d6"], "maxclust_k8": [1, 1, 2]}).to_csv(
        directory / "lab.tsv", sep="\t", index=False)


def run(directory, extra=()):
    sc.main(["--usage", str(directory / "usage.tsv"),
             "--assignments", str(directory / "assignments.tsv"),
             "--pegrna-names", str(directory / "pegrna.csv"),
             "--min-cells", "20", "--max-k", "4", "--permutations", "40",
             "--null-draws", "10", "--bootstraps", "10", "--gap-references", "5",
             "--sigclust-simulations", "40", "--min-node", "4", "--bootstrap-k",
             "--output-dir", str(directory / "out"), *extra])
    return {path.stem: pd.read_table(path) for path in (directory / "out").glob("*.tsv")}


def test_planted_groups_are_found(tmp_path):
    rng = np.random.default_rng(1)
    write_inputs(tmp_path, rng, planted=True)
    out = run(tmp_path)
    dispersion = out["dispersion"].iloc[0]
    assert dispersion["n_variants"] == 12
    assert dispersion["observed"] > dispersion["null_mean"]
    assert dispersion["p"] < 0.1
    root = out["splits"].sort_values("depth").iloc[0]
    assert {root["n_left"], root["n_right"]} == {6, 6}
    assert root["p"] < 0.1
    two = out["bootstrap"].query("k == 2")
    assert two.query("data == 'observed'")["mean_jaccard"].min() > 0.9
    assert out["variant_shift"]["p"].max() < 0.1


def test_no_groups_gives_null_answers(tmp_path):
    rng = np.random.default_rng(2)
    write_inputs(tmp_path, rng, planted=False)
    out = run(tmp_path)
    dispersion = out["dispersion"].iloc[0]
    assert dispersion["p"] > 0.1
    assert out["gap"].query("chosen")["k"].max() <= 2
    assert not out["splits"]["rejected_sequential"].any()


def test_betas_are_gated_and_joined_to_the_lab_labels(tmp_path):
    rng = np.random.default_rng(3)
    write_inputs(tmp_path, rng, planted=False)
    write_betas(tmp_path, rng)
    out = run(tmp_path, ["--betas", str(tmp_path / "betas.tsv"),
                         "--lab-clusters", str(tmp_path / "lab.tsv"), "--min-node", "3"])
    clusters = out["clusters"].query("set == 'betas_gated' and k == 2")
    assert sorted(clusters["variant"]) == ["A|d4", "A|d6", "Cter|d6"]
    assert clusters.set_index("variant")["lab_cluster"].to_dict() == {
        "A|d4": 1, "A|d6": 1, "Cter|d6": 2}
    assert set(out["sets"]["set"]) == {"d6_all_cells", "betas_gated"}


def test_clr_is_zero_at_the_control_level():
    means = np.array([[0.5, 0.5], [0.25, 0.75], [0.75, 0.25]])
    is_control = np.array([False, True, True])
    clr = sc.clr_against_controls(means, is_control)
    assert np.allclose(clr[is_control].mean(axis=0), 0)
    assert clr[0, 0] == pytest.approx(0, abs=1e-6)


def test_benjamini_hochberg_matches_the_textbook():
    assert np.allclose(sc.benjamini_hochberg(np.array([0.01, 0.04, 0.03])),
                       [0.03, 0.04, 0.04])
