"""Provenance of the cNMF top gene table.

Two silent faults: the top genes ranked on the raw loadings rather than the
z-scored spectra, which returns the housekeeping genes and renames every
program, and the top gene columns paired with the wrong program, which the
count check in ADR 0016 does not catch.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import cnmf_provenance as cp  # noqa: E402

GENES = [f"G{index:03d}" for index in range(60)]
PROGRAMS = [f"program_{index}" for index in range(3)]


def matrices(seed=0):
    """Scores and loadings that rank the genes differently, and the true top genes."""
    generator = np.random.default_rng(seed)
    scores = pd.DataFrame(generator.normal(size=(3, len(GENES))),
                          index=PROGRAMS, columns=GENES)
    loadings = pd.DataFrame(generator.normal(size=(3, len(GENES))),
                            index=PROGRAMS, columns=GENES)
    top = pd.DataFrame({str(position + 1): cp.ranked_genes(scores, program, 10)
                        for position, program in enumerate(PROGRAMS)})
    return top, scores, loadings


def write(tmp_path, top, scores, loadings, usage=None):
    paths = {}
    for name, frame in (("top", top), ("scores", scores),
                        ("loadings", loadings)):
        paths[name] = tmp_path / f"{name}.tsv"
        frame.to_csv(paths[name], sep="\t")
    if usage is not None:
        paths["usage"] = tmp_path / "usage.tsv"
        usage.to_csv(paths["usage"], sep="\t")
    paths["out"] = tmp_path / "verdict.tsv"
    return paths


def run(paths, depth=10, usage=True):
    argv = ["--top-genes", str(paths["top"]),
            "--spectra-scores", str(paths["scores"]),
            "--loadings", str(paths["loadings"]),
            "--output", str(paths["out"]), "--depth", str(depth)]
    if usage and "usage" in paths:
        argv += ["--usage", str(paths["usage"])]
    cp.main(argv)
    return pd.read_table(paths["out"])


def test_the_scored_ranking_is_recognised(tmp_path):
    table = run(write(tmp_path, *matrices()))
    assert list(table.columns) == cp.COLUMNS
    assert table["same_order_spectra_scores"].all()
    assert (table["shared_spectra_scores"] == 10).all()


def test_the_raw_loadings_are_not_the_same_ranking(tmp_path):
    table = run(write(tmp_path, *matrices()))
    assert not table["same_order_loadings"].any()
    assert (table["shared_loadings"] < 10).all()


def test_columns_paired_with_the_wrong_program_are_caught(tmp_path):
    top, scores, loadings = matrices()
    top = top[["2", "1", "3"]]
    top.columns = ["1", "2", "3"]
    with pytest.raises(SystemExit, match="not the spectra scores in order"):
        run(write(tmp_path, top, scores, loadings))


def test_a_ranking_on_the_loadings_is_caught(tmp_path):
    top, scores, loadings = matrices()
    top = pd.DataFrame({str(p + 1): cp.ranked_genes(loadings, program, 10)
                        for p, program in enumerate(PROGRAMS)})
    with pytest.raises(SystemExit, match="not the spectra scores in order"):
        run(write(tmp_path, top, scores, loadings))


def test_a_program_count_mismatch_is_caught(tmp_path):
    top, scores, loadings = matrices()
    with pytest.raises(SystemExit, match="top gene columns against"):
        run(write(tmp_path, top[["1", "2"]], scores, loadings))


def test_a_depth_past_the_table_is_caught(tmp_path):
    with pytest.raises(SystemExit, match="fewer than the depth"):
        run(write(tmp_path, *matrices()), depth=30)


def test_the_deprecated_prefix_is_stripped_on_both_sides(tmp_path):
    top, scores, loadings = matrices()
    renamed = {GENES[0]: f"DEPRECATED_{GENES[0]}"}
    scores = scores.rename(columns=renamed)
    loadings = loadings.rename(columns=renamed)
    table = run(write(tmp_path, top, scores, loadings))
    assert table["same_order_spectra_scores"].all()


def usage_frame(rows=5, normalised=True):
    generator = np.random.default_rng(1)
    values = generator.random((rows, 3))
    if normalised:
        values = values / values.sum(axis=1, keepdims=True)
    return pd.DataFrame(values, index=[f"cell{index}" for index in range(rows)],
                        columns=PROGRAMS)


def test_a_normalised_usage_matrix_passes(tmp_path):
    paths = write(tmp_path, *matrices(), usage=usage_frame())
    run(paths)


def test_a_raw_usage_matrix_is_caught(tmp_path):
    paths = write(tmp_path, *matrices(), usage=usage_frame(normalised=False))
    with pytest.raises(SystemExit, match="do not sum to 1"):
        run(paths)
