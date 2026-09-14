"""mixscape_challenge.py's pure parts, and the report functions of mixscape_challenge.R."""

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import mixscape_challenge as mc  # noqa: E402


def labels():
    return pd.Series(["NTC"] * 10 + ["K700E"] * 4 + ["A708V"] * 3)


def test_settings_parse_to_name_and_both_thresholds():
    assert mc.parse_settings("lab=5:0.3; relaxed=2:0.1") == [("lab", 5, 0.3),
                                                            ("relaxed", 2, 0.1)]


@pytest.mark.parametrize("text", ["lab=5", "lab=5:0.3;lab=2:0.1", ""])
def test_malformed_or_repeated_settings_are_refused(text):
    with pytest.raises(ValueError):
        mc.parse_settings(text)


def test_fake_sizes_keep_half_as_a_word():
    assert mc.parse_fake_sizes("half, 400") == ["half", 400]


def test_half_relabels_half_of_the_controls_and_nothing_else():
    relabelled = mc.relabel_fake(labels(), "half", seed=3)
    assert (relabelled == mc.FAKE).sum() == 5
    assert (relabelled == "NTC").sum() == 5
    assert (relabelled[labels() != "NTC"] == labels()[labels() != "NTC"]).all()


def test_the_same_seed_picks_the_same_cells():
    first = mc.relabel_fake(labels(), 4, seed=7)
    assert first.equals(mc.relabel_fake(labels(), 4, seed=7))
    assert (first == mc.FAKE).sum() == 4


@pytest.mark.parametrize("size", [0, 10, 11])
def test_a_size_leaving_no_control_is_refused(size):
    with pytest.raises(ValueError):
        mc.relabel_fake(labels(), size, seed=1)


def test_class_counts_leave_out_the_control_and_divide_over_called_cells():
    perturbation = ["NTC", "NTC", "K700E", "K700E", "K700E", "A708V"]
    classes = ["NTC", "NTC", "KO", "KO", "NP", "NP"]
    counts = mc.class_counts(perturbation, classes).set_index("perturbation")
    assert list(counts.index) == ["A708V", "K700E"]
    assert counts.loc["K700E", ["n_cells", "ko", "np"]].tolist() == [3, 2, 1]
    assert counts.loc["K700E", "ko_fraction"] == pytest.approx(2 / 3)
    assert counts.loc["A708V", "ko_fraction"] == 0


def report_rscript():
    candidates = [os.environ.get("RSCRIPT"),
                  Path.home() / "miniconda3" / "envs" / "sf3b1-qc-report" / "bin" / "Rscript"]
    return next((str(c) for c in candidates if c and Path(c).exists()), None)


RSCRIPT = report_rscript()

R_PROBE = r"""
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
source(file.path(ROOT, "workflow/report/mixscape_challenge.R"))
null_calls <- tibble(replicate = c(1, 2, 1, 2), fake_size = c("half", "half", "400", "400"),
                     setting = "lab", n_control = 1000, n_fake = c(1000, 1000, 400, 400),
                     ko = c(10, 30, 0, 4), np = c(990, 970, 400, 396),
                     ko_fraction = c(0.01, 0.03, 0, 0.01))
rate <- null_false_call_rate(null_calls)
summary <- tibble(day = c(6, 6, 6, 6, 6, 4), variant = c("K700E", "A708V", "G241*", "L544P", "W658C", "K700E"),
                  editing = c(35, 54, 29, 45, 25, 20), mixscape_percent = c(73, 12, 50, 16, 56, 1))
editing <- editing_at_day(summary, "d6")
settings_calls <- tibble(setting = "lab", perturbation = c("K700E", "A708V", "G241*", "L544P", "W658C", "R387W"),
                         n_cells = 100, ko = c(70, 10, 50, 15, 55, 3), np = 100 - ko,
                         ko_fraction = ko / 100)
pertperm <- tibble(cell_type = "d6", perturbation = c("K700E", "A708V", "G241*"),
                   z_l2 = c(20, 2, 15), qval_l2_sam = c(0.001, 0.2, 0.001))
padj <- tibble(gene = c("g1", "g2", "g3"), K700E = c(0.01, 0.02, 0.9), A708V = c(0.5, 0.9, 0.04))
effects <- ko_free_effects(editing, pertperm, padj, "d6")
features <- tibble(edit = c("K700E", "A708V", "G241ter", "L544P", "W658C"),
                   de_total = c(4642, 391, 4608, 51, 1657), events_total = c(947, 66, 4860, 36, 508))
correlations <- effect_correlations(effects, features)
plots <- list(panel_null_false_calls(null_calls), panel_null_false_calls(NULL),
              panel_settings_against_editing(settings_calls, editing),
              panel_effect_against_editing(effects),
              panel_effect_against_editing(ko_free_effects(editing)),
              panel_effect_against_bulk(effects, features), panel_effect_against_bulk(effects, NULL))
pdf(NULL); for (p in plots) invisible(ggplot_build(p))
k <- effects[effects$variant == "K700E", ]
cat(rate$ko_percent_mean[rate$fake_size == "half"], rate$ko_percent_max[rate$fake_size == "400"],
    nrow(editing), "G241ter" %in% editing$variant,
    k$pertperm_z, k$screen_de_genes, round(k$screen_de_per_edited, 3),
    is.na(effects$pertperm_z[effects$variant == "L544P"]),
    settings_against_editing(settings_calls, editing)$n,
    all(c("de_total", "events_total") %in% correlations$against),
    all(vapply(plots, inherits, TRUE, "ggplot")), "\n")
"""


@pytest.mark.skipif(RSCRIPT is None, reason="needs the sf3b1-qc-report Rscript")
def test_the_report_functions_join_on_bulk_names_and_handle_missing_tables(tmp_path):
    script = tmp_path / "probe.R"
    script.write_text(f'ROOT <- "{ROOT}"\n' + R_PROBE)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2000:]
    values = result.stdout.split()
    assert values == ["2", "1", "5", "TRUE", "20", "2", "5.714", "TRUE", "5", "TRUE", "TRUE"]
