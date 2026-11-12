"""similarity.R: the per readout profiles and the tests over their pairwise similarity.

Synthetic tables with the answer planted, since each function returns a number
that looks reasonable whatever it did.
"""

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def report_rscript():
    candidates = [os.environ.get("RSCRIPT"),
                  Path.home() / "miniconda3" / "envs" / "sf3b1-qc-report" / "bin" / "Rscript"]
    return next((str(c) for c in candidates if c and Path(c).exists()), None)


RSCRIPT = report_rscript()
pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="needs the sf3b1-qc-report Rscript")

SETUP = r"""
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
setwd(ROOT)
source("workflow/report/correlations.R")
source("workflow/report/similarity.R")
set.seed(1)

# Three edits and two controls, three replicates each.
samples <- tibble(
  sample_id = paste0(rep(c("A", "B", "C", "ctrl1", "ctrl2"), each = 3), "_r",
                     rep(1:3, 5)),
  condition_id = rep(c("A", "B", "C", "ctrl1", "ctrl2"), each = 3),
  replicate = rep(paste0("r", 1:3), 5),
  group = rep(c("edited", "edited", "edited", "control", "control"), each = 3))
"""


def run_r(tmp_path, body):
    script = tmp_path / "probe.R"
    script.write_text(f'ROOT <- "{ROOT}"\n' + SETUP + body)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2500:]
    return result.stdout.split()


def test_a_profile_is_the_shift_away_from_the_controls(tmp_path):
    """Controls sit at zero and an edit carries its own offset."""
    out = run_r(tmp_path, """
        values <- matrix(0, 4, 15, dimnames = list(paste0("f", 1:4), samples$sample_id))
        values[, samples$condition_id == "A"] <- 2
        values[, samples$condition_id == "B"] <- -1
        profiles <- condition_profiles(values, samples)
        cat(nrow(profiles), sort(rownames(profiles)), profiles["A", 1], profiles["B", 1],
            profiles["C", 1])
    """)
    assert out[:4] == ["3", "A", "B", "C"]
    assert [float(v) for v in out[4:]] == [2, -1, 0]


def test_only_the_named_replicates_enter_a_profile(tmp_path):
    """The split-library test needs replicate selection to actually select."""
    out = run_r(tmp_path, """
        values <- matrix(0, 2, 15, dimnames = list(c("f1", "f2"), samples$sample_id))
        values["f1", "A_r1"] <- 6
        cat(condition_profiles(values, samples)["A", "f1"],
            condition_profiles(values, samples, "r1")["A", "f1"],
            condition_profiles(values, samples, c("r2", "r3"))["A", "f1"])
    """)
    assert [float(v) for v in out] == [2, 6, 0]


def test_usage_profiles_are_zero_at_the_control_level(tmp_path):
    out = run_r(tmp_path, """
        usage <- expand_grid(variant = c("K700E", "G241*", "inter_a", "inter_b"),
                             program = c("program_0", "program_1")) %>%
          mutate(subset = "all_moi1", n_cells = 200,
                 mean_usage = c(0.8, 0.2, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5))
        profiles <- usage_profiles(usage)
        cat(sort(rownames(profiles)), round(profiles["G241ter", 1], 6),
            round(profiles["K700E", 1], 3))
    """)
    assert out[:2] == ["G241ter", "K700E"]
    assert float(out[2]) == 0
    # The centred log ratio halves a two-program contrast: log2(0.8/0.2) / 2.
    assert float(out[3]) == pytest.approx(1.0, abs=0.01)


def test_a_variant_under_the_cell_floor_is_dropped(tmp_path):
    out = run_r(tmp_path, """
        usage <- expand_grid(variant = c("A", "B", "inter_a"),
                             program = c("program_0", "program_1")) %>%
          mutate(subset = "all_moi1", mean_usage = 0.5,
                 n_cells = rep(c(300, 40, 300), each = 2))
        cat(rownames(usage_profiles(usage, min_cells = 100)))
    """)
    assert out == ["A"]


def test_the_partial_mantel_removes_a_shared_driver(tmp_path):
    """x and y both follow z, so nothing is left once z is held fixed."""
    out = run_r(tmp_path, """
        labels <- paste0("e", 1:12)
        severity <- outer(1:12, 1:12, function(a, b) abs(a - b))
        dimnames(severity) <- list(labels, labels)
        noise <- function() { m <- matrix(runif(144), 12, 12)
          m <- (m + t(m)) / 2; dimnames(m) <- list(labels, labels); m }
        x <- severity + noise() * 2
        y <- severity + noise() * 2
        raw <- mantel_spearman(labels, x, y, draws = 200)
        partial <- partial_mantel_spearman(labels, x, y, severity, draws = 200)
        cat(round(raw$rho, 2), round(partial$rho, 2), raw$n_pairs)
    """)
    raw, partial, pairs = float(out[0]), float(out[1]), int(out[2])
    assert raw > 0.6
    assert abs(partial) < 0.3
    assert pairs == 66


def test_leaving_one_edit_out_exposes_a_result_one_edit_carries(tmp_path):
    """One far-out edit carries the agreement; without it nothing is left."""
    out = run_r(tmp_path, """
        labels <- paste0("e", 1:8)
        noisy <- function() {
          m <- matrix(runif(64, 1, 2), 8, 8)
          m <- (m + t(m)) / 2
          diag(m) <- 0
          dimnames(m) <- list(labels, labels)
          m
        }
        x <- noisy()
        y <- noisy()
        far <- setdiff(labels, "e1")
        x["e1", far] <- x[far, "e1"] <- 6
        y["e1", far] <- y[far, "e1"] <- 6
        whole <- mantel_spearman(labels, x, y, draws = 500)
        loo <- mantel_leave_one_out(labels, x, y, draws = 500)
        weakest <- loo[which.min(loo$rho), ]
        cat(round(whole$rho, 2), whole$p_value, round(weakest$rho, 2),
            weakest$p_value, weakest$left_out)
    """)
    whole_rho, whole_p, weakest_rho, weakest_p, weakest = out
    assert float(whole_rho) > 0.5
    assert float(whole_p) < 0.05
    assert float(weakest_rho) < 0.35
    assert float(weakest_p) > 0.1
    assert weakest == "e1"


def test_nearest_neighbour_agreement_counts_matching_partners(tmp_path):
    out = run_r(tmp_path, """
        labels <- paste0("e", 1:6)
        square <- function(positions) {
          d <- as.matrix(dist(positions))
          dimnames(d) <- list(labels, labels)
          d
        }
        # Pairs (e1, e2), (e3, e4), (e5, e6) in the first geometry; the second
        # pairs each edit with a different partner.
        first <- square(c(0, 0.1, 5, 5.1, 10, 10.1))
        second <- square(c(0, 5, 10, 0.1, 5.1, 10.1))
        same <- nearest_neighbour_agreement(labels, first, first, draws = 200)
        other <- nearest_neighbour_agreement(labels, first, second, draws = 200)
        cat(same$share, round(same$expected, 2), other$share)
    """)
    assert float(out[0]) == 1
    assert float(out[1]) == pytest.approx(0.2)
    assert float(out[2]) == 0


def test_permanova_separates_planted_groups(tmp_path):
    out = run_r(tmp_path, """
        labels <- paste0("e", 1:10)
        groups <- rep(1:2, each = 5)
        centre <- matrix(rep(groups * 8, 4), 10, 4)
        values <- centre + matrix(rnorm(40), 10, 4)
        rownames(values) <- labels
        planted <- permanova(dist(values), groups, draws = 200)
        shuffled <- permanova(dist(values), sample(groups), draws = 200)
        cat(round(planted$f, 1), planted$p_value, round(shuffled$f, 2))
    """)
    assert float(out[0]) > 10
    assert float(out[1]) < 0.05
    assert float(out[2]) < float(out[0])


def test_the_separation_ratio_is_one_without_an_edit_effect(tmp_path):
    out = run_r(tmp_path, """
        condition <- rep(c("A", "B", "C"), each = 3)
        noise <- as.matrix(dist(rnorm(9)))
        apart <- as.matrix(dist(rep(c(0, 10, 20), each = 3) + rnorm(9, sd = 0.1)))
        cat(round(separation_ratio(noise, condition, draws = 200)$ratio, 1),
            round(separation_ratio(apart, condition, draws = 200)$ratio, 0),
            separation_ratio(apart, condition, draws = 200)$p_value < 0.05)
    """)
    assert float(out[0]) == pytest.approx(1, abs=0.6)
    assert float(out[1]) > 10
    assert out[2] == "TRUE"


def test_correlation_distance_ignores_effect_size(tmp_path):
    """Two edits with the same pattern are alike however small one of them is."""
    out = run_r(tmp_path, """
        profiles <- rbind(big = c(4, -4, 2, -2), small = c(0.4, -0.4, 0.2, -0.2),
                          other = c(-1, 1, -3, 3))
        d <- correlation_distance(profiles)
        cat(round(d["big", "small"], 6), round(d["big", "other"], 2) > 1)
    """)
    assert float(out[0]) == 0
    assert out[1] == "TRUE"


def test_split_controls_remove_the_correlation_shared_controls_induce(tmp_path):
    """Edits without an effect correlate through pooled controls, not through split ones."""
    out = run_r(tmp_path, """
        values <- matrix(rnorm(4000 * 15), 4000, 15,
                         dimnames = list(paste0("f", 1:4000), samples$sample_id))
        pooled <- cor(t(condition_profiles(values, samples)))["A", "B"]
        split <- split_control_correlation(values, samples, c("A", "B", "C"))
        cat(pooled, split["A", "B"], split["A", "A"])
    """)
    pooled, split, diagonal = map(float, out)
    assert pooled == pytest.approx(1 / 3, abs=0.05)
    assert split == pytest.approx(0, abs=0.05)
    assert diagonal == 1


def test_split_controls_keep_a_shared_effect(tmp_path):
    """A and B carry one planted programme, C none."""
    out = run_r(tmp_path, """
        values <- matrix(rnorm(4000 * 15, sd = 0.3), 4000, 15,
                         dimnames = list(paste0("f", 1:4000), samples$sample_id))
        programme <- rnorm(4000)
        values[, samples$condition_id %in% c("A", "B")] <-
          values[, samples$condition_id %in% c("A", "B")] + programme
        split <- split_control_correlation(values, samples, c("A", "B", "C"))
        cat(split["A", "B"], split["A", "C"])
    """)
    shared, unrelated = map(float, out)
    assert shared > 0.9
    assert abs(unrelated) < 0.1


def test_log_cpm_does_not_depend_on_library_size(tmp_path):
    out = run_r(tmp_path, """
        counts <- tibble(gene_id = c("g1", "g2"), deep = c(3000, 7000) * 100,
                         shallow = c(3000, 7000) * 50)
        log_cpm <- library_log_cpm(counts)
        cat(log_cpm["g1", "deep"] - log_cpm["g1", "shallow"], 2^log_cpm["g1", "deep"])
    """)
    difference, cpm = map(float, out)
    assert difference == pytest.approx(0, abs=1e-3)
    assert cpm == pytest.approx(3e5, rel=1e-3)
