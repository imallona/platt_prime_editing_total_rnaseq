"""The expression-aware comparisons and panels of questions.Rmd, on synthetic tables."""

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
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
setwd(ROOT)
source("workflow/report/theme.R")
source("workflow/report/correlations.R")
source("workflow/report/questions_panels.R")
set.seed(3)
"""


def run_r(tmp_path, body):
    script = tmp_path / "probe.R"
    script.write_text(f'ROOT <- "{ROOT}"\n' + SETUP + body)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2500:]
    return result.stdout.split()


# Two edits, 4000 genes. DE and splicing both depend on expression only, so the
# raw odds ratio is above 1 and the within-decile one is not.
EXPRESSION_ONLY = r"""
genes <- sprintf("g%d", 1:4000)
log_cpm <- rnorm(4000, 4, 2)
make_edit <- function(edit) {
  probability <- plogis(-4 + 0.9 * (log_cpm - 4))
  tibble(condition_id = edit, gene_name = genes, logCPM = log_cpm,
         FDR = ifelse(runif(4000) < probability, 0.01, 0.5),
         spliced = runif(4000) < probability)
}
edits <- bind_rows(make_edit("A"), make_edit("B"))
dge <- edits %>% select(condition_id, gene_name, logCPM, FDR)
spliced <- edits %>% filter(spliced) %>% transmute(condition_id, gene = gene_name)
gene_table <- expression_gene_table(dge, spliced, fdr = 0.05)
"""


def test_the_matched_odds_ratio_removes_an_overlap_that_expression_alone_explains(tmp_path):
    out = run_r(tmp_path, EXPRESSION_ONLY + r"""
overlap <- stratified_overlap(gene_table)
# Ten deciles leave some expression spread inside each, so most, not all, of
# the log odds ratio goes.
cat(all(overlap$odds_ratio > 4),
    all(log(overlap$matched_odds_ratio) < 0.4 * log(overlap$odds_ratio)),
    nrow(overlap), max(gene_table$decile))
""")
    assert out == ["TRUE", "TRUE", "2", "10"]


def test_the_matched_set_enrichment_finds_a_planted_set_and_not_an_expressed_one(tmp_path):
    out = run_r(tmp_path, r"""
universe <- tibble(gene_name = sprintf("g%d", 1:5000), log_cpm = seq(0, 10, length.out = 5000))
universe$decile <- dplyr::ntile(universe$log_cpm, 10)
# Splicing rises with expression; the planted set is low expression and spliced.
universe$spliced <- runif(5000) < plogis(-5 + 0.6 * universe$log_cpm)
planted <- universe$gene_name[1:100]
universe$spliced[1:40] <- TRUE
expressed <- universe$gene_name[4901:5000]
sets <- list(planted = planted, expressed = expressed,
             small = universe$gene_name[1:5], big = universe$gene_name[1:600])
result <- matched_set_enrichment(universe, sets)
cat(setdiff(names(sets), result$set), result$fdr[result$set == "planted"] < 0.001,
    result$fdr[result$set == "expressed"] > 0.05)
""")
    assert out == ["small", "big", "TRUE", "TRUE"]


def test_matched_pair_enrichment_is_positive_only_where_sharing_beats_expression(tmp_path):
    out = run_r(tmp_path, r"""
decile <- rep(1:10, each = 200)
base <- matrix(runif(2000 * 3) < rep(seq(0.02, 0.2, length.out = 10), each = 200), 2000, 3,
               dimnames = list(NULL, c("A", "B", "C")))
# Shared genes spread over every decile, so the planting does not simply raise
# one decile's rates and get absorbed by the expectation.
shared <- seq(1, 2000, by = 13)
base[shared, "B"] <- base[shared, "A"] <- TRUE
scores <- matched_pair_enrichment(base, decile)
cat(scores["A", "B"] > 0.8, abs(scores["A", "C"]) < 0.5, isSymmetric(scores))
""")
    assert out == ["TRUE", "TRUE", "TRUE"]


def test_bucket_agreement_has_one_row_per_decile(tmp_path):
    out = run_r(tmp_path, EXPRESSION_ONLY + r"""
buckets <- bucket_agreement(gene_table, draws = 50)
cat(nrow(buckets), all(buckets$edits == 2),
    all(c("rho", "permutation_p", "odds_ratio", "median_log_cpm") %in% names(buckets)))
""")
    assert out == ["10", "TRUE", "TRUE"]


def test_every_panel_builds_as_a_square_ggplot(tmp_path):
    out = run_r(tmp_path, EXPRESSION_ONLY + r"""
ko <- tibble(variant = c("K700E", "A708V", "G915R", "K666R"), editing = c(35, 54, 59, 11),
             ko_percent = c(73, 12, 44, 14))
settings <- tibble(setting = rep(c("lab", "relaxed"), each = 3),
                   min_de_genes = rep(c(5, 2), each = 3), logfc_threshold = rep(c(0.3, 0.1), each = 3),
                   perturbation = rep(c("K700E", "A708V", "G915R"), 2),
                   ko_fraction = c(0.72, 0.12, 0.44, 0.72, 0.20, 0.62))
effects <- tibble(variant = ko$variant, editing = ko$editing, pertperm_z = c(20, 2, 8, 3),
                  screen_de_genes = c(900, 20, 150, 40))
effects$pertperm_z_per_edited <- effects$pertperm_z / (effects$editing / 100)
effects$screen_de_per_edited <- effects$screen_de_genes / (effects$editing / 100)
features <- tibble(edit = ko$variant, de_total = c(4642, 391, 192, 3), events_total = c(947, 66, 207, 126))
missense <- tibble(edit = c("K700E", "A708V", "G915R", "L544P"), residue = c(700, 708, 915, 544),
                   group = c("HEAT 4-7", "HEAT 4-7", "outside HEAT 4-7", "outside HEAT 4-7"),
                   a3ss_share = c(0.38, 0.17, 0.22, 0.31), window_total = c(166, 1, 10, 2),
                   window_upstream_share = c(0.84, 0, 0.1, 1),
                   events_total = c(947, 66, 207, 36), de_total = c(4642, 391, 192, 51),
                   structure_pre_mrna_a = c(3.25, 9.8, 18.9, 17))
partial <- tibble(n = 8, partial_rho = -0.6, permutation_p = 0.15)
similarity <- matrix(runif(16), 4, 4, dimnames = list(ko$variant, ko$variant))
by_class <- tibble(comparison = c("events_se", "events_a5ss", "events_a3ss", "events_mxe",
                                  "events_ri", "cryptic_window_upstream"),
                   partial_rho = c(0.6, 0.7, 0.3, 0.3, 0.4, 0.0),
                   holm_p = c(0.1, 0.03, 1, 1, 0.6, 1))
panels <- list(
  panel_ko_editing(ko), panel_threshold_shift(settings),
  panel_effect_editing(effects, "pertperm_z"), panel_effect_editing(effects, "screen_de_per_edited"),
  panel_effect_bulk(effects, features, "pertperm_z_per_edited", "events_total"),
  panel_share_groups(missense, 0.02), panel_window_direction(missense, c(606, 758), 5),
  panel_pair_similarity(similarity, similarity, ko$variant, "Pair similarity", "x (unit)", "y (unit)",
                        list(rho = 0.3, p_value = 0.2, n_pairs = 6)),
  panel_distance_events(missense[1:2, ], "K700E", character(), partial),
  panel_counts(missense, partial), panel_class_fitness(by_class),
  panel_bucket_agreement(bucket_agreement(gene_table, draws = 20)))
pdf(NULL)
for (p in panels) invisible(ggplot_build(p))
cat(length(panels), all(vapply(panels, inherits, TRUE, "ggplot")),
    all(vapply(panels, function(p) identical(p$theme$aspect.ratio, 1), TRUE)),
    is.null(panel_effect_bulk(effects, NULL, "pertperm_z_per_edited")))
""")
    assert out == ["12", "TRUE", "TRUE", "TRUE"]


def test_a_subtitle_never_breaks_inside_a_statistic(tmp_path):
    out = run_r(tmp_path, r"""
text <- stat_subtitle("HEAT 4-7 edits, partial rho = %s with editing fixed, %s, n = %d",
                      "-0.60", format_p_value(0.1538), 8L)
lines <- strsplit(text, "\n")[[1]]
cat(length(lines) > 1, any(grepl("rho = -0.60", lines)), any(grepl("p = 0.154", lines)),
    !any(grepl("(=|<)$", lines)), format_p_value(0.0001) == "p < 0.001")
""")
    assert out == ["TRUE", "TRUE", "TRUE", "TRUE", "TRUE"]
