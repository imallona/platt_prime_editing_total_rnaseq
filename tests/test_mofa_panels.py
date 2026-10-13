"""The screen and regulator helpers of the MOFA report, on tables small enough
to check by hand."""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
PACKAGES = ["ggplot2", "dplyr", "tidyr", "readr", "patchwork"]


def r_available():
    if RSCRIPT is None:
        return False
    check = "quit(status = !all(sapply(c(%s), requireNamespace, quietly = TRUE)))" % \
        ", ".join(f'"{p}"' for p in PACKAGES)
    return subprocess.run([RSCRIPT, "-e", check], capture_output=True).returncode == 0


pytestmark = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")


def lines(code):
    prelude = "suppressMessages({library(ggplot2); library(dplyr); library(tidyr); " \
              "library(readr); library(patchwork)});"
    prelude += "".join(f'source("{REPORT / name}");'
                       for name in ("theme.R", "figures.R", "mofa_panels.R"))
    result = subprocess.run([RSCRIPT, "-e", prelude + code], capture_output=True,
                            text=True, cwd=ROOT)
    assert result.returncode == 0, result.stderr
    return result.stdout.split()


FEATURES = """features <- data.frame(edit = c("a", "b"), events_a3ss = c(10, 1),
  events_a5ss = c(5, 1), events_se = c(20, 1), events_ri = c(5, 1), events_mxe = c(0, 1),
  events_total = c(40, 5), a3ss_upstream_share = c(0.5, 1));"""


def test_class_shares_are_percent_of_the_edit_events():
    out = lines(FEATURES + 'cat(event_class_shares(features, "a")["a", ])')
    assert [float(x) for x in out] == [25, 12.5, 50, 12.5, 0, 50, 40]


def test_class_shares_are_missing_below_the_event_floor():
    out = lines(FEATURES + 'cat(event_class_shares(features, "b")["b", ])')
    assert out == ["NA"] * 6 + ["5"]


def test_pairwise_spearman_pairs_rows_and_corrects_over_the_table():
    out = lines("""left <- cbind(up = 1:6, down = 6:1); right <- cbind(x = c(1, 2, 3, 4, 5, 7));
                   tests <- pairwise_spearman(left, right);
                   cat(tests$rho, nrow(tests), all(tests$bh >= tests$p))""")
    assert out == ["1", "-1", "2", "TRUE"]


def test_screen_agreement_keeps_shared_edits_and_scores_identical_trees_as_one():
    out = lines("""values <- matrix(c(0, 1, 5, 6, 20, 0, 2, 5, 7, 21), ncol = 2,
                                    dimnames = list(letters[1:5], NULL));
                   rise <- rbind(values, extra = c(9, 9));
                   result <- screen_agreement(list(splicing = values, expression = values), rise);
                   cat(result$edits, round(result$splicing$r, 6), round(result$splicing$range, 6))""")
    assert out == ["a", "b", "c", "d", "e", "1", "1", "1"]


def test_program_percentiles_rank_within_a_program():
    out = lines("""spectra <- data.frame(program = c("program_0", "program_1"),
                                         A = c(0.1, 0.9), B = c(0.2, 0.5), C = c(0.3, 0.1),
                                         D = c(0.4, 0.2));
                   ranks <- program_percentiles(spectra, c("A", "missing"));
                   cat(ranks$program, ranks$percentile)""")
    assert out == ["0", "1", "25", "100"]


def test_regulator_calls_count_edits_not_events():
    out = lines("""logcpm <- data.frame(gene_name = "A", n_edits = 3);
                   events <- data.frame(edit = c("x", "x", "y"), gene_name = "A",
                                        stop_prone = c(TRUE, TRUE, FALSE),
                                        toward = c(TRUE, FALSE, TRUE));
                   calls <- regulator_calls(c("A", "B"), logcpm, events);
                   cat(calls$de, calls$spliced, calls$frame_disrupting)""")
    assert out == ["3", "NA", "2", "0", "1", "0"]



CONSEQUENCE = """consequence <- data.frame(
  contrast = c("x_vs_ctrl", "x_vs_ctrl", "x_vs_ctrl", "x_vs_ctrl", "y_vs_ctrl", "z_vs_ctrl"),
  gene_name = c("A", "A", "B", "C", "A", "A"),
  delta_psi = c(0.1, -0.4, 0.3, 0.2, 0.2, 0.2),
  consequence = c("frameshift", "retained intron", "in frame", "frameshift", "frameshift",
                  "frameshift"),
  toward_nonproductive = c("True", "False", "True", NA, "True", "True"));
events <- read_consequence(consequence, c("x", "y"));"""


def test_consequence_keeps_named_edits_and_flags_stop_prone_events():
    out = lines(CONSEQUENCE + "cat(nrow(events), sum(events$stop_prone), sum(is.na(events$toward)))")
    assert out == ["5", "4", "1"]


def test_a_gene_is_called_from_its_strongest_stop_prone_event():
    out = lines(CONSEQUENCE + """genes <- stop_prone_genes(events, "A");
                   cat(genes$edit, genes$gene_name, genes$toward, genes$regulator)""")
    assert out == ["x", "y", "A", "A", "FALSE", "TRUE", "TRUE", "TRUE"]


def test_stop_prone_summary_counts_genes_and_tests_only_with_both_groups():
    out = lines("""genes <- data.frame(edit = "x", gene_name = letters[1:6],
                                       toward = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
                                       regulator = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE));
                   s <- stop_prone_summary(genes, c("x", "y"));
                   cat(s$genes, s$regulators_toward, s$others_toward, is.na(s$p))""")
    assert out == ["6", "0", "2", "0", "1", "0", "FALSE", "TRUE"]


def test_wilson_interval_matches_a_hand_computed_case():
    out = lines("w <- wilson_percent(5, 10); cat(round(w$low, 1), round(w$high, 1))")
    assert out == ["23.7", "76.3"]


def test_direction_is_called_once_per_gene_within_a_group():
    out = lines(CONSEQUENCE + """by <- direction_by(events, "kind");
                   cat(by$edit, by$kind, by$genes, by$moved)""")
    assert out == ["x", "x", "y", "in", "frame", "stop-prone", "stop-prone",
                   "1", "1", "1", "1", "0", "1"]


def test_usage_cells_are_named_as_the_edits():
    out = lines("""usage <- data.frame(subset = c("all_moi1", "all_moi1", "mixscape_perturbed"),
                                       variant = c("G241*", "G241*", "G241*"),
                                       program = c("program_0", "program_1", "program_0"),
                                       n_cells = c(40, 40, 7));
                   cells <- usage_cells(usage); cat(names(cells), cells)""")
    assert out == ["G241ter", "40"]


PLACEMENT = """placement <- data.frame(
  condition_id = c("K700E", "A1076V", "I641I"), consequence = c("missense", "missense", "synonymous"),
  position = c(700, 1076, 641), wild_type = c("K", "A", "I"), mutant = c("E", "V", "I"),
  bound_entry = "9K1R", branch_point_A = c(54, 7, 41), pre_mrna_A = c(3, 7, 18),
  u2_snrna_A = c(30, 9, 20), phf5a_apo = c(32, 9, 22), phf5a_bound = c(22, 8, 12),
  sf3b3_apo = 1, sf3b3_bound = 1, sf3b5_apo = 1, sf3b5_bound = 1, burial_percentile = 50);"""


def test_structural_features_are_per_missense_edit_with_the_substitution_change():
    out = lines(PLACEMENT + """shifts <- data.frame(mutant_entry = "9K1W", condition_id = "K700E",
                                               tract_wild_A = 3, tract_mutant_A = 11);
                   s <- structural_features(placement, mutant_shifts = shifts);
                   cat(s$values$edit, s$values$charge_change, s$values$volume_change,
                       s$values$phf5a_closing, s$values$tract_change_9K1W,
                       all(names(s$labels) %in% names(s$values)))""")
    assert out == ["K700E", "A1076V", "-2", "0", "-31", "51", "-10", "-1", "8", "NA", "TRUE"]


def test_projected_means_pool_the_controls_and_name_the_projected_edits():
    out = lines("""library_scores <- data.frame(
                     condition = c("chr10", "chr6a", "I641I", "I641I", "K700E"),
                     fitted = c(FALSE, FALSE, FALSE, FALSE, TRUE), F1 = c(-1, -3, 1, 3, 5));
                   edit_scores <- data.frame(edit = c("K700E", "W658C"), F1 = c(5, 3));
                   means <- projected_means(library_scores, edit_scores, "I641I", "F1");
                   cat(means$controls, means$I641I, means[["fitted edits, lowest"]],
                       means[["fitted edits, highest"]])""")
    assert out == ["-2", "2", "3", "5"]


CALLS = """calls <- data.frame(
  edit = "x", event = rep(c("SE", "A3SS"), each = 8),
  kind = rep(rep(c("stop-prone", "in frame"), each = 4), 2),
  gene_name = paste0("g", 1:16), delta_psi = 0.2,
  toward = c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE,
             TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE));"""


def test_stop_prone_odds_are_stratified_by_event_class():
    out = lines(CALLS + """odds <- stop_prone_against_in_frame(calls, "x");
                   cat(odds$classes, odds$stop_prone, odds$in_frame, odds$odds_ratio > 1)""")
    assert out == ["A3SS,", "SE", "8", "8", "TRUE"]


def test_a_class_with_one_kind_takes_no_part_in_the_odds():
    out = lines(CALLS + """calls <- rbind(calls, data.frame(edit = "x", event = "RI",
                     kind = "stop-prone", gene_name = paste0("r", 1:5), delta_psi = 0.2,
                     toward = TRUE));
                   odds <- stop_prone_against_in_frame(calls, "x");
                   cat(odds$stop_prone, odds$in_frame)""")
    assert out == ["8", "8"]


def test_expression_shift_is_toward_minus_away():
    out = lines("""calls <- data.frame(edit = "x", kind = "stop-prone", event = "SE",
                     gene_name = paste0("g", 1:20), delta_psi = 0.2,
                     toward = rep(c(TRUE, FALSE), each = 10));
                   logfc <- data.frame(edit = "x", gene_name = paste0("g", 1:20),
                                       logFC = c(seq(-2, -1.1, 0.1), seq(0, 0.9, 0.1)));
                   shift <- direction_expression(calls, logfc);
                   cat(shift$toward, shift$away, round(shift$shift, 1), shift$p < 0.05)""")
    assert out == ["10", "10", "-2", "TRUE"]
