"""The consistency checks of the assembled figures, on tables small enough to
count by hand.

Each check stops with a message naming the disagreement; agreeing tables pass
and return what was compared.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pandas as pd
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


needs_r = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")


def run_r(code):
    prelude = "suppressMessages({library(ggplot2); library(dplyr); library(tidyr); " \
              "library(readr); library(patchwork)});"
    prelude += "".join(f'source("{REPORT / name}");'
                       for name in ("theme.R", "outliers.R", "figures.R", "checks.R"))
    return subprocess.run([RSCRIPT, "-e", prelude + code], capture_output=True,
                          text=True, cwd=ROOT)


def passes(code):
    result = run_r(code)
    assert result.returncode == 0, result.stderr
    return result.stdout


def stops_with(code, message):
    result = run_r(code)
    assert result.returncode != 0, "the check passed"
    assert message in result.stderr, result.stderr


PER_EDIT = ('per_edit <- tibble(condition_id = c("K700E", "L544P"), dge_up = c(3L, 0L), '
            'dge_down = c(2L, 1L), events = c(6L, 1L), editing = c(40.5, 22));')
FEATURES = ('features <- data.frame(edit = c("K700E", "L544P"), de_up = c(3L, 0L), '
            'de_down = c(2L, 1L), events_total = c(6L, 1L), '
            'editing_gdna_pct = c(40.5, 22));')
EDITS = 'edits <- c("K700E", "L544P");'


@needs_r
def test_agreeing_counts_pass_and_come_back_side_by_side():
    out = passes(PER_EDIT + FEATURES + EDITS +
                 'both <- check_figure_against_features(per_edit, features, edits);'
                 'cat(nrow(both), ncol(both))')
    assert out.split() == ["2", "9"]


@needs_r
def test_a_rounding_difference_in_editing_passes():
    passes(PER_EDIT + FEATURES + EDITS +
           'features$editing_gdna_pct[1] <- 40.5 + 1e-9;'
           'check_figure_against_features(per_edit, features, edits)')


@needs_r
@pytest.mark.parametrize("change, message", [
    ('features$de_up[1] <- 4L', "disagree on the DE genes"),
    ('features$de_down[2] <- 0L', "disagree on the DE genes"),
    ('features$events_total[1] <- 7L', "disagree on the splicing events"),
    ('features$editing_gdna_pct[2] <- 23', "disagree on the gDNA editing"),
    ('features <- features[1, ]', "every edit of figure 3 has a row"),
    ('edits <- c(edits, "W658C")', "every edit of figure 3 has a row"),
])
def test_a_disagreement_with_the_feature_table_stops(change, message):
    stops_with(PER_EDIT + FEATURES + EDITS + change + ";"
               "check_figure_against_features(per_edit, features, edits)", message)


COUNTS = ('classes <- c("SE", "A3SS");'
          'grid <- tibble(condition_id = rep(c("K700E", "controls"), each = 2), '
          'event = factor(rep(classes, 2), levels = classes), '
          'n_significant = c(4L, 2L, 1L, 0L), contrast = "x");'
          'calls <- tibble(condition_id = rep("K700E", 6), '
          'event = c("SE", "SE", "SE", "SE", "A3SS", "A3SS"));'
          'rows <- c("controls", "K700E");')


@needs_r
def test_calls_matching_the_summary_pass():
    out = passes(COUNTS + 'a <- check_calls_against_summary(grid, calls, rows, "K700E", '
                 'classes); cat(nrow(a))')
    assert out.strip() == "2"


@needs_r
@pytest.mark.parametrize("change, message", [
    ('calls <- calls[-1, ]', "disagree on an edit's total"),
    ('calls$event[1] <- "A3SS"', "disagree on a class of an edit"),
    ('calls <- bind_rows(calls, tibble(condition_id = "K700E", event = "RI"))',
     "disagree on an edit's total"),
    ('rows <- c(rows, "W658C")', "Total column differs"),
])
def test_calls_disagreeing_with_the_summary_stop(change, message):
    stops_with(COUNTS + change + ';check_calls_against_summary(grid, calls, rows, '
               '"K700E", classes)', message)


LITERATURE = ('counts <- tibble(condition_id = c("K700E", "P363P"), events = c(9L, 0L), '
              'genes = c(3L, NA));'
              'pies <- tibble(condition_id = "K700E", pies = 2L);'
              'symbols <- c("A", "B", "C", "D");')


@needs_r
def test_literature_counts_within_the_list_pass():
    passes(LITERATURE + 'check_literature_counts(counts, pies, symbols)')


@needs_r
@pytest.mark.parametrize("change, message", [
    ('counts$genes[1] <- 5L', "more literature genes than the list holds"),
    ('counts$genes[2] <- 0L', "must read no calls, not 0"),
    ('counts$genes[1] <- NA', "must read no calls, not 0"),
    ('pies$pies <- 4L', "below the pies in its row"),
])
def test_literature_counts_off_the_list_stop(change, message):
    stops_with(LITERATURE + change + ';check_literature_counts(counts, pies, symbols)',
               message)


RECOVERY = ('recovery <- tibble(edit = c("K700E", "L544P"), cohort = c("UVM", "UVM"), '
            'shared = c(30, 0), edit_events = c(363, 11), cohort_events = c(100, 100), '
            'recovered = c(0.3, 0));'
            'tested <- c(UVM = 100);')


@needs_r
def test_a_consistent_recovery_table_passes():
    passes(RECOVERY + 'check_cohort_recovery(recovery, tested)')


@needs_r
@pytest.mark.parametrize("change, message", [
    ('recovery$recovered[1] <- 1.2', "outside 0 to 1"),
    ('recovery$shared[2] <- 12', "more splicing events than one of them has"),
    ('tested <- c(UVM = 99)', "the strip and the share disagree"),
])
def test_an_inconsistent_recovery_table_stops(change, message):
    stops_with(RECOVERY + change + ';check_cohort_recovery(recovery, tested)', message)


PANELS = ('rows <- c("controls", "K700E");'
          'bars <- function(r) ggplot(tibble(y = r, x = 1), aes(x, y)) + geom_col() + '
          'scale_y_discrete(limits = r);')


@needs_r
def test_panels_on_the_same_rows_pass():
    out = passes(PANELS + 'cat(check_panel_rows(list(g = bars(rows), h = bars(rows)), rows))')
    assert out.split() == ["g", "h"]


@needs_r
def test_a_panel_on_other_rows_names_itself():
    stops_with(PANELS + 'check_panel_rows(list(g = bars(rows), h = bars(rev(rows))), rows)',
               "panel h does not use the rows of g")


CHOSEN = 'chosen <- tibble(gene = c("TMEM14C", "MAP3K7"), delta_psi = c(0.3, -0.2), ' \
         'joined_reads = c(21, 208));'


@needs_r
def test_called_and_supported_track_events_pass():
    passes(CHOSEN + 'check_track_event_called(chosen); check_track_event_called(NULL);'
           'check_track_event_called(chosen[0, ])')


@needs_r
@pytest.mark.parametrize("change, message", [
    ('chosen$delta_psi[1] <- NA', "not a called event"),
    ('chosen$joined_reads[2] <- 0', "no junction read joins"),
    ('chosen$joined_reads[2] <- NA', "no junction read joins"),
])
def test_an_uncalled_or_unsupported_track_event_stops(change, message):
    stops_with(CHOSEN + change + ';check_track_event_called(chosen)', message)


RESULTS = ROOT / "results"
FEATURES_TSV = RESULTS / "reports" / "edit_features.tsv"
SUMMARY_TSV = RESULTS / "splicing" / "rmats" / "rmats_summary.tsv"


@pytest.mark.integration
@pytest.mark.skipif(not (FEATURES_TSV.exists() and SUMMARY_TSV.exists()),
                    reason="needs a results tree with the feature table")
def test_the_feature_table_matches_the_edger_and_rmats_tables():
    """The spot check figure 4 runs at render time, on the results tree."""
    features = pd.read_csv(FEATURES_TSV, sep="\t").set_index("edit")
    summary = pd.read_csv(SUMMARY_TSV, sep="\t")
    summary = summary[summary.read_set == "all_reads"]
    for edit, row in features.iterrows():
        dge = pd.read_csv(RESULTS / "expression" / f"edger_dge_results_{edit}_vs_intergenic.tsv",
                          sep="\t")
        called = dge[dge.FDR <= 0.05]
        assert (called.logFC > 0).sum() == row.de_up, edit
        assert (called.logFC < 0).sum() == row.de_down, edit
        events = summary[summary.contrast == f"{edit}_vs_intergenic"].n_significant.sum()
        assert events == row.events_total, edit
