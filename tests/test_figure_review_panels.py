"""Panels of the figure 3 and 4 layout of ADR 0050, on synthetic tables."""

import json
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"


def report_rscript():
    candidates = [os.environ.get("RSCRIPT")]
    if os.environ.get("CONDA_EXE"):
        candidates.append(Path(os.environ["CONDA_EXE"]).parents[1] / "envs"
                          / "sf3b1-qc-report" / "bin" / "Rscript")
    candidates.append(Path.home() / "miniconda3" / "envs" / "sf3b1-qc-report" / "bin" / "Rscript")
    return next((str(c) for c in candidates if c and Path(c).exists()), None)


RSCRIPT = report_rscript()
pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="needs the sf3b1-qc-report Rscript")

PROBE = r"""
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork)
})
for (file in c("palette.R", "theme.R", "figures.R", "figure4_panels.R")) {
  source(file.path(REPORT, file))
}
pdf(NULL)
edits <- c("E1", "E2", "E3")
order_down <- function(x) factor(x, levels = rev(edits))
ramp <- c(dpsi_high = "#e1475e", dpsi_low = "#467db8")

# g1 goes up in E1 and E2, g2 down in E1 and E3, g3 up in E1 and down in E2,
# g4 is called only in the control contrast, g5 is not called.
dge <- tibble(
  condition_id = c("E1", "E2", "E1", "E3", "E1", "E2", "chr10", "E1"),
  gene_id = c("g1", "g1", "g2", "g2", "g3", "g3", "g4", "g5"),
  logFC = c(1, 1, -1, -1, 1, -1, 1, 1),
  FDR = c(0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.5))
upset <- panel_dge_upset(dge, order_down, 0.05, ramp, "up", min_genes = 1)
overlap <- panel_dge_overlap(dge, edits, 0.05, ramp)
overlap_cells <- ggplot_build(overlap)$data[[1]]
up <- dge_direction_sets(dge, edits, 0.05, "up")
down <- dge_direction_sets(dge, edits, 0.05, "down")

counts <- expand_grid(condition_id = edits, event = c("SE", "A5SS", "A3SS", "MXE", "RI")) %>%
  mutate(n_significant = seq_len(n()))
event_panel <- panel_event_counts(counts, edits, c("SE", "A5SS", "A3SS", "MXE", "RI"),
                                  editing = c(E1 = 40, E2 = 10, E3 = 80))

similarity <- matrix(c(1, 0.9, 0.1, 0.9, 1, 0.2, 0.1, 0.2, 1), 3,
                     dimnames = list(edits, edits))
tree <- hclust(as.dist(1 - similarity), method = "average")
dpsi_panel <- panel_dpsi_similarity(similarity, tree, c(E1 = 40, E2 = 10, E3 = 80))
dpsi_data <- ggplot_build(dpsi_panel)$data[[1]]

paired <- tibble(id = c("a", "a", "b", "c"), variant = c("G2*", "G2*", "K7E", "K7E"),
                 variant_type = c("nonsense", "nonsense", "missense", "missense"),
                 day = c(4, 4, 19, 19), lfc_mean = c(-1, -1, -0.5, -0.7),
                 lfc_se = 0.1, replicate = c(1, 2, 1, 1))
fitness <- screen_fitness(paired)
columns <- fitness_columns(fitness, c("G2ter", "K7E"))

cat(jsonlite::toJSON(list(
  upset_is_plot = inherits(upset, "patchwork") || inherits(upset, "ggplot"),
  up_genes = sort(unique(up$item_id)),
  down_genes = sort(unique(down$item_id)),
  up_rows = nrow(up),
  overlap_cells = nrow(overlap_cells),
  overlap_up_e1_e2 = overlap_cells$fill[overlap_cells$x == 1 & overlap_cells$y == 2],
  event_rows = ggplot_build(event_panel)$layout$panel_params[[1]]$y$get_limits(),
  dpsi_cells = nrow(dpsi_data),
  dpsi_columns = ggplot_build(dpsi_panel)$layout$panel_params[[1]]$x$get_labels(),
  fitness_rows = nrow(fitness),
  fitness_ids = sort(unique(fitness$condition_id)),
  columns = as.data.frame(columns)),
  auto_unbox = TRUE, digits = NA))
"""


@pytest.fixture(scope="module")
def facts(tmp_path_factory):
    script = tmp_path_factory.mktemp("review") / "probe.R"
    script.write_text(f'REPORT <- "{REPORT}"\n' + PROBE)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-3000:]
    return json.loads(result.stdout)


def test_the_dge_upsets_count_edit_genes_only(facts):
    assert facts["upset_is_plot"]
    assert facts["up_genes"] == ["g1", "g3"]
    assert facts["down_genes"] == ["g2", "g3"]


def test_a_gene_up_in_one_edit_and_down_in_another_is_in_both_upsets(facts):
    assert facts["up_rows"] == 3


def test_the_event_counts_carry_an_editing_row_on_top(facts):
    assert facts["event_rows"][-1] == "gDNA edited (%)"
    assert facts["event_rows"][-2] == "Total"


def test_the_dpsi_panel_draws_the_lower_triangle_in_tree_order(facts):
    assert facts["dpsi_cells"] == 6
    assert facts["dpsi_columns"][0] == "gDNA edited (%)"
    order = facts["dpsi_columns"][1:]
    assert abs(order.index("E1") - order.index("E2")) == 1


def test_screen_fitness_keeps_one_row_per_element_and_day(facts):
    assert facts["fitness_rows"] == 3
    assert facts["fitness_ids"] == ["G2ter", "K7E"]


def test_fitness_columns_average_the_elements_of_an_edit(facts):
    rows = {row["edit"]: row for row in facts["columns"]}
    assert rows["K7E"]["fitness_lfc_d19"] == pytest.approx(-0.6)
    assert rows["G2ter"]["fitness_lfc_d4"] == pytest.approx(-1)


def test_the_overlap_matrix_has_every_ordered_pair_off_the_diagonal(facts):
    assert facts["overlap_cells"] == 6


def test_genes_up_in_both_edits_sit_below_the_diagonal_in_red(facts):
    # E1 and E2 share g1, up in both, the only up gene of E2: overlap 1.
    assert facts["overlap_up_e1_e2"].lower() == "#e1475e"
