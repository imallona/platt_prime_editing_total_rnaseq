"""Figure 4 panels, built by R on a tiny synthetic feature table."""

import json
import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"

CATEGORY_ORDER = ["fitness and transcriptome", "transcriptome only", "fitness only",
                  "neither", "synonymous"]


def report_rscript():
    # The system R lacks the report packages, so only the report env counts.
    candidates = [os.environ.get("RSCRIPT")]
    if os.environ.get("CONDA_EXE"):
        candidates.append(Path(os.environ["CONDA_EXE"]).parents[1] / "envs"
                          / "sf3b1-qc-report" / "bin" / "Rscript")
    candidates.append(Path.home() / "miniconda3" / "envs" / "sf3b1-qc-report" / "bin" / "Rscript")
    return next((str(c) for c in candidates if c and Path(c).exists()), None)


RSCRIPT = report_rscript()
pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="needs the sf3b1-qc-report Rscript")

def shown(edit):
    return edit[:-3] + "*" if edit.endswith("ter") else edit


ITEMS = [
    # edit, residue, consequence, category, splicing_profile, cnmf_program_label
    ("G241ter", 241, "nonsense", "fitness and transcriptome", "A3SS upstream", "3, splicing"),
    ("T358A", 358, "missense", "fitness and transcriptome", "mixed", "1, cycling"),
    ("K700E", 700, "missense", "fitness and transcriptome", "A3SS upstream", "1, cycling"),
    ("W658C", 658, "missense", "transcriptome only", "mixed", "3, splicing"),
    ("L544P", 544, "missense", "transcriptome only", "mixed", None),
    ("A1076V", 1076, "missense", "transcriptome only", "exon skipping", "3, splicing"),
    ("I641I", 641, "synonymous", "synonymous", "none", None),
    ("P363P", 363, "synonymous", "synonymous", None, None),
]


def feature_table():
    rows = []
    for i, (edit, residue, consequence, category, profile, program) in enumerate(ITEMS):
        spread = (i * 7 % 5) + 1
        called = category == "fitness and transcriptome"
        row = {"edit": edit, "residue": residue, "consequence": consequence,
               "editing_gdna_pct": 20 + 8 * spread, "rna_allele_fraction": 0.1 * spread}
        for day in (4, 6, 9, 12, 16, 19):
            row[f"fitness_score_d{day}"] = round((0.6 if called else 0.05) * day / 19
                                                 + 0.01 * spread, 3)
        de_total = [4600, 3100, 4700, 1600, 50, 1700, 60, 0][i]
        events = [4800, 220, 950, 510, 36, 320, 14, 0][i]
        row.update({
            "fitness_first_day": [9, 12, 12][i] if called else None,
            "fitness_slope": 0.004 * spread, "fitness_slope_fdr": 0.01 * spread,
            "fitness_called": called, "fitness_slope_only": edit == "W658C",
            "de_up": de_total // 2, "de_down": de_total - de_total // 2,
            "de_total": de_total, "de_called": de_total >= 100,
            "gene_sets_h": de_total // 200 + spread, "gene_sets_go_bp": de_total // 30,
            "gene_sets_reactome": de_total // 70 + spread,
            "events_se": events // 3, "events_a5ss": events // 6 + spread,
            "events_a3ss": events // 3, "events_mxe": events // 10, "events_ri": events // 8,
            "events_total": events, "events_called": events >= 50,
            "a3ss_upstream_share": 0.3 + 0.1 * spread,
            "cryptic_window_upstream": events // 12, "cryptic_called": events >= 300,
            "screen_rho": 0.1 * spread - 0.05, "screen_called": spread >= 3,
            "cohort_share_max": 0.05 * spread,
            "cohort_K700E_BRCA": 0.04 * spread, "cohort_R625H_UVM": 0.03 * (6 - spread),
            "structure_branch_point_a": 5.0 + 3 * spread, "structure_pre_mrna_a": 4.0 + spread,
            "structure_u2_snrna_a": 9.0 + 2 * spread, "structure_burial_percentile": 15 * spread,
            "cnmf_program": None if program is None else int(program[0]),
            "cnmf_program_label": program, "cnmf_shift": 0.05 * spread,
            "splicing_dominant_class": "A3SS", "splicing_profile": profile,
            "category": category})
        if edit in ("G241ter", "T358A", "P363P"):
            for column in [c for c in row if c.startswith("structure_")]:
                row[column] = None
        if edit in ("I641I", "P363P"):
            for column in [c for c in row if c.startswith("cohort_")]:
                row[column] = None
        if edit == "P363P":
            row["fitness_score_d19"] = None
        rows.append(row)
    return pd.DataFrame(rows)


PROBE = r"""
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork)
})
for (file in c("palette.R", "theme.R", "figures.R", "figure4_panels.R")) {
  source(file.path(REPORT, file))
}
pdf(NULL)
features <- as.data.frame(read_tsv(TABLE, show_col_types = FALSE))
protein <- read_protein_track(PROTEIN)

text_layers <- function(p) {
  Filter(function(i) inherits(p$layers[[i]]$geom, c("GeomText", "GeomTextRepel")),
         seq_along(p$layers))
}
text_sizes <- function(p) {
  built <- ggplot_build(p)
  geoms <- unlist(lapply(text_layers(p), function(i) built$data[[i]]$size)) * .pt
  elements <- c("axis.text.x", "axis.text.y", "axis.title.x", "axis.title.y", "legend.text",
                "legend.title", "plot.title", "plot.subtitle", "strip.text")
  themed <- lapply(elements, function(e) calc_element(e, p$theme))
  drawn <- Filter(function(e) !inherits(e, "element_blank"), themed)
  c(geoms, vapply(drawn, function(e) e$size, 0))
}
labels_along_x <- function(p) {
  built <- ggplot_build(p)
  for (i in text_layers(p)) {
    d <- built$data[[i]]
    if (nrow(d) == nrow(features) && all(d$label %in% display_edit(features$edit))) {
      return(as.character(d$label[order(d$x)]))
    }
  }
}
strip_fills <- function(p) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTile"), TRUE))
  ggplot_build(p)$data[[i]]$fill
}
y_labels_top_down <- function(p) {
  scale <- ggplot_build(p)$layout$panel_scales_y[[1]]
  breaks <- scale$get_breaks()
  scale$get_labels()[order(-breaks)]
}

by_profile <- panel_detection_map(features, protein, "splicing_profile")
by_program <- panel_detection_map(features, protein, "cnmf_program_label")
scatter <- panel_fitness_transcriptome(features, "splicing_profile")
heatmap <- panel_feature_heatmap(features, "splicing_profile")
biplot <- panel_biplot(features, "splicing_profile")
trajectories <- panel_fitness_trajectories(features)
literature <- read_protein_track(PROTEIN, REPEATS)
with_repeats <- panel_detection_map(features, literature, "splicing_profile")
panels <- list(map = by_profile, scatter = scatter, heatmap = heatmap, biplot = biplot,
               trajectories = trajectories, with_repeats = with_repeats)
for (p in panels) invisible(ggplotGrob(p))

values <- feature_matrix(features)
tree <- hclust(dist(scale(values)), method = "average")
complete <- colSums(is.na(values)) == 0

guarded_good <- try_panel("scatter", scatter)
guarded_bad <- try_panel("broken panel", stop("boom on purpose\nsecond line"))
warned <- FALSE
guarded_warned <- withCallingHandlers(
  try_panel("warned", { warning("just a warning"); scatter }),
  warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })

# Builds without error; fails only when drawn.
broken_at_draw <- ggplot(data.frame(x = 1), aes(x, no_such_column)) + geom_point()

cat(jsonlite::toJSON(list(
  is_ggplot = vapply(panels, function(p) inherits(p, "ggplot"), TRUE),
  map_order = labels_along_x(by_profile),
  heatmap_rows = y_labels_top_down(heatmap),
  hclust_rows = rownames(values)[tree$order],
  biplot_points = ggplot_build(biplot)$data[[5]]$x,
  biplot_subtitle = biplot$labels$subtitle,
  complete_columns = sum(complete), all_columns = ncol(values),
  scatter_subtitle = scatter$labels$subtitle,
  de_up_logged = all.equal(unname(values[, "de_up"]), log10(features$de_up + 1)),
  fills_profile = strip_fills(by_profile), fills_program = strip_fills(by_program),
  map_y_labels = y_labels_top_down(by_program),
  sizes = lapply(panels, text_sizes),
  protein_length = protein$length, protein_starts = protein$repeats$start,
  protein_ends = protein$repeats$end,
  literature_names = literature$repeats$name, literature_regions = literature$repeats$region,
  literature_label = protein_track_label(literature$repeats),
  uniprot_label = protein_track_label(protein$repeats),
  trajectory_labels = ggplot_build(trajectories)$data[[4]]$label,
  trajectory_last_days = ggplot_build(trajectories)$data[[4]]$x,
  cohort_labels = cohort_label(c("cohort_k666_uvm_alsafadi", "cohort_e902k_blca")),
  guard_good_identical = identical(guarded_good, scatter),
  guard_bad_is_ggplot = inherits(guarded_bad, "ggplot"),
  guard_bad_text = guarded_bad$layers[[2]]$aes_params$label,
  guard_warned_identical = identical(guarded_warned, scatter),
  guard_warning_seen = warned,
  saved_good = basename(save_guarded(scatter, "good", OUT, 3, 3)),
  saved_bad = basename(save_guarded(broken_at_draw, "bad", OUT, 3, 3))),
  auto_unbox = TRUE, digits = NA))
"""

REAL_TABLE = ROOT / "results" / "reports" / "edit_features.tsv"
REAL_PROTEIN = ROOT / "config" / "sf3b1_uniprot_O75533.json"

REAL_PROBE = r"""
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork)
})
for (file in c("palette.R", "theme.R", "figures.R", "figure4_panels.R")) {
  source(file.path(REPORT, file))
}
pdf(NULL)
features <- as.data.frame(read_tsv(TABLE, show_col_types = FALSE))
protein <- read_protein_track(PROTEIN)
for (subgroup in c("splicing_profile", "cnmf_program_label")) {
  for (p in list(panel_detection_map(features, protein, subgroup),
                 panel_fitness_transcriptome(features, subgroup),
                 panel_feature_heatmap(features, subgroup),
                 panel_biplot(features, subgroup))) {
    invisible(ggplotGrob(p))
  }
}
cat("ok")
"""


@pytest.fixture(scope="module")
def facts(tmp_path_factory):
    directory = tmp_path_factory.mktemp("figure4")
    table = directory / "features.tsv"
    feature_table().to_csv(table, sep="\t", index=False, na_rep="NA")
    protein = directory / "protein.json"
    protein.write_text(json.dumps({
        "sequence": {"value": "M" * 1304, "length": 1304},
        "features": [
            {"type": "Repeat", "description": "HEAT 1",
             "location": {"start": {"value": 460}, "end": {"value": 500}}},
            {"type": "Repeat", "description": "ARM 1",
             "location": {"start": {"value": 520}, "end": {"value": 550}}},
            {"type": "Repeat", "description": "HEAT 2",
             "location": {"start": {"value": 600}, "end": {"value": 640}}},
            {"type": "Region", "description": "Disordered",
             "location": {"start": {"value": 1}, "end": {"value": 400}}}]}))
    repeats = directory / "heat.tsv"
    pd.DataFrame([
        {"entry": "TOY", "repeat": 1, "start": 491, "end": 523, "region": None},
        {"entry": "TOY", "repeat": 4, "start": 605, "end": 638, "region": "HEAT 4-7"},
        {"entry": "TOY", "repeat": 9, "start": 802, "end": 845, "region": "HEAT 9-12"},
    ]).to_csv(repeats, sep="\t", index=False)
    script = directory / "probe.R"
    script.write_text(f'REPORT <- "{REPORT}"\nTABLE <- "{table}"\nPROTEIN <- "{protein}"\n'
                      f'REPEATS <- "{repeats}"\nOUT <- "{directory}"\n' + PROBE)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-3000:]
    facts = json.loads(result.stdout)
    facts["stderr"] = result.stderr
    facts["directory"] = directory
    return facts


def test_every_panel_returns_a_plot(facts):
    assert all(facts["is_ggplot"])


def test_rows_with_missing_values_survive(facts):
    edits = {shown(item[0]) for item in ITEMS}
    assert set(facts["map_order"]) == edits
    assert set(facts["heatmap_rows"]) == edits
    assert len(facts["biplot_points"]) == len(ITEMS)
    assert "P363P" in facts["scatter_subtitle"]


def test_synonymous_columns_sit_at_the_right(facts):
    assert set(facts["map_order"][-2:]) == {"I641I", "P363P"}


def test_columns_follow_category_then_subgroup_then_residue(facts):
    def subgroup_rank(value):
        named = sorted({item[4] for item in ITEMS if item[4] not in (None, "none")})
        return len(named) if value in (None, "none") else named.index(value)

    expected = [shown(item[0]) for item in sorted(
        ITEMS, key=lambda item: (CATEGORY_ORDER.index(item[3]), subgroup_rank(item[4]), item[1]))]
    assert facts["map_order"] == expected


def test_heatmap_rows_follow_the_clustering(facts):
    assert facts["heatmap_rows"] == [shown(row) for row in facts["hclust_rows"]]
    assert facts["de_up_logged"] is True


def test_the_subgroup_argument_changes_the_strip(facts):
    assert facts["fills_profile"] != facts["fills_program"]
    assert "cNMF program" in facts["map_y_labels"]


@pytest.mark.parametrize("panel", ["map", "scatter", "heatmap", "biplot", "trajectories",
                                   "with_repeats"])
def test_text_is_between_six_and_seven_points(facts, panel):
    sizes = facts["sizes"][panel]
    assert sizes
    assert all(5.99 <= size <= 7.01 for size in sizes), sizes


def test_the_protein_reader_keeps_length_and_heat_repeats(facts):
    assert facts["protein_length"] == 1304
    assert list(zip(facts["protein_starts"], facts["protein_ends"], strict=True)) == [
        (460, 500), (600, 640)]


def test_the_repeats_table_replaces_the_uniprot_repeats(facts):
    assert facts["literature_names"] == ["H1", "H4", "H9"]
    assert facts["literature_regions"] == ["", "HEAT 4-7", "HEAT 9-12"]
    assert "H4 to H7 purple" in facts["literature_label"]
    assert "purple" not in facts["uniprot_label"]


def test_the_trajectories_name_every_edit_at_its_last_scored_day(facts):
    # The labels are nudged 1.2 days to the right of the last point.
    labels = dict(zip(facts["trajectory_labels"], facts["trajectory_last_days"], strict=True))
    assert set(labels) == {shown(item[0]) for item in ITEMS}
    assert labels["P363P"] == pytest.approx(16 + 1.2)
    assert all(day == pytest.approx(19 + 1.2) for edit, day in labels.items() if edit != "P363P")


def test_the_biplot_names_the_columns_it_drops(facts):
    kept, total = facts["complete_columns"], facts["all_columns"]
    subtitle = facts["biplot_subtitle"].replace("\n", " ")
    assert kept < total
    assert subtitle.startswith(f"{kept} of {total} features kept")
    assert f"{total - kept} with missing values" in subtitle
    for name in ("fitness day 19", "branch point A", "shared with cohort K700E BRCA"):
        assert name in subtitle


def test_cohort_columns_get_readable_labels(facts):
    assert facts["cohort_labels"] == ["K666 UVM Alsafadi", "E902K BLCA"]


def test_the_guard_returns_a_good_panel_unchanged(facts):
    assert facts["guard_good_identical"] is True


def test_the_guard_turns_a_failure_into_a_placeholder(facts):
    assert facts["guard_bad_is_ggplot"] is True
    assert facts["guard_bad_text"] == "broken panel\nboom on purpose"


def test_the_guard_reports_the_failure_on_stderr(facts):
    assert "panel broken panel failed: boom on purpose" in facts["stderr"]


def test_the_guard_lets_warnings_through(facts):
    assert facts["guard_warning_seen"] is True
    assert facts["guard_warned_identical"] is True


@pytest.mark.skipif(not (REAL_TABLE.exists() and REAL_PROTEIN.exists()),
                    reason="needs the real feature table and protein entry")
def test_the_panels_build_on_the_real_table(tmp_path):
    script = tmp_path / "real.R"
    script.write_text(f'REPORT <- "{REPORT}"\nTABLE <- "{REAL_TABLE}"\n'
                      f'PROTEIN <- "{REAL_PROTEIN}"\n' + REAL_PROBE)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-3000:]
    assert result.stdout.strip() == "ok"


def test_a_figure_failing_to_draw_is_saved_as_a_placeholder(facts):
    assert facts["saved_good"] == "good.png"
    assert facts["saved_bad"] == "bad.png"
    for name in ("good", "bad"):
        for extension in ("pdf", "svg", "png"):
            assert (facts["directory"] / f"{name}.{extension}").stat().st_size > 0
    assert "figure bad failed" in facts["stderr"]
