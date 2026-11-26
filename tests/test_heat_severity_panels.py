"""Figure 3 panels on the HEAT 4-7 hotspot and on severity, on synthetic tables."""

import json
import os
import subprocess
from pathlib import Path

import pandas as pd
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

# The toy HEAT 4-7 window is 600-800. W1 to W5 sit inside, SYN_IN is a
# synonymous edit inside, O1, G915R and O3 are missense outside, NON is nonsense.
EDITS = [
    # edit, residue, consequence, category, events_a3ss, events_total, editing_pct,
    # de_total, fitness_d19, pre_mrna_A
    ("W1", 620, "missense", "fitness and transcriptome", 90, 100, 30, 3000, 1.0, 3.0),
    ("W2", 650, "missense", "fitness and transcriptome", 85, 95, 32, 2800, 0.9, 4.0),
    ("W3", 700, "missense", "transcriptome only", 70, 90, 28, 1200, 0.1, 8.0),
    ("W4", 740, "missense", "transcriptome only", 60, 80, 10, 900, 0.0, 9.0),
    ("W5", 780, "missense", "fitness only", 40, 70, 27, 100, 0.8, 20.0),
    ("SYN_IN", 610, "synonymous", "synonymous", 0, 0, 22, 0, -0.1, 5.0),
    ("O1", 300, "missense", "transcriptome only", 10, 60, 40, 800, -0.1, None),
    ("G915R", 915, "missense", "transcriptome only", 5, 50, 45, 400, -0.2, 19.0),
    ("O3", 1200, "missense", "neither", 2, 20, 20, 10, -0.3, 7.0),
    ("NON", 200, "nonsense", "fitness and transcriptome", 1, 500, 30, 4000, 1.2, None),
]

# Window counts and all-distance counts point opposite ways on purpose, so a
# panel reading the wrong pair of columns gives the mirror share.
DIRECTION = {
    # edit: (window_upstream, window_downstream, upstream, downstream)
    "W1": (8, 2, 1, 9), "W2": (7, 1, 2, 8), "W3": (6, 2, 3, 7), "W4": (5, 1, 1, 5),
    "W5": (3, 1, 3, 1), "O1": (1, 5, 5, 1), "G915R": (1, 9, 9, 1), "O3": (0, 6, 6, 0),
    "NON": (2, 8, 8, 2), "SYN_IN": (0, 0, 0, 0),
}

NON_SYNONYMOUS = [row[0] for row in EDITS if row[2] != "synonymous"]


def feature_table():
    columns = ["edit", "residue", "consequence", "category", "events_a3ss", "events_total",
               "editing_gdna_pct", "de_total", "fitness_score_d19", "structure_pre_mrna_a"]
    return pd.DataFrame(EDITS, columns=columns)


def repeats_table():
    return pd.DataFrame([
        {"repeat": 4, "start": 600, "end": 700, "region": "HEAT 4-7"},
        {"repeat": 5, "start": 701, "end": 800, "region": "HEAT 4-7"},
        {"repeat": 9, "start": 900, "end": 950, "region": "HEAT 9-12"},
    ])


def direction_table():
    return pd.DataFrame([
        {"contrast": f"{edit}_vs_intergenic", "window_upstream": wu, "window_downstream": wd,
         "upstream": up, "downstream": down}
        for edit, (wu, wd, up, down) in DIRECTION.items()])


PROBE = r"""
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork)
})
for (file in c("palette.R", "theme.R", "correlations.R", "figures.R", "figure4_panels.R",
              "heat_severity_panels.R")) {
  source(file.path(REPORT, file))
}
pdf(NULL)
read <- function(path) as.data.frame(read_tsv(path, show_col_types = FALSE))
features <- read(FEATURES)
repeats <- read(REPEATS)
direction <- read(DIRECTION)
window <- heat_region_window(repeats)
colours <- c(missense = "#f2b134", nonsense = "#e1475e", synonymous = "#00a08a")

a3ss <- panel_hd_a3ss_share(features, window, "#f2b134")
upstream <- panel_hd_window_upstream(features, direction, window, "#f2b134")
severity <- panel_events_against_de(features, c(colours, intergenic = "#467db8"),
                                    c(events_total = 3, de_total = 0))
acceptors <- panel_hd_acceptors(features, direction, window,
                                features$edit[order(features$residue)], "#f2b134")
a3ss_test <- hd_group_test(a3ss_share_features(features), "a3ss_share", window)
upstream_test <- hd_group_test(window_direction_shares(features, direction),
                               "window_upstream_share", window)

cat(jsonlite::toJSON(list(
  window = as.list(window),
  is_ggplot = vapply(list(a3ss, upstream, severity, acceptors),
                     function(p) inherits(p, "ggplot"), TRUE),
  acceptor_measures = levels(acceptors$data$measure),
  acceptor_rows = nrow(acceptors$data),
  a3ss_edits = a3ss$data$edit,
  a3ss_groups = as.character(a3ss$data$group),
  a3ss_text = hd_group_text(a3ss_test),
  upstream_values = setNames(as.list(upstream$data$value), upstream$data$edit),
  upstream_text = hd_group_text(upstream_test),
  upstream_note = window_upstream_text(features, direction),
  severity_edits = severity$data$edit,
  severity_text = events_against_de_text(features, n_permutations = 500)),
  auto_unbox = TRUE, digits = NA))
"""


def run_r(tmp_path, body):
    script = tmp_path / "probe.R"
    script.write_text(f'source("{REPORT / "heat_severity_panels.R"}")\n' + body)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result.stdout


@pytest.fixture(scope="module")
def facts(tmp_path_factory):
    directory = tmp_path_factory.mktemp("heat_severity")
    paths = {}
    for name, builder in (("features", feature_table), ("repeats", repeats_table),
                          ("direction", direction_table)):
        path = directory / f"{name}.tsv"
        builder().to_csv(path, sep="\t", index=False, na_rep="NA")
        paths[name] = path
    script = directory / "probe.R"
    vars_block = "\n".join(f'{name.upper()} <- "{path}"' for name, path in paths.items())
    edits = ", ".join(f'"{edit}"' for edit in NON_SYNONYMOUS)
    script.write_text(f'REPORT <- "{REPORT}"\n{vars_block}\nEDITS <- c({edits})\n' + PROBE)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-3000:]
    return json.loads(result.stdout)


def test_the_heat_window_matches_the_toy_repeats(facts):
    assert facts["window"] == {"start": 600, "end": 800}


def test_every_panel_returns_a_plot(facts):
    assert all(facts["is_ggplot"])


def test_the_group_split_excludes_nonsense_and_synonymous(facts):
    assert set(facts["a3ss_edits"]) == {row[0] for row in EDITS if row[2] == "missense"}


def test_the_group_split_follows_the_heat_window_not_the_edit_name(facts):
    inside = {edit for edit, group in zip(facts["a3ss_edits"], facts["a3ss_groups"], strict=True)
              if group == "HEAT 4-7"}
    assert inside == {"W1", "W2", "W3", "W4", "W5"}
    assert "n = 5 and 3" in facts["a3ss_text"]


def test_the_upstream_share_reads_the_window_counts_not_the_all_distance_counts(facts):
    assert facts["upstream_values"]["W1"] == pytest.approx(80)
    assert facts["upstream_values"]["G915R"] == pytest.approx(10)


def test_an_edit_under_five_window_events_is_left_out_and_named(facts):
    assert "W5" not in facts["upstream_values"]
    assert "left out: W5" in facts["upstream_note"]
    assert "n = 4 and 3" in facts["upstream_text"]


def test_the_upstream_note_gives_the_heat_9_12_edit_its_counts(facts):
    assert "G915R, the only HEAT 9-12 edit, 1 upstream and 9 downstream" in facts["upstream_note"]


def test_the_severity_panel_draws_every_edit_and_the_controls(facts):
    assert "SYN_IN" in facts["severity_edits"]
    assert facts["severity_edits"][-1] == "controls"
    assert len(facts["severity_edits"]) == len(EDITS) + 1


def test_the_acceptor_facets_hold_both_heat_measures(facts):
    assert len(facts["acceptor_measures"]) == 2
    assert facts["acceptor_rows"] == len(facts["a3ss_edits"]) + len(facts["upstream_values"])


def test_the_severity_text_names_editing_held_fixed(facts):
    assert "editing held fixed" in facts["severity_text"]
    assert f"n = {len(NON_SYNONYMOUS)}" in facts["severity_text"]


def test_format_p_reads_a_tiny_p_as_a_bound(tmp_path):
    output = run_r(tmp_path, 'cat(format_p(0.0001), format_p(0.2), format_p(NA_real_))')
    assert output.split() == ["<", "0.001", "0.200", "NA"]


def test_p_label_never_writes_an_equals_before_a_bound(tmp_path):
    output = run_r(tmp_path, 'cat(p_label(0.0001), p_label(0.2), sep = "|")')
    assert output.split("|") == ["p < 0.001", "p = 0.200"]
