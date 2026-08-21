"""Filtering and testing rMATS tables, in the script and in its R counterpart.

Three rules, and the order between them is the point. An event resting on one or
two reads reaches |dPSI| 0.1 by chance (ADR 0007). An event at PSI 0.99 in both
groups moves as far on a three read wobble. And rMATS corrects across every
event it could count, so selecting on its FDR before dropping those two classes
does not control the false discovery rate of what is left (ADR 0008).
"""

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "collect_rmats.py"
CALIBRATION = ROOT / "workflow" / "scripts" / "rmats_calibration.py"
HELPERS = ROOT / "workflow" / "report" / "rmats.R"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import rmats_tables as rt  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]

# Three rows that all clear FDR and deltaPSI: the first is deep on both sides,
# the second has one shallow replicate in the test group, the third in the
# control group.
ROWS = [
    ["1", "ENSG1", "AAA", "chr1", "+", "100", "200", "10", "50",
     "40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10",
     "0.001", "0.01", "0.8,0.8,0.8", "0.4,0.4,0.4,0.4,0.4,0.4", "0.4"],
    ["2", "ENSG2", "BBB", "chr1", "+", "300", "400", "210", "250",
     "40,50,3", "10,10,2", "30,30,30,30,30,30", "10,10,10,10,10,10",
     "0.001", "0.01", "0.8,0.8,0.8", "0.4,0.4,0.4,0.4,0.4,0.4", "0.4"],
    ["3", "ENSG3", "CCC", "chr1", "+", "500", "600", "410", "450",
     "40,50,60", "10,10,10", "30,30,30,30,30,2", "10,10,10,10,10,1",
     "0.001", "0.01", "0.4,0.4,0.4", "0.8,0.8,0.8,0.8,0.8,0.8", "-0.4"],
]

# Deep on both sides and spliced in almost everywhere, which is the class the
# PSI floor exists for. Its p value is small because the coverage is high, not
# because the difference means anything.
CONSTITUTIVE = [
    ["4", "ENSG4", "DDD", "chr1", "+", "700", "800", "610", "650",
     "400,400,400", "1,1,1", "400,400,400,400,400,400", "20,20,20,20,20,20",
     "0.001", "0.01", "0.998,0.998,0.998", "0.96,0.96,0.96,0.96,0.96,0.96",
     "0.038"],
]


def write_table(directory, rows=None):
    path = directory / "all_reads" / "K700E_vs_intergenic" / "SE.MATS.JC.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows or ROWS, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def run_collect(tmp_path, min_reads, rows=None, stats=None, psi_floor=0.05):
    table = write_table(tmp_path, rows)
    output = tmp_path / "summary.tsv"
    command = [sys.executable, str(SCRIPT), "--mats", str(table),
               "--output", str(output), "--fdr", "0.05",
               "--min-delta-psi", "0.1",
               "--min-reads-per-replicate", str(min_reads)]
    if stats is not None:
        command += ["--event-stats", str(stats), "--psi-floor", str(psi_floor)]
    subprocess.run(command, check=True, capture_output=True, text=True, cwd=ROOT)
    return pd.read_table(output).iloc[0]


def test_every_replicate_needs_the_reads(tmp_path):
    """One shallow replicate on either side drops the event."""
    row = run_collect(tmp_path, 10)
    assert row["n_significant"] == 1
    assert row["n_supported"] == 1
    # All three would be called by selecting on the rMATS FDR first.
    assert row["n_significant_rmats_order"] == 3


def test_no_threshold_keeps_every_call(tmp_path):
    row = run_collect(tmp_path, 0)
    assert row["n_significant"] == 3
    assert row["n_significant_rmats_order"] == 3


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
def test_benjamini_hochberg_matches_r(tmp_path):
    values = [0.001, 0.008, 0.02, 0.04, 0.2, 0.2, 0.9]
    mine = rt.benjamini_hochberg(values)
    result = subprocess.run(
        ["Rscript", "-e",
         "cat(p.adjust(c(%s), method='BH'), sep=' ')" % ",".join(map(str, values))],
        check=True, capture_output=True, text=True)
    theirs = [float(v) for v in result.stdout.split()]
    assert np.allclose(mine, theirs)


def test_benjamini_hochberg_on_an_empty_set():
    assert rt.benjamini_hochberg([]).size == 0


def test_filtering_before_the_test_changes_which_events_are_called(tmp_path):
    """The whole point of ADR 0008, on a table where the two orders differ.

    One event is real and deep. Ninety are shallow and carry small p values,
    which is what a low coverage event does against a near-zero null. Correcting
    across all of them and then dropping the shallow ones leaves the real event
    at an FDR set by tests that were never interpretable.
    """
    rows = [ROWS[0]]
    for i in range(90):
        rows.append(
            [str(100 + i), f"ENSGx{i}", f"X{i}", "chr1", "+",
             str(1000 + 10 * i), str(1050 + 10 * i), "1", "2",
             "2,2,2", "1,1,1", "1,1,1,1,1,1", "2,2,2,2,2,2",
             "0.0004", "0.02", "0.7,0.7,0.7", "0.3,0.3,0.3,0.3,0.3,0.3", "0.4"])

    row = run_collect(tmp_path, 10, rows)
    assert row["n_supported"] == 1
    assert row["n_significant"] == 1
    # Ninety-one events pass if the rMATS FDR is used before the coverage filter.
    assert row["n_significant_rmats_order"] == 91


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
def test_the_r_helper_agrees_with_the_script(tmp_path):
    """The reports and the summary table have to call the same events."""
    rows = ROWS + CONSTITUTIVE
    table = write_table(tmp_path, rows)
    result = subprocess.run(
        ["Rscript", "-e", f"""
          source("{HELPERS}")
          t <- read.delim("{table}", colClasses = "character")
          calls <- rmats_call_table(t, fdr = 0.05, min_delta_psi = 0.1,
                                    min_reads = 10)
          cat(informative_reads(t), sep = " "); cat("|")
          cat(which(calls$significant), sep = " "); cat("|")
          cat(sum(!is.na(calls$refiltered_fdr)))
        """],
        check=True, capture_output=True, text=True)
    reads, significant, interpretable = result.stdout.strip().split("|")

    assert reads == "40 5 3 401"
    python_row = run_collect(tmp_path, 10, rows)
    assert len(significant.split()) == python_row["n_significant"]
    assert int(interpretable) == python_row["n_interpretable"]
    # Rows 1 and 4 are the deep ones; only row 1 also clears deltaPSI.
    assert significant == "1"


def test_the_calibration_grid_covers_every_combination(tmp_path):
    """One row per threshold combination, and the counts follow the thresholds."""
    table = write_table(tmp_path)
    output = tmp_path / "calibration.tsv"
    subprocess.run(
        [sys.executable, str(CALIBRATION), "--mats", str(table),
         "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1", "0.5",
         "--min-reads-per-replicate", "0", "10"],
        check=True, capture_output=True, text=True, cwd=ROOT)
    grid = pd.read_table(output)

    assert len(grid) == 4
    assert set(grid["contrast"]) == {"K700E_vs_intergenic"}
    at = lambda delta, reads: grid[(grid["min_delta_psi"] == delta)
                                   & (grid["min_reads_per_replicate"] == reads)]
    assert at(0.1, 0)["n_significant"].item() == 3
    assert at(0.1, 10)["n_significant"].item() == 1
    # None of the three reaches 0.5, whatever the coverage.
    assert at(0.5, 0)["n_significant"].item() == 0


def test_the_calibration_recomputes_the_fdr_per_coverage_threshold(tmp_path):
    """Each coverage threshold leaves a different set to correct across."""
    table = write_table(tmp_path)
    output = tmp_path / "calibration.tsv"
    subprocess.run(
        [sys.executable, str(CALIBRATION), "--mats", str(table),
         "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", "0", "10", "--psi-floor", "0.0", "0.05"],
        check=True, capture_output=True, text=True, cwd=ROOT)
    grid = pd.read_table(output)

    assert set(grid["psi_floor"]) == {0.0, 0.05}
    assert grid[grid["min_reads_per_replicate"] == 0]["n_interpretable"].max() == 3
    assert grid[grid["min_reads_per_replicate"] == 10]["n_interpretable"].max() == 1


def test_the_calibration_records_the_cstat_it_was_run_at(tmp_path):
    table = write_table(tmp_path)
    output = tmp_path / "calibration.tsv"
    subprocess.run(
        [sys.executable, str(CALIBRATION), "--mats", str(table),
         "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", "10", "--cstat", "0.2"],
        check=True, capture_output=True, text=True, cwd=ROOT)
    assert pd.read_table(output)["cstat"].unique().tolist() == [0.2]


STATS_COLUMNS = ["key", "n_libraries", "mean_reads", "min_reads",
                 "psi_q05", "psi_q95", "event"]

# The three events of ROWS as rmats_event_stats would describe them over 53
# libraries: one that varies, one spliced in everywhere, one spliced out
# everywhere. The keys are coordinates in sorted column-name order, which is
# what rmats_event_key and rt.event_key both build.
STATS_ROWS = [
    ["chr1:+:200:100:50:10", 53, 400.0, 30.0, 0.20, 0.80, "SE"],
    ["chr1:+:400:300:250:210", 53, 900.0, 500.0, 0.97, 0.999, "SE"],
    ["chr1:+:600:500:450:410", 53, 800.0, 400.0, 0.001, 0.02, "SE"],
]


def test_variable_events_keeps_only_what_moves():
    stats = pd.DataFrame(STATS_ROWS, columns=STATS_COLUMNS)
    keys = rt.variable_events(stats, 0.05, 0)
    assert keys == {"chr1:+:200:100:50:10"}
    # A floor of 0 is no filter at all.
    assert len(rt.variable_events(stats, 0.0, 0)) == 3


def test_variable_events_drops_the_thinly_covered():
    stats = pd.DataFrame(STATS_ROWS, columns=STATS_COLUMNS)
    assert rt.variable_events(stats, 0.0, 850) == {"chr1:+:400:300:250:210"}


def test_the_shared_filter_is_the_same_set_in_every_contrast(tmp_path):
    """Two contrasts over the same events correct across the same family."""
    stats = tmp_path / "event_stats.tsv"
    pd.DataFrame(STATS_ROWS, columns=STATS_COLUMNS).to_csv(
        stats, sep="\t", index=False)

    counts = {}
    for contrast in ("K700E_vs_intergenic", "chr10_vs_chr6a"):
        path = tmp_path / "all_reads" / contrast / "SE.MATS.JC.txt"
        path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(ROWS, columns=COLUMNS).to_csv(path, sep="\t", index=False)
        output = tmp_path / f"{contrast}.tsv"
        subprocess.run(
            [sys.executable, str(SCRIPT), "--mats", str(path),
             "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1",
             "--min-reads-per-replicate", "0",
             "--event-stats", str(stats), "--psi-floor", "0.05"],
            check=True, capture_output=True, text=True, cwd=ROOT)
        counts[contrast] = pd.read_table(output).iloc[0]["n_interpretable"]

    # Only the varying event of the three is left, in both.
    assert set(counts.values()) == {1}


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
def test_the_r_and_python_event_keys_and_filters_agree(tmp_path):
    table = write_table(tmp_path, ROWS)
    stats = tmp_path / "event_stats.tsv"
    pd.DataFrame(STATS_ROWS, columns=STATS_COLUMNS).to_csv(
        stats, sep="\t", index=False)

    result = subprocess.run(
        ["Rscript", "-e", f"""
          source("{HELPERS}")
          t <- read.delim("{table}", colClasses = "character")
          s <- read.delim("{stats}")
          cat(rmats_event_key(t), sep = " "); cat("|")
          cat(sort(variable_events(s, 0.05, 0)), sep = " ")
        """],
        check=True, capture_output=True, text=True)
    keys, kept = result.stdout.strip().split("|")

    raw = pd.read_table(table)
    assert keys.split() == list(rt.event_key(raw))
    assert kept.split() == sorted(rt.variable_events(
        pd.read_table(stats), 0.05, 0))


def test_the_residue_windows_reach_the_report_as_it_parses_them():
    """questions.Rmd splits the windows out of one string, so the two forms
    have to agree or a boundary silently moves."""
    import yaml

    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    windows = config["sf3b1"]["windows"]
    encoded = ";".join(f"{name}={bounds[0]}-{bounds[1]}"
                       for name, bounds in windows.items())

    parsed = {}
    for part in encoded.split(";"):
        name, bounds = part.split("=")
        first, last = bounds.split("-")
        parsed[name] = [int(first), int(last)]

    assert parsed == {name: list(bounds) for name, bounds in windows.items()}
    # Both windows sit inside the protein the hotspot map draws.
    for bounds in windows.values():
        assert 1 <= bounds[0] < bounds[1] <= config["sf3b1"]["protein_length"]
