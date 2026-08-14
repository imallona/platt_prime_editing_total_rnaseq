"""The read support rule collect_rmats.py applies, and its R counterpart.

An event resting on one or two reads reaches |dPSI| >= 0.1 by chance, and most
of what the control against control contrast called was that. ADR 0007.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "collect_rmats.py"
CALIBRATION = ROOT / "workflow" / "scripts" / "rmats_calibration.py"
HELPERS = ROOT / "workflow" / "report" / "rmats.R"

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevelDifference",
]

# Three rows that all clear FDR and deltaPSI: the first is deep on both sides,
# the second has one shallow replicate in the test group, the third in the
# control group.
ROWS = [
    ["1", "ENSG1", "AAA", "chr1", "+", "100", "200", "10", "50",
     "40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10",
     "0.001", "0.01", "0.4"],
    ["2", "ENSG2", "BBB", "chr1", "+", "300", "400", "210", "250",
     "40,50,3", "10,10,2", "30,30,30,30,30,30", "10,10,10,10,10,10",
     "0.001", "0.01", "0.4"],
    ["3", "ENSG3", "CCC", "chr1", "+", "500", "600", "410", "450",
     "40,50,60", "10,10,10", "30,30,30,30,30,2", "10,10,10,10,10,1",
     "0.001", "0.01", "-0.4"],
]


def write_table(directory):
    path = directory / "all_reads" / "K700E_vs_intergenic" / "SE.MATS.JC.txt"
    path.parent.mkdir(parents=True)
    pd.DataFrame(ROWS, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def run_collect(tmp_path, min_reads):
    table = write_table(tmp_path)
    output = tmp_path / "summary.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--mats", str(table), "--output", str(output),
         "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", str(min_reads)],
        check=True, capture_output=True, text=True, cwd=ROOT)
    return pd.read_table(output).iloc[0]


def test_every_replicate_needs_the_reads(tmp_path):
    """One shallow replicate on either side drops the event."""
    row = run_collect(tmp_path, 10)
    assert row["n_significant"] == 1
    assert row["n_supported"] == 1
    assert row["n_significant_unsupported"] == 2


def test_no_threshold_keeps_every_call(tmp_path):
    row = run_collect(tmp_path, 0)
    assert row["n_significant"] == 3
    assert row["n_significant_unsupported"] == 0


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not on PATH")
def test_the_r_helper_agrees_with_the_script(tmp_path):
    """The reports and the summary table have to call the same events."""
    table = write_table(tmp_path)
    result = subprocess.run(
        ["Rscript", "-e", f"""
          source("{HELPERS}")
          t <- read.delim("{table}", colClasses = "character")
          cat(informative_reads(t), sep = " ")
        """],
        check=True, capture_output=True, text=True)
    assert result.stdout.strip() == "40 5 3"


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


def test_the_calibration_records_the_cstat_it_was_run_at(tmp_path):
    table = write_table(tmp_path)
    output = tmp_path / "calibration.tsv"
    subprocess.run(
        [sys.executable, str(CALIBRATION), "--mats", str(table),
         "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", "10", "--cstat", "0.2"],
        check=True, capture_output=True, text=True, cwd=ROOT)
    assert pd.read_table(output)["cstat"].unique().tolist() == [0.2]
