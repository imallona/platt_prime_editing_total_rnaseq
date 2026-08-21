"""The shared event filter, computed once over every library.

rmats_event_set quantifies all libraries as one group, so its tables carry a PSI
and a read count per library. Reducing that here rather than inside a comparison
is what makes the tested set the same in every contrast. ADR 0008.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "rmats_event_stats.py"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import rmats_event_stats as res  # noqa: E402
import rmats_tables as rt  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IncLevel1", "IncLevel2",
    "IncLevelDifference",
]


def discovery_row(event_id, start, psi, inclusion, skipping):
    """One event across five libraries, as the discovery run writes it."""
    return [str(event_id), f"ENSG{event_id}", f"G{event_id}", "chr1", "+",
            str(start), str(start + 100), str(start - 90), str(start - 50),
            ",".join(inclusion), ",".join(skipping), ",".join(psi), "",
            ""]


ROWS = [
    # Varies from 0.02 to 0.90, which is the shape a cryptic acceptor has.
    discovery_row(1, 100, ["0.02", "0.03", "0.5", "0.88", "0.90"],
                  ["2", "3", "50", "88", "90"], ["98", "97", "50", "12", "10"]),
    # Spliced in everywhere.
    discovery_row(2, 300, ["0.99", "1.0", "0.98", "1.0", "0.995"],
                  ["990", "1000", "980", "1000", "995"], ["10", "0", "20", "0", "5"]),
    # Spliced out everywhere.
    discovery_row(3, 500, ["0.0", "0.01", "0.0", "0.02", "0.0"],
                  ["0", "10", "0", "20", "0"], ["900", "890", "900", "880", "900"]),
    # Varies, but on almost no reads.
    discovery_row(4, 700, ["0.0", "0.5", "1.0", "0.5", "0.0"],
                  ["0", "1", "2", "1", "0"], ["2", "1", "0", "1", "2"]),
]


def write_discovery(directory):
    path = directory / "SE.MATS.JC.txt"
    pd.DataFrame(ROWS, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def run_stats(tmp_path):
    output = tmp_path / "event_stats.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--mats", str(write_discovery(tmp_path)),
         "--output", str(output)],
        check=True, capture_output=True, text=True, cwd=ROOT)
    return pd.read_table(output)


def test_one_row_per_event_with_the_library_count(tmp_path):
    stats = run_stats(tmp_path)
    assert len(stats) == 4
    assert set(stats["n_libraries"]) == {5}
    assert set(stats["event"]) == {"SE"}


def test_the_quantiles_bracket_the_per_library_psi(tmp_path):
    stats = run_stats(tmp_path).set_index("key")
    varying = stats.loc["chr1:+:200:100:50:10"]
    assert 0.02 <= varying["psi_q05"] <= 0.05
    assert 0.88 <= varying["psi_q95"] <= 0.90


def test_the_filter_keeps_what_varies_and_drops_the_two_extremes(tmp_path):
    stats = run_stats(tmp_path)
    keys = rt.variable_events(stats, 0.05, 0)
    # Events 1 and 4 vary; 2 and 3 sit at an extreme in every library.
    assert keys == {"chr1:+:200:100:50:10", "chr1:+:800:700:650:610"}


def test_coverage_separates_the_thinly_supported_from_the_rest(tmp_path):
    stats = run_stats(tmp_path)
    # Event 4 varies but averages under 3 reads a library.
    assert len(rt.variable_events(stats, 0.05, 20)) == 1


def test_a_replicate_with_no_reads_is_skipped_not_read_as_zero():
    """rMATS writes NA for a library where the event has no reads at all."""
    assert list(res.per_library("0.5,NA,0.7")) == [0.5, 0.7]
    assert res.per_library("NA,NA").size == 0


def test_the_quantiles_are_rounded_so_a_threshold_is_not_a_coin_flip(tmp_path):
    """Six decimals is past anything rMATS reports, and stops a value sitting
    on a threshold from landing either side of it."""
    stats = run_stats(tmp_path)
    for column in ("psi_q05", "psi_q95"):
        assert (stats[column].round(rt.PSI_DECIMALS) == stats[column]).all()
