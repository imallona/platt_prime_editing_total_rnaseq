"""significant_events.py against collect_rmats.py on tables small enough to read.

The event list has to be the events collect_rmats counts, row for row, and the
tested table has to say which genes could have been called at all.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
SCRIPT = SCRIPTS / "significant_events.py"
COLLECT = SCRIPTS / "collect_rmats.py"

sys.path.insert(0, str(SCRIPTS))

import rmats_tables as rt  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]

DEEP = "40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10"
SHALLOW_TEST = "40,50,3", "10,10,2", "30,30,30,30,30,30", "10,10,10,10,10,10"


def row(event_id, gene, symbol, start, counts, pvalue, delta_psi):
    return [event_id, gene, symbol, "chr1", "+", str(start), str(start + 100),
            str(start - 90), str(start - 50), *counts, pvalue, "0.01",
            "0.8,0.8,0.8", "0.4,0.4,0.4,0.4,0.4,0.4", delta_psi]


# ENSG1 is called; ENSG2 is shallow in one test replicate, so it is not even
# testable; ENSG3 is deep but its deltaPSI is below 0.1; ENSG4 is deep, clears
# the test and moves the other way.
ROWS = [
    row("1", "ENSG1", "AAA", 100, DEEP, "0.001", "0.4"),
    row("2", "ENSG2", "BBB", 300, SHALLOW_TEST, "0.001", "0.4"),
    row("3", "ENSG3", "CCC", 500, DEEP, "0.001", "0.05"),
    row("4", "ENSG4", "DDD", 700, DEEP, "0.002", "-0.3"),
]


def write_mats(root, contrast, event, rows):
    path = root / "all_reads" / contrast / f"{event}.MATS.JC.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def run(tmp_path, paths, min_reads=10, stats=None, psi_floor=0.05):
    events = tmp_path / "events.tsv"
    tested = tmp_path / "tested.tsv"
    command = [sys.executable, str(SCRIPT), "--mats", *map(str, paths),
               "--events-output", str(events), "--tested-output", str(tested),
               "--fdr", "0.05", "--min-delta-psi", "0.1",
               "--min-reads-per-replicate", str(min_reads)]
    if stats is not None:
        command += ["--event-stats", str(stats), "--psi-floor", str(psi_floor)]
    subprocess.run(command, check=True, capture_output=True, text=True, cwd=SCRIPTS)
    return pd.read_table(events), pd.read_table(tested)


def run_collect(tmp_path, paths, min_reads=10):
    output = tmp_path / "summary.tsv"
    subprocess.run([sys.executable, str(COLLECT), "--mats", *map(str, paths),
                    "--output", str(output), "--fdr", "0.05", "--min-delta-psi", "0.1",
                    "--min-reads-per-replicate", str(min_reads)],
                   check=True, capture_output=True, text=True, cwd=SCRIPTS)
    return pd.read_table(output)


def test_the_called_events_are_the_ones_collect_rmats_counts(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, _ = run(tmp_path, paths)
    summary = run_collect(tmp_path, paths)
    assert len(events) == summary.loc[0, "n_significant"] == 2
    assert sorted(events["gene_id"]) == ["ENSG1", "ENSG4"]


def test_an_event_carries_its_gene_contrast_and_class(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, _ = run(tmp_path, paths)
    first = events.set_index("gene_id").loc["ENSG1"]
    assert first["gene_name"] == "AAA"
    assert first["contrast"] == "K700E_vs_intergenic"
    assert first["event"] == "SE"
    assert first["read_set"] == "all_reads"
    assert first["event_id"] == 1


def test_delta_psi_keeps_the_rmats_sign(tmp_path):
    """Group 1 minus group 2, as rMATS writes it; the edit is group 1."""
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, _ = run(tmp_path, paths)
    signs = events.set_index("gene_id")["delta_psi"]
    assert signs["ENSG1"] == pytest.approx(0.4)
    assert signs["ENSG4"] == pytest.approx(-0.3)


def test_the_fdr_is_recomputed_over_the_testable_events(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, _ = run(tmp_path, paths)
    table = rt.read_mats(paths[0])
    kept = rt.interpretable(table, 10)
    expected = dict(zip(kept["GeneID"], rt.benjamini_hochberg(kept["PValue"]), strict=True))
    for gene, fdr in zip(events["gene_id"], events["refiltered_fdr"], strict=True):
        assert fdr == pytest.approx(expected[gene])


def test_a_shallow_gene_is_neither_called_nor_testable(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, tested = run(tmp_path, paths)
    assert "ENSG2" not in set(events["gene_id"])
    assert "ENSG2" not in set(tested["gene_id"])


def test_a_testable_gene_without_a_call_is_in_the_tested_table(tmp_path):
    """ENSG3 was testable and not called."""
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, tested = run(tmp_path, paths)
    assert "ENSG3" not in set(events["gene_id"])
    assert set(tested["gene_id"]) == {"ENSG1", "ENSG3", "ENSG4"}


def test_without_a_coverage_rule_the_shallow_gene_counts(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, tested = run(tmp_path, paths, min_reads=0)
    assert "ENSG2" in set(events["gene_id"])
    assert "ENSG2" in set(tested["gene_id"])


def test_testable_events_are_counted_per_gene(tmp_path):
    rows = ROWS + [row("5", "ENSG1", "AAA", 900, DEEP, "0.5", "0.01")]
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", rows)]
    _, tested = run(tmp_path, paths)
    counts = tested.set_index("gene_id")["n_interpretable"]
    assert counts["ENSG1"] == 2
    assert counts["ENSG3"] == 1


def test_contrasts_and_classes_are_kept_apart(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS),
             write_mats(tmp_path, "K700E_vs_intergenic", "RI", ROWS[:1]),
             write_mats(tmp_path, "G241ter_vs_intergenic", "SE", ROWS[3:])]
    events, tested = run(tmp_path, paths)
    per_table = events.groupby(["contrast", "event"]).size().to_dict()
    assert per_table == {("K700E_vs_intergenic", "SE"): 2,
                         ("K700E_vs_intergenic", "RI"): 1,
                         ("G241ter_vs_intergenic", "SE"): 1}
    assert set(tested["contrast"]) == {"K700E_vs_intergenic", "G241ter_vs_intergenic"}
    summary = run_collect(tmp_path, paths)
    assert summary["n_significant"].sum() == len(events)


def test_a_table_with_no_call_still_writes_the_header(tmp_path):
    paths = [write_mats(tmp_path, "P363P_vs_intergenic", "SE", ROWS[2:3])]
    events, tested = run(tmp_path, paths)
    assert events.empty
    assert list(events.columns) == [
        "read_set", "contrast", "event", "key", "event_id", "gene_id", "gene_name",
        "delta_psi", "refiltered_fdr", "informative"]
    assert list(tested["gene_id"]) == ["ENSG3"]


def test_the_psi_floor_drops_a_constitutive_event(tmp_path):
    """The shared filter of ADR 0008 applies here as in collect_rmats."""
    constitutive = row("6", "ENSG6", "FFF", 1100, DEEP, "0.001", "0.4")
    rows = ROWS + [constitutive]
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", rows)]
    keys = rt.event_key(pd.DataFrame(rows, columns=COLUMNS))
    stats = tmp_path / "stats.tsv"
    pd.DataFrame({"key": keys, "n_libraries": 9, "mean_reads": 50.0, "min_reads": 10.0,
                  "psi_q05": [0.3] * len(ROWS) + [0.99],
                  "psi_q95": [0.7] * len(ROWS) + [1.0],
                  "event": "SE"}).to_csv(stats, sep="\t", index=False)
    events, tested = run(tmp_path, paths, stats=stats)
    assert "ENSG6" not in set(events["gene_id"])
    assert "ENSG6" not in set(tested["gene_id"])
    unfiltered, _ = run(tmp_path, paths)
    assert "ENSG6" in set(unfiltered["gene_id"])


def test_the_event_key_matches_the_shared_key(tmp_path):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", "SE", ROWS)]
    events, _ = run(tmp_path, paths)
    table = rt.read_mats(paths[0])
    keys = dict(zip(table["GeneID"], rt.event_key(table), strict=True))
    for gene, key in zip(events["gene_id"], events["key"], strict=True):
        assert key == keys[gene]


def test_no_tables_is_an_error(tmp_path):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--mats", "--events-output", "e.tsv",
         "--tested-output", "t.tsv", "--fdr", "0.05", "--min-delta-psi", "0.1"],
        capture_output=True, text=True, cwd=tmp_path)
    assert result.returncode != 0
