"""Choosing which rMATS calls get a sashimi figure.

rmats2sashimiplot parses the event file by column position, so a column added
here shifts every field it reads. That, and the two selection rules, are what
these check.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "select_sashimi_events.py"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import select_sashimi_events as sse  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]

DEEP = ["40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10"]


def row(event_id, symbol, start, delta, pvalue="0.0001"):
    return [str(event_id), f"ENSG{event_id}", symbol, "chr1", "+",
            str(start), str(start + 100), str(start - 90), str(start - 50),
            *DEEP, pvalue, "0.001", "0.8,0.8,0.8",
            "0.4,0.4,0.4,0.4,0.4,0.4", str(delta)]


def write_contrast(directory, per_event):
    """One MATS file per event class, as one contrast's output directory."""
    paths = []
    for event, rows in per_event.items():
        path = directory / f"{event}.MATS.JC.txt"
        pd.DataFrame(rows, columns=COLUMNS).to_csv(path, sep="\t", index=False)
        paths.append(path)
    return paths


def write_literature(directory, symbols):
    path = directory / "literature_genes.tsv"
    pd.DataFrame({"symbol": symbols, "gencode_symbol": symbols}).to_csv(
        path, sep="\t", index=False)
    return path


def run_select(tmp_path, per_event, symbols, top=2):
    mats = write_contrast(tmp_path, per_event)
    literature = write_literature(tmp_path, symbols)
    outdir = tmp_path / "chosen"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--mats", *map(str, mats),
         "--literature", str(literature), "--outdir", str(outdir),
         "--top", str(top), "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", "0"],
        check=True, capture_output=True, text=True, cwd=ROOT)
    return outdir, pd.read_table(outdir / "chosen.tsv")


def test_every_literature_hit_is_drawn_whatever_its_rank(tmp_path):
    """The positive control set is the point; it is not ranked away."""
    per_event = {
        "A3SS": [row(i, f"LIT{i}", 1000 + 200 * i, 0.11 + 0.001 * i)
                 for i in range(6)],
        "SE": [row(20, "BIG", 9000, 0.9)],
    }
    _, chosen = run_select(tmp_path, per_event, [f"LIT{i}" for i in range(6)])

    assert (chosen["reason"] == "literature").sum() == 6
    # The one big non-literature event still gets in on effect size.
    assert set(chosen.loc[chosen["reason"] == "top effect", "geneSymbol"]) == {"BIG"}


def test_the_top_events_are_taken_across_classes_not_within_each(tmp_path):
    """A contrast whose signal is all A3SS should not also get two weak SE."""
    per_event = {
        "A3SS": [row(1, "AAA", 1000, 0.9), row(2, "BBB", 2000, 0.8)],
        "SE": [row(3, "CCC", 3000, 0.11)],
    }
    _, chosen = run_select(tmp_path, per_event, [], top=2)

    assert len(chosen) == 2
    assert set(chosen["geneSymbol"]) == {"AAA", "BBB"}
    assert set(chosen["event"]) == {"A3SS"}


def test_a_class_with_nothing_chosen_gets_a_header_only_file(tmp_path):
    """The plotting rule declares one file per class and skips the empty ones."""
    per_event = {
        "A3SS": [row(1, "AAA", 1000, 0.9)],
        "SE": [row(2, "CCC", 3000, 0.11)],
    }
    outdir, _ = run_select(tmp_path, per_event, [], top=1)

    assert len(pd.read_table(outdir / "A3SS.txt")) == 1
    empty = outdir / "SE.txt"
    assert empty.exists()
    assert len(empty.read_text().splitlines()) == 1


def test_the_event_file_carries_the_rmats_columns_and_nothing_else(tmp_path):
    """rmats2sashimiplot reads by position, so an extra column shifts them all."""
    per_event = {"A3SS": [row(1, "AAA", 1000, 0.9)]}
    outdir, _ = run_select(tmp_path, per_event, [])
    written = pd.read_table(outdir / "A3SS.txt")
    assert list(written.columns) == COLUMNS


RI_COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
    "downstreamES", "downstreamEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]


def ri_row(event_id, symbol, start, delta):
    """One retained intron row, with the column names rMATS gives that class."""
    return [str(event_id), f"ENSG{event_id}", symbol, "chr17", "-",
            str(start), str(start + 687), str(start), str(start + 142),
            str(start + 553), str(start + 687),
            *DEEP, "0.0001", "0.001", "0.8,0.8,0.8",
            "0.4,0.4,0.4,0.4,0.4,0.4", str(delta)]


def test_coordinates_are_written_as_integers(tmp_path):
    """rmats2sashimiplot calls int() on the coordinate fields.

    The classes name their coordinate columns differently. Rows of several
    classes in one frame leave NaN in the columns a class does not have, which
    turns the coordinates of the ones it does into floats, and the plot job
    dies on "64503429.0".
    """
    se = tmp_path / "SE.MATS.JC.txt"
    pd.DataFrame([row(1, "AAA", 1000, 0.9)], columns=COLUMNS).to_csv(
        se, sep="\t", index=False)
    ri = tmp_path / "RI.MATS.JC.txt"
    pd.DataFrame([ri_row(2, "DDX5", 64503429, 0.8)], columns=RI_COLUMNS).to_csv(
        ri, sep="\t", index=False)
    literature = write_literature(tmp_path, ["AAA", "DDX5"])
    outdir = tmp_path / "chosen"

    subprocess.run(
        [sys.executable, str(SCRIPT), "--mats", str(se), str(ri),
         "--literature", str(literature), "--outdir", str(outdir),
         "--top", "2", "--fdr", "0.05", "--min-delta-psi", "0.1",
         "--min-reads-per-replicate", "0"],
        check=True, capture_output=True, text=True, cwd=ROOT)

    written = pd.read_table(outdir / "RI.txt", dtype=str)
    assert list(written.columns) == RI_COLUMNS
    coordinates = written.loc[0, "riExonStart_0base":"downstreamEE"]
    assert list(coordinates) == ["64503429", "64504116", "64503429",
                                 "64503571", "64503982", "64504116"]


def test_an_event_below_the_thresholds_is_never_drawn(tmp_path):
    per_event = {"A3SS": [row(1, "LIT", 1000, 0.02)]}
    _, chosen = run_select(tmp_path, per_event, ["LIT"])
    assert len(chosen) == 0


def test_the_literature_symbols_come_from_the_resolved_column(tmp_path):
    """The lab csv spells two genes the way an older annotation did."""
    path = tmp_path / "literature_genes.tsv"
    pd.DataFrame({"symbol": ["SETP2"], "gencode_symbol": ["SEPT2"]}).to_csv(
        path, sep="\t", index=False)
    assert sse.literature_symbols(path) == {"SEPT2"}


def test_a_literature_table_without_the_resolved_column_is_an_error(tmp_path):
    path = tmp_path / "bad.tsv"
    pd.DataFrame({"symbol": ["SEPT2"]}).to_csv(path, sep="\t", index=False)
    with pytest.raises(SystemExit, match="gencode_symbol"):
        sse.literature_symbols(path)


# The group indices rmats2sashimiplot needs are worked out in sashimi.smk, which
# pytest cannot import. The function is lifted out of the file and run against a
# stub, so the test exercises the code the workflow runs rather than a copy.
SASHIMI_RULES = ROOT / "workflow" / "rules" / "sashimi.smk"


def group_info_function(contrasts, groups):
    import re
    source = SASHIMI_RULES.read_text()
    match = re.search(r"^def sashimi_group_info\(.*?(?=^\w|\Z)", source,
                      re.S | re.M)
    assert match, "sashimi_group_info is gone from sashimi.smk"
    namespace = {"RMATS_CONTRASTS": contrasts,
                 "contrast_groups": lambda c: groups[c]}
    exec(match.group(0), namespace)
    return namespace["sashimi_group_info"]


def test_the_group_indices_run_over_the_two_bam_lists_as_one():
    """rmats2sashimiplot numbers b1 then b2 as a single list, from 1."""
    contrasts = {"K700E_vs_intergenic": (["K700E"], ["chr10", "chr6a"])}
    groups = {"K700E_vs_intergenic": (
        ["d6_A6_r1", "d6_A6_r2", "d6_A6_r3"],
        ["d6_B1_r1", "d6_B1_r2", "d6_B1_r3",
         "d6_B2_r1", "d6_B2_r2", "d6_B2_r3"])}
    build = group_info_function(contrasts, groups)

    assert build("K700E_vs_intergenic") == ["K700E:1-3", "chr10_chr6a:4-9"]


def test_a_control_against_control_contrast_splits_evenly():
    contrasts = {"chr10_vs_chr6a": (["chr10"], ["chr6a"])}
    groups = {"chr10_vs_chr6a": (["a1", "a2", "a3"], ["b1", "b2", "b3"])}
    build = group_info_function(contrasts, groups)

    assert build("chr10_vs_chr6a") == ["chr10:1-3", "chr6a:4-6"]


def test_a_condition_with_two_replicates_shifts_the_control_indices():
    """I641I lost a library to the low yield flag, so its group is short."""
    contrasts = {"I641I_vs_intergenic": (["I641I"], ["chr10", "chr6a"])}
    groups = {"I641I_vs_intergenic": (["c1", "c2"], [f"d{i}" for i in range(6)])}
    build = group_info_function(contrasts, groups)

    assert build("I641I_vs_intergenic") == ["I641I:1-2", "chr10_chr6a:3-8"]
