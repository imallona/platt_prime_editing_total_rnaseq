"""Shape checks on the tables the QC report reads.

Two failures got into results and were invisible until someone read the files.
`junction_stats.py` wrote one row per sample and pool but only named the sample,
so a topped up library produced two identical keys and the read length panel
compared the wrong thing. `filter_junctions.py` wrote three fields under a two
column header, so the table was not a rectangle.

Neither showed up as an error. Both are caught here by writing a small run and
checking the shape of what comes out, rather than by asserting on numbers.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"

# chr1 with two transcripts sharing a donor at 1201. T1 accepts at 2000, T2 at
# 1986, so the acceptor 14 nt upstream is itself annotated. That is the DYNLL1
# situation and the reason novelty has to be decided against this GTF rather
# than against the flag STAR writes.
GTF = """\
chr1\ttest\texon\t1000\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\ttest\texon\t2000\t2200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\ttest\texon\t1000\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T2";
chr1\ttest\texon\t1986\t2200\t.\t+\t.\tgene_id "G1"; transcript_id "T2";
"""

# chrom, intron start, intron end, strand code, motif, annotated, unique, multi, overhang
SJ_ANNOTATED = "chr1\t1201\t1999\t1\t1\t1\t50\t0\t30\n"
SJ_CRYPTIC = "chr1\t1201\t1979\t1\t1\t0\t2\t0\t12\n"


def write_run(root, layout):
    """layout maps (sample, pool) to SJ.out.tab text. Returns the paths."""
    paths = []
    for (sample, pool), text in layout.items():
        directory = root / "pass2" / sample / pool
        directory.mkdir(parents=True)
        (directory / "SJ.out.tab").write_text(text)
        paths.append(str(directory / "SJ.out.tab"))
    gtf = root / "annotation.gtf"
    gtf.write_text(GTF)
    return paths, gtf


def run_junction_stats(tmp_path, layout):
    paths, gtf = write_run(tmp_path, layout)
    summary = tmp_path / "junction_summary.tsv"
    candidates = tmp_path / "candidates.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "junction_stats.py"),
         "--sj", *paths, "--gtf", str(gtf),
         "--summary", str(summary),
         "--summary-library", str(tmp_path / "summary_library.tsv"),
         "--candidates", str(candidates),
         "--competing", str(tmp_path / "competing.tsv"),
         "--min-reads", "3", "--shift-min", "5", "--shift-max", "50"],
        check=True, capture_output=True, text=True,
    )
    return pd.read_table(summary), pd.read_table(candidates)


def test_summary_has_one_unique_key_per_row(tmp_path):
    """A topped up library used to produce two rows that could not be told apart."""
    summary, _ = run_junction_stats(tmp_path, {
        ("s1", "POOL-1507"): SJ_ANNOTATED,
        ("s1", "POOL-1532"): SJ_ANNOTATED,
        ("s2", "POOL-1507"): SJ_ANNOTATED,
    })
    assert {"sample_id", "pool"} <= set(summary.columns)
    assert len(summary) == 3
    assert not summary.duplicated(subset=["sample_id", "pool"]).any()


def test_a_second_pool_does_not_replace_the_first(tmp_path):
    """Keyed by sample alone, one pool of every topped up library vanished."""
    summary, candidates = run_junction_stats(tmp_path, {
        ("s1", "POOL-1507"): SJ_ANNOTATED + SJ_CRYPTIC,
        ("s1", "POOL-1532"): SJ_ANNOTATED + SJ_CRYPTIC,
    })
    assert sorted(summary["pool"]) == ["POOL-1507", "POOL-1532"]
    # Two reads in each pool is four in the library, so it clears --min-reads 3
    # and the junction survives. Filtered per pool it would clear neither.
    assert len(candidates) == 1
    assert candidates["total_unique_reads"].iloc[0] == 4


def test_pooled_junction_summary_is_rectangular(tmp_path):
    """It carried a third field on some rows under a two column header."""
    paths, _ = write_run(tmp_path, {
        ("s1", "POOL-1507"): SJ_ANNOTATED,
        ("s2", "POOL-1507"): SJ_ANNOTATED,
    })
    output = tmp_path / "pooled.tab"
    summary = tmp_path / "pooled.summary.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "filter_junctions.py"),
         "--sj", *paths, "--output", str(output), "--summary", str(summary),
         "--min-unique-reads", "3", "--min-samples", "1"],
        check=True, capture_output=True, text=True,
    )
    widths = {len(line.split("\t"))
              for line in summary.read_text().splitlines() if line}
    assert widths == {3}, f"ragged table, row widths {sorted(widths)}"
    pd.read_table(summary)


@pytest.mark.parametrize("min_samples,expected", [("1", 1), ("2", 0)])
def test_min_samples_controls_singleton_junctions(tmp_path, min_samples, expected):
    """A cryptic acceptor appears in one library, which is why the default is 1."""
    paths, _ = write_run(tmp_path, {
        ("s1", "POOL-1507"): SJ_ANNOTATED + SJ_CRYPTIC.replace("\t2\t", "\t9\t"),
        ("s2", "POOL-1507"): SJ_ANNOTATED,
    })
    output = tmp_path / "pooled.tab"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "filter_junctions.py"),
         "--sj", *paths, "--output", str(output),
         "--summary", str(tmp_path / "s.tsv"),
         "--min-unique-reads", "3", "--min-samples", min_samples],
        check=True, capture_output=True, text=True,
    )
    kept = [line for line in output.read_text().splitlines() if line]
    assert len(kept) == expected


# One donor, two acceptors 14 nt apart, as in DYNLL1. The upstream one is
# annotated, which is what made the novel-junction scan blind to it.
SJ_MAJOR = "chr1\t1201\t1999\t1\t1\t1\t100\t0\t30\n"
SJ_MINOR = "chr1\t1201\t1985\t1\t1\t1\t40\t0\t20\n"


def run_competing(tmp_path, layout):
    paths, gtf = write_run(tmp_path, layout)
    competing = tmp_path / "competing.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPTS / "junction_stats.py"),
         "--sj", *paths, "--gtf", str(gtf),
         "--summary", str(tmp_path / "s.tsv"),
         "--summary-library", str(tmp_path / "sl.tsv"),
         "--candidates", str(tmp_path / "c.tsv"),
         "--competing", str(competing),
         "--min-reads", "3", "--shift-min", "5", "--shift-max", "50"],
        check=True, capture_output=True, text=True,
    )
    return pd.read_table(competing)


def test_an_annotated_competing_acceptor_is_reported(tmp_path):
    """The DYNLL1 case: the shifted acceptor is annotated, so the novel-junction
    scan never saw it, but the usage ratio is the whole signal."""
    competing = run_competing(tmp_path, {
        ("mut", "POOL-1507"): SJ_MAJOR + SJ_MINOR,
        ("ctl", "POOL-1507"): SJ_MAJOR,
    })
    assert len(competing) == 2
    row = competing[competing["sample_id"] == "mut"].iloc[0]
    assert row["offset_nt"] == -14
    assert bool(row["minor_annotated"])
    assert row["psi_minor"] == pytest.approx(40 / 140)
    assert competing[competing["sample_id"] == "ctl"]["psi_minor"].iloc[0] == 0


def test_competing_offset_is_signed_by_transcription_direction(tmp_path):
    """On the minus strand the upstream acceptor has the larger coordinate."""
    major = "chr1\t1201\t1999\t2\t1\t1\t100\t0\t30\n"
    minor = "chr1\t1215\t1999\t2\t1\t0\t40\t0\t20\n"
    competing = run_competing(tmp_path, {("mut", "POOL-1507"): major + minor})
    assert competing["offset_nt"].iloc[0] == -14
    assert not bool(competing["minor_annotated"].iloc[0])
