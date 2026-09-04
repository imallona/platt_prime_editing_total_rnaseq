"""The direction of each A3SS shift, and whether the gained site is annotated.

Two things go wrong silently here. The sign of dPSI names the gained form, not
the gained acceptor's side, and the two swap between strands; and the GTF and
rMATS write the same acceptor in different coordinates, so a one-base drift
turns every gained site novel. The tests plant events on both strands with a
known gained side and a known annotation status.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import acceptor_direction as ad  # noqa: E402

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "longExonStart_0base", "longExonEnd", "shortES", "shortEE",
    "flankingES", "flankingEE",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
    "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference",
]


@pytest.fixture
def gtf(tmp_path):
    """One two exon gene per strand.

    Plus: exons 1000-1100 and 2000-2100, so the annotated acceptor is exon
    start 2000, anchor 1999. Minus: exons 5000-5100 and 6000-6100, so the
    annotated acceptor is exon end 5100, anchor 5099.
    """
    path = tmp_path / "test.gtf"
    lines = []
    for strand, gene, blocks in (("+", "PLUS", [(1000, 1100), (2000, 2100)]),
                                 ("-", "MINUS", [(5000, 5100), (6000, 6100)])):
        for start, end in blocks:
            lines.append("\t".join([
                "chr1", "t", "exon", str(start), str(end), ".", strand, ".",
                f'gene_id "{gene}"; transcript_id "{gene}_T"; gene_name "{gene}";']))
    path.write_text("\n".join(lines) + "\n")
    return path


def a3ss_row(index, strand, long_start, long_end, short_start, short_end,
             delta, gene="G"):
    """A deeply covered, called event. rMATS starts are 0-based, ends 1-based."""
    return [str(index), f"ENSG{index}", gene, "chr1", strand,
            str(long_start), str(long_end), str(short_start), str(short_end),
            "0", "0",
            "40,50,60", "10,10,10", "30,30,30,30,30,30", "10,10,10,10,10,10",
            "0.0001", "0.001", "0.8,0.8,0.8", "0.4,0.4,0.4,0.4,0.4,0.4",
            str(delta)]


def write_mats(directory, contrast, rows):
    path = directory / "all_reads" / contrast
    path.mkdir(parents=True, exist_ok=True)
    file_path = path / "A3SS.MATS.JC.txt"
    pd.DataFrame(rows, columns=COLUMNS).to_csv(file_path, sep="\t", index=False)
    return file_path


def test_annotated_acceptors_follow_the_rmats_anchor_convention(gtf):
    annotated = ad.annotated_acceptors(gtf)
    assert ("chr1", "+", 1999) in annotated
    assert ("chr1", "-", 5099) in annotated
    assert len(annotated) == 2


def plus_events():
    """Annotated acceptor at exon start 2000 (anchor 1999).

    Event 1: long form starts 20 nt upstream at 1980 (anchor 1979) and gains,
    so the edit shifts upstream onto a novel site.
    Event 2: same pair, the short form gains: a shift downstream onto the
    annotated site, which is the lost site of event 1.
    Event 3: long form is the annotated one (anchor 1999), short form starts
    20 nt into the exon at 2020 (anchor 2019) and gains: downstream, novel.
    """
    return [
        a3ss_row(1, "+", 1979, 2100, 1999, 2100, 0.4),
        a3ss_row(2, "+", 1979, 2100, 1999, 2100, -0.4),
        a3ss_row(3, "+", 1999, 2100, 2019, 2100, -0.4),
    ]


def minus_events():
    """Annotated acceptor at exon end 5100 (anchor 5099), read leftward.

    Event 4: the long form ends 20 nt further into the intron at 5120
    (anchor 5119) and gains: upstream, novel.
    Event 5: the long form is annotated (end 5100), the short form ends 20 nt
    into the exon at 5080 (anchor 5079) and gains: downstream, novel.
    """
    return [
        a3ss_row(4, "-", 5000, 5120, 5000, 5100, 0.4),
        a3ss_row(5, "-", 5000, 5100, 5000, 5080, -0.4),
    ]


def run(tmp_path, gtf, per_contrast, **overrides):
    paths = [write_mats(tmp_path, contrast, rows)
             for contrast, rows in per_contrast.items()]
    events = tmp_path / "events.tsv"
    summary = tmp_path / "summary.tsv"
    argv = ["--mats", *map(str, paths), "--gtf", str(gtf),
            "--events-output", str(events), "--summary-output", str(summary),
            "--fdr", "0.05", "--min-delta-psi", "0.1",
            "--min-reads-per-replicate", "10"]
    for key, value in overrides.items():
        argv += [f"--{key.replace('_', '-')}", str(value)]
    ad.main(argv)
    return pd.read_table(events), pd.read_table(summary)


def test_direction_and_annotation_on_the_plus_strand(tmp_path, gtf):
    events, _ = run(tmp_path, gtf, {"K700E_vs_intergenic": plus_events()})
    by_id = events.set_index("event_id")
    assert by_id.loc[1, "direction"] == "upstream"
    assert by_id.loc[1, "gained_acceptor"] == 1979
    assert not by_id.loc[1, "gained_annotated"]
    assert by_id.loc[1, "lost_acceptor"] == 1999
    assert by_id.loc[1, "lost_annotated"]

    assert by_id.loc[2, "direction"] == "downstream"
    assert by_id.loc[2, "gained_acceptor"] == 1999
    assert by_id.loc[2, "gained_annotated"]

    assert by_id.loc[3, "direction"] == "downstream"
    assert by_id.loc[3, "gained_acceptor"] == 2019
    assert not by_id.loc[3, "gained_annotated"]
    assert by_id.loc[3, "lost_annotated"]
    assert (by_id["shift_nt"] == 20).all()
    assert by_id["in_window"].all()


def test_direction_on_the_minus_strand_follows_transcript_order(tmp_path, gtf):
    events, _ = run(tmp_path, gtf, {"G915R_vs_intergenic": minus_events()})
    by_id = events.set_index("event_id")
    assert by_id.loc[4, "direction"] == "upstream"
    assert by_id.loc[4, "gained_acceptor"] == 5119
    assert not by_id.loc[4, "gained_annotated"]
    assert by_id.loc[4, "lost_acceptor"] == 5099
    assert by_id.loc[4, "lost_annotated"]
    assert by_id.loc[5, "direction"] == "downstream"
    assert by_id.loc[5, "gained_acceptor"] == 5079
    assert not by_id.loc[5, "gained_annotated"]
    assert (by_id["shift_nt"] == 20).all()


def test_the_gained_site_is_on_the_named_side_of_the_lost_one(tmp_path, gtf):
    """Upstream means into the intron: lower coordinate on plus, higher on minus."""
    events, _ = run(tmp_path, gtf, {"K700E_vs_intergenic": plus_events(),
                                    "G915R_vs_intergenic": minus_events()})
    for row in events.itertuples():
        genomic_upstream = (row.gained_acceptor < row.lost_acceptor
                            if row.strand == "+"
                            else row.gained_acceptor > row.lost_acceptor)
        assert genomic_upstream == (row.direction == "upstream"), row


def test_the_summary_counts_match_the_events(tmp_path, gtf):
    events, summary = run(tmp_path, gtf, {"K700E_vs_intergenic": plus_events()})
    row = summary.set_index("contrast").loc["K700E_vs_intergenic"]
    assert list(summary.columns) == ad.SUMMARY_COLUMNS
    assert row["called"] == 3
    assert row["upstream"] == 1 and row["downstream"] == 2
    assert row["window_upstream"] == 1 and row["window_downstream"] == 2
    assert row["window_upstream_novel"] == 1
    # Of the two downstream gains, one lands on the annotated acceptor.
    assert row["window_downstream_novel"] == 1
    assert row["lost_annotated_fraction"] == pytest.approx(2 / 3)


def test_shifts_outside_the_window_are_kept_but_flagged(tmp_path, gtf):
    rows = [a3ss_row(9, "+", 1899, 2100, 1999, 2100, 0.4)]
    events, summary = run(tmp_path, gtf, {"K700E_vs_intergenic": rows})
    assert events.loc[0, "shift_nt"] == 100
    assert not events.loc[0, "in_window"]
    assert summary.loc[0, "upstream"] == 1
    assert summary.loc[0, "window_upstream"] == 0


def test_a_drifted_coordinate_convention_is_refused(tmp_path, gtf):
    """Lost acceptors that hit the annotation one base off, and never at zero,
    put the mode at +1, which is a convention error rather than novelty."""
    rows = [a3ss_row(1, "+", 1979, 2100, 1998, 2100, 0.4),
            a3ss_row(2, "+", 1979, 2100, 1998, 2100, 0.4),
            a3ss_row(3, "+", 1979, 2100, 1998, 2100, 0.4)]
    with pytest.raises(SystemExit, match="not 0"):
        run(tmp_path, gtf, {"K700E_vs_intergenic": rows})


def test_novel_lost_acceptors_do_not_trip_the_guard(tmp_path, gtf):
    """Half the lost acceptors being novel is what --novelSS gives; the guard
    reads the shape of the offset profile, not the rate."""
    rows = plus_events() + [
        a3ss_row(11, "+", 1479, 2100, 1499, 2100, 0.4),
        a3ss_row(12, "+", 1479, 2100, 1499, 2100, 0.4),
        a3ss_row(13, "+", 1479, 2100, 1499, 2100, 0.4)]
    events, summary = run(tmp_path, gtf, {"K700E_vs_intergenic": rows})
    assert summary.loc[0, "lost_annotated_fraction"] == pytest.approx(2 / 6)


def test_a_contrast_with_no_call_does_not_break_the_others(tmp_path, gtf):
    """The control contrast calls nothing at these thresholds, and an empty
    frame in the concat used to upcast every flag column to object."""
    silent = [a3ss_row(7, "+", 1979, 2100, 1999, 2100, 0.4)]
    silent[0][COLUMNS.index("PValue")] = "0.9"
    events, summary = run(tmp_path, gtf, {"K700E_vs_intergenic": plus_events(),
                                          "chr10_vs_chr6a": silent})
    assert events["in_window"].dtype == bool
    assert set(events["contrast"]) == {"K700E_vs_intergenic"}
    assert "chr10_vs_chr6a" not in set(summary["contrast"])


def test_a_non_a3ss_table_is_refused(tmp_path, gtf):
    path = tmp_path / "all_reads" / "K700E_vs_intergenic"
    path.mkdir(parents=True)
    se = path / "SE.MATS.JC.txt"
    pd.DataFrame(plus_events(), columns=COLUMNS).to_csv(se, sep="\t", index=False)
    with pytest.raises(SystemExit, match="not an A3SS table"):
        ad.main(["--mats", str(se), "--gtf", str(gtf),
                 "--events-output", str(tmp_path / "e.tsv"),
                 "--summary-output", str(tmp_path / "s.tsv"),
                 "--fdr", "0.05", "--min-delta-psi", "0.1"])
