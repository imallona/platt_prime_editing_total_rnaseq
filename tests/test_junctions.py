"""Tests for the junction filter and the cryptic acceptor detection.

The direction of the acceptor shift is the thing worth testing. Getting the
sign backwards on the minus strand would report intron lengthening as the SF3B1
signature, which looks like a result rather than a bug.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import filter_junctions as fj
import junction_stats as js


def sj_line(chrom, start, end, strand, motif=1, annotated=0, unique=5,
            multi=0, overhang=20):
    return "\t".join(str(f) for f in
                     (chrom, start, end, strand, motif, annotated, unique,
                      multi, overhang)) + "\n"


@pytest.fixture
def gtf(tmp_path):
    """A two exon gene on each strand, so both intron orientations are covered.

    Plus strand gene: exons 1000-1100 and 2000-2100, so the intron is 1101-1999
    with donor 1101 and acceptor 1999.

    Minus strand gene: exons 5000-5100 and 6000-6100, so the intron is 5101-5999
    with donor 5999 and acceptor 5101.
    """
    path = tmp_path / "test.gtf"
    lines = []
    for chrom, strand, gene, blocks in (
        ("chr1", "+", "PLUSGENE", [(1000, 1100), (2000, 2100)]),
        ("chr1", "-", "MINUSGENE", [(5000, 5100), (6000, 6100)]),
    ):
        for start, end in blocks:
            attributes = (f'gene_id "{gene}"; transcript_id "{gene}_T1"; '
                          f'gene_name "{gene}";')
            lines.append("\t".join([chrom, "test", "exon", str(start), str(end),
                                    ".", strand, ".", attributes]))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_annotated_introns_assign_donor_by_strand(gtf):
    donors, introns, _ = js.annotated_introns(gtf)
    assert ("chr1", 1101, 1999, "+") in introns
    assert ("chr1", 5101, 5999, "-") in introns
    # Plus strand donor is the first intron base, minus strand the last.
    assert donors[("chr1", "+", 1101)] == {1999}
    assert donors[("chr1", "-", 5999)] == {5101}


def test_upstream_acceptor_on_plus_strand_is_negative(gtf):
    """Acceptor moved toward the donor shortens the intron, so shift is negative."""
    donors, _, _ = js.annotated_introns(gtf)
    junction = {"chrom": "chr1", "start": 1101, "end": 1979, "strand": "+"}
    shift, canonical, _ = js.acceptor_shift(junction, donors)
    assert canonical == 1999
    assert shift == -20


def test_upstream_acceptor_on_minus_strand_is_also_negative(gtf):
    """On the minus strand, toward the donor means a higher coordinate."""
    donors, _, _ = js.annotated_introns(gtf)
    junction = {"chrom": "chr1", "start": 5121, "end": 5999, "strand": "-"}
    shift, canonical, _ = js.acceptor_shift(junction, donors)
    assert canonical == 5101
    assert shift == -20


def test_downstream_acceptor_is_positive(gtf):
    donors, _, _ = js.annotated_introns(gtf)
    plus = js.acceptor_shift(
        {"chrom": "chr1", "start": 1101, "end": 2019, "strand": "+"}, donors)
    minus = js.acceptor_shift(
        {"chrom": "chr1", "start": 5081, "end": 5999, "strand": "-"}, donors)
    assert plus[0] == 20
    assert minus[0] == 20


def test_no_shared_donor_gives_no_shift(gtf):
    donors, _, _ = js.annotated_introns(gtf)
    assert js.acceptor_shift(
        {"chrom": "chr1", "start": 3000, "end": 4000, "strand": "+"}, donors) is None


def test_annotated_acceptor_is_not_a_shift(gtf):
    donors, _, _ = js.annotated_introns(gtf)
    assert js.acceptor_shift(
        {"chrom": "chr1", "start": 1101, "end": 1999, "strand": "+"}, donors) is None


def test_summary_counts_only_the_upstream_window(gtf, tmp_path):
    donors, introns, _ = js.annotated_introns(gtf)
    rows = [
        # 20 nt upstream: inside the window, counted.
        {"chrom": "chr1", "start": 1101, "end": 1979, "strand": "+", "motif": 1,
         "annotated": 0, "unique": 10, "multi": 0, "overhang": 15},
        # 20 nt downstream: an alternative acceptor, but the wrong direction.
        {"chrom": "chr1", "start": 1101, "end": 2019, "strand": "+", "motif": 1,
         "annotated": 0, "unique": 10, "multi": 0, "overhang": 15},
        # Below the read threshold.
        {"chrom": "chr1", "start": 5121, "end": 5999, "strand": "-", "motif": 1,
         "annotated": 0, "unique": 1, "multi": 0, "overhang": 15},
    ]
    summary = js.summarise("s1", "POOL-1", rows, donors, introns, min_reads=3,
                           shift_window=(5, 50))
    assert summary["n_alternative_acceptor"] == 2
    assert summary["n_cryptic_upstream_acceptor"] == 1
    assert summary["n_novel"] == 3
    assert summary["n_novel_expressed"] == 2


def test_short_overhang_is_counted(gtf):
    donors, introns, _ = js.annotated_introns(gtf)
    rows = [
        {"chrom": "chr1", "start": 1101, "end": 1979, "strand": "+", "motif": 1,
         "annotated": 0, "unique": 10, "multi": 0, "overhang": 8},
        {"chrom": "chr1", "start": 1101, "end": 1959, "strand": "+", "motif": 1,
         "annotated": 0, "unique": 10, "multi": 0, "overhang": 30},
    ]
    summary = js.summarise("s1", "POOL-1", rows, donors, introns, 3, (5, 50))
    assert summary["n_short_overhang"] == 1
    assert summary["n_novel_short_overhang"] == 1


def write_sj(path, lines):
    path.write_text("".join(lines))
    return str(path)


def test_pooled_filter_needs_more_than_one_library(tmp_path):
    """A junction seen in one library only is dropped as a singleton."""
    a = write_sj(tmp_path / "a.tab", [sj_line("chr1", 100, 200, 1, unique=10)])
    b = write_sj(tmp_path / "b.tab", [sj_line("chr1", 300, 400, 1, unique=10)])
    pooled, _ = fj.pool([a, b], drop_chrm=True, drop_noncanonical=True)
    assert all(entry["n_samples"] == 1 for entry in pooled.values())


def test_pooled_filter_sums_reads_across_libraries(tmp_path):
    line = sj_line("chr1", 100, 200, 1, unique=2)
    a = write_sj(tmp_path / "a.tab", [line])
    b = write_sj(tmp_path / "b.tab", [line])
    pooled, _ = fj.pool([a, b], drop_chrm=True, drop_noncanonical=True)
    entry = pooled[("chr1", 100, 200, "1")]
    assert entry["unique"] == 4
    assert entry["n_samples"] == 2


def test_pooled_filter_drops_chrm_and_noncanonical(tmp_path):
    path = write_sj(tmp_path / "a.tab", [
        sj_line("chrM", 100, 200, 1),
        sj_line("chr1", 100, 200, 1, motif=0),
        sj_line("chr1", 500, 600, 1, motif=1),
    ])
    pooled, _ = fj.pool([path], drop_chrm=True, drop_noncanonical=True)
    assert list(pooled) == [("chr1", 500, 600, "1")]


def test_strand_symbols():
    assert fj.STRAND_SYMBOL == {"0": ".", "1": "+", "2": "-"}


def test_pools_of_one_library_are_summed_before_the_read_threshold():
    """Keyed by sample alone, the second pool replaced the first and vanished."""
    def junction(unique):
        return {"chrom": "chr1", "start": 100, "end": 200, "strand": "+",
                "motif": 1, "annotated": 0, "unique": unique, "multi": 0,
                "overhang": 10}

    merged = js.merge_pools([[junction(2)], [junction(2)]])
    assert len(merged) == 1
    assert merged[0]["unique"] == 4


def test_merge_pools_keeps_distinct_junctions_apart():
    a = {"chrom": "chr1", "start": 100, "end": 200, "strand": "+", "motif": 1,
         "annotated": 0, "unique": 3, "multi": 0, "overhang": 10}
    b = dict(a, start=300, end=400)
    merged = js.merge_pools([[a], [b]])
    assert len(merged) == 2
    assert sorted(r["start"] for r in merged) == [100, 300]


def test_summary_names_the_pool():
    """Without it two rows of a topped up library are indistinguishable."""
    summary = js.summarise("s1", "POOL-1532", [], {}, set(), 3, (5, 50))
    assert summary["sample_id"] == "s1"
    assert summary["pool"] == "POOL-1532"


def library_rows(*junctions):
    """One library holding these junctions, each with 10 unique reads."""
    rows = []
    for chrom, start, end, strand in junctions:
        rows.append({"chrom": chrom, "start": start, "end": end,
                     "strand": strand, "motif": 1, "annotated": 0,
                     "unique": 10, "multi": 0, "overhang": 15})
    return {"s1": rows}


def test_competing_keeps_both_directions_with_the_sign(gtf):
    """The major acceptor 1999 has one competitor 20 nt into the intron and one
    20 nt into the exon; both are kept and the sign tells them apart."""
    rows = library_rows(("chr1", 1101, 1999, "+"), ("chr1", 1101, 1979, "+"),
                        ("chr1", 1101, 2019, "+"))
    rows["s1"][0]["unique"] = 100
    table = js.competing_acceptors(rows, min_reads=3, shift_window=(5, 50))
    by_minor = table.set_index("acceptor_minor")
    assert by_minor.loc[1979, "offset_nt"] == -20
    assert by_minor.loc[1979, "direction"] == "upstream"
    assert by_minor.loc[2019, "offset_nt"] == 20
    assert by_minor.loc[2019, "direction"] == "downstream"


def test_competing_direction_follows_transcript_order_on_the_minus_strand(gtf):
    """The exon is 5000-5100 and the intron 5101-5999. An acceptor at 5121 is
    inside the intron, upstream in transcript order; 5081 is inside the exon,
    downstream. Genomic order is the reverse, which is the case to get right."""
    rows = library_rows(("chr1", 5101, 5999, "-"), ("chr1", 5121, 5999, "-"),
                        ("chr1", 5081, 5999, "-"))
    rows["s1"][0]["unique"] = 100
    table = js.competing_acceptors(rows, min_reads=3, shift_window=(5, 50))
    by_minor = table.set_index("acceptor_minor")
    assert by_minor.loc[5121, "direction"] == "upstream"
    assert by_minor.loc[5121, "offset_nt"] == -20
    assert by_minor.loc[5081, "direction"] == "downstream"
    assert by_minor.loc[5081, "offset_nt"] == 20


def test_competing_window_applies_to_both_directions(gtf):
    rows = library_rows(("chr1", 1101, 1999, "+"), ("chr1", 1101, 1996, "+"),
                        ("chr1", 1101, 2002, "+"), ("chr1", 1101, 2099, "+"))
    rows["s1"][0]["unique"] = 100
    table = js.competing_acceptors(rows, min_reads=3, shift_window=(5, 50))
    assert table.empty
