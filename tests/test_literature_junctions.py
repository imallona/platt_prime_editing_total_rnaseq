"""Tests for tophat_junctions.py and liftover_pairs.py.

The junction arithmetic is where a TopHat file is easy to misread: the outer
coordinates include the anchor blocks and the intron is inside them. The
liftover checks are the ones that decide whether a pair keeps its meaning in the
new build.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import liftover_pairs as lp  # noqa: E402
import tophat_junctions as tj  # noqa: E402


def bed_line(chrom, start, end, reads, strand, left, right):
    offset = end - start - right
    return "\t".join([
        chrom, str(start), str(end), "JUNC1", str(reads), strand,
        str(start), str(end), "255,0,0", "2", f"{left},{right}",
        f"0,{offset}"]) + "\n"


def test_the_intron_is_inside_the_anchor_blocks(tmp_path):
    path = tmp_path / "s.junctions.bed"
    # The row from the real file: 14753 to 14954 with anchors 76 and 25 is an
    # intron of 14829 to 14929.
    path.write_text('track name=junctions\n'
                    + bed_line("chr1", 14753, 14954, 7, "-", 76, 25))
    assert list(tj.read_junctions(path)) == [("chr1", 14829, 14929, 7, "-")]


def test_splice_sites_follow_the_strand():
    # Plus strand: donor at the low coordinate, acceptor the first exonic base.
    assert tj.splice_sites("chr1", 100, 200, "+") == (100, 200)
    # Minus strand: the transcript reads the other way.
    assert tj.splice_sites("chr1", 100, 200, "-") == (199, 99)


def write_sample(directory, name, rows):
    path = directory / f"{name}.junctions.bed"
    path.write_text("track name=junctions\n" + "".join(rows))
    return path


def plus_strand_counts(tmp_path):
    """One donor with a major acceptor, a minor one 20 nt away, and a far one."""
    rows = [
        bed_line("chr1", 900, 2200, 100, "+", 50, 50),   # acceptor 2150
        bed_line("chr1", 900, 2180, 30, "+", 50, 50),    # acceptor 2130, 20 nt
        bed_line("chr1", 900, 3150, 5, "+", 50, 50),     # 1000 nt away
    ]
    return tj.collect([write_sample(tmp_path, "S1", rows)],
                      tj.sample_from_filename)


def test_pairs_pick_the_deepest_acceptor_as_major(tmp_path):
    found = list(tj.pairs(plus_strand_counts(tmp_path), 10, 30))
    assert len(found) == 1
    pair = found[0]
    assert pair["acceptor_major"] == 2150
    assert pair["acceptor_minor"] == 2130
    assert pair["shift_nt"] == 20
    assert pair["minor_upstream"] is True


def test_pairs_drop_shifts_outside_the_window(tmp_path):
    assert list(tj.pairs(plus_strand_counts(tmp_path), 100, 200)) == []


def minus_strand_pair(tmp_path, minor_start):
    """Two junctions sharing a minus strand donor, from intron start to acceptor.

    The anchors are 50 either side, so 1000 to 2000 is an intron of 1050 to
    1950: donor 1949, acceptor 1049.
    """
    rows = [bed_line("chr2", 1000, 2000, 100, "-", 50, 50),
            bed_line("chr2", minor_start, 2000, 30, "-", 50, 50)]
    counts = tj.collect([write_sample(tmp_path, "S1", rows)],
                        tj.sample_from_filename)
    return next(iter(tj.pairs(counts, 10, 30)))


def test_minor_upstream_flips_with_the_strand(tmp_path):
    # Upstream means into the intron, which on the minus strand is the higher
    # coordinate. 1020 starts the intron later, so its acceptor is at 1069.
    upstream = minus_strand_pair(tmp_path, 1020)
    assert (upstream["acceptor_major"], upstream["acceptor_minor"]) == (1049, 1069)
    assert upstream["minor_upstream"] is True

    downstream = minus_strand_pair(tmp_path, 980)
    assert (downstream["acceptor_major"], downstream["acceptor_minor"]) == (1049, 1029)
    assert downstream["minor_upstream"] is False


def test_usage_counts_an_absent_acceptor_as_zero(tmp_path):
    rows_one = [bed_line("chr1", 900, 2200, 100, "+", 50, 50),
                bed_line("chr1", 900, 2180, 30, "+", 50, 50)]
    rows_two = [bed_line("chr1", 900, 2200, 80, "+", 50, 50)]
    counts = tj.collect(
        [write_sample(tmp_path, "S1", rows_one),
         write_sample(tmp_path, "S2", rows_two)],
        tj.sample_from_filename)
    pair = next(iter(tj.pairs(counts, 10, 30)))
    usage = {row["sample"]: row for row in tj.usage(pair, counts)}
    assert usage["S1"]["reads_minor"] == 30
    assert usage["S1"]["psi_minor"] == pytest.approx(30 / 130)
    # S2 has no read on the cryptic acceptor, which is the observation.
    assert usage["S2"]["reads_minor"] == 0
    assert usage["S2"]["psi_minor"] == 0


def test_sites_bed_writes_one_base_features(tmp_path):
    pairs = list(tj.pairs(plus_strand_counts(tmp_path), 10, 30))
    sites = list(tj.sites_bed(pairs))
    assert len(sites) == 3
    assert {name.rsplit("|", 1)[1] for _, _, _, name, _, _ in sites} == set(lp.ROLES)
    assert all(end - start == 1 for _, start, end, _, _, _ in sites)


HG19 = {
    "pair_id": "p1", "chrom": "chr1", "strand": "+", "donor": 100,
    "acceptor_major": 1000, "acceptor_minor": 980, "shift_nt": 20,
    "minor_upstream": "True",
}


def lifted(donor=("chr1", 5100, "+"), major=("chr1", 6000, "+"),
           minor=("chr1", 5980, "+")):
    return {"p1|donor": donor, "p1|acceptor_major": major,
            "p1|acceptor_minor": minor}


def test_a_consistent_pair_is_kept():
    row, reason = lp.check(dict(HG19), lifted())
    assert reason == lp.KEPT
    assert (row["donor"], row["acceptor_major"], row["acceptor_minor"]) \
        == (5100, 6000, 5980)


def test_a_site_that_did_not_lift_drops_the_pair():
    sites = lifted()
    del sites["p1|acceptor_minor"]
    assert lp.check(dict(HG19), sites)[1] == lp.UNMAPPED


def test_sites_on_different_contigs_drop_the_pair():
    assert lp.check(dict(HG19),
                    lifted(minor=("chr7", 5980, "+")))[1] == lp.SPLIT_CONTIG


def test_a_strand_flip_drops_the_pair():
    assert lp.check(dict(HG19),
                    lifted(minor=("chr1", 5980, "-")))[1] == lp.STRAND_FLIP


def test_changed_acceptor_spacing_drops_the_pair():
    """The signature is 10 to 30 nt, so a few bases of relative drift matter."""
    assert lp.check(dict(HG19),
                    lifted(minor=("chr1", 5975, "+")))[1] == lp.SHIFT_CHANGED


def test_a_changed_intron_length_drops_the_pair():
    """Both acceptors can keep their spacing while the donor moves under them."""
    assert lp.check(dict(HG19),
                    lifted(donor=("chr1", 5200, "+")))[1] == lp.INTRON_CHANGED


def write_pair_file(tmp_path, pair):
    path = tmp_path / "pairs.tsv"
    columns = list(pair)
    path.write_text("\t".join(columns) + "\n"
                    + "\t".join(str(pair[c]) for c in columns) + "\n")
    return path


def write_lifted_file(tmp_path, sites):
    path = tmp_path / "lifted.bed"
    path.write_text("".join(
        f"{chrom}\t{start}\t{start + 1}\t{name}\t0\t{strand}\n"
        for name, (chrom, start, strand) in sites.items()))
    return path


def test_main_refuses_when_most_pairs_are_lost(tmp_path):
    pairs = write_pair_file(tmp_path, HG19)
    empty = tmp_path / "lifted.bed"
    empty.write_text("")
    with pytest.raises(SystemExit) as raised:
        lp.main(["--pairs", str(pairs), "--lifted", str(empty),
                 "--output", str(tmp_path / "out.tsv"),
                 "--report", str(tmp_path / "report.tsv")])
    assert "wrong chain file" in str(raised.value)


def test_main_writes_the_reasons(tmp_path):
    pairs = write_pair_file(tmp_path, HG19)
    sites = write_lifted_file(tmp_path, lifted())
    report = tmp_path / "report.tsv"
    lp.main(["--pairs", str(pairs), "--lifted", str(sites),
             "--output", str(tmp_path / "out.tsv"), "--report", str(report)])
    assert lp.KEPT in report.read_text()


def test_preserved_intron_lengths_already_fix_the_acceptor_order():
    """Why there is no separate check that the minor acceptor stays upstream.

    Swapping the two acceptors moves each one's offset from the donor, so the
    intron length check rejects it first. A pair that clears both intron checks
    cannot have changed order.
    """
    row, reason = lp.check(dict(HG19),
                           lifted(major=("chr1", 5980, "+"),
                                  minor=("chr1", 6000, "+")))
    assert row is None
    assert reason == lp.INTRON_CHANGED
