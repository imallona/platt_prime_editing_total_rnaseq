"""Tests for the bedGraph binning awk.

Checked against an independent implementation rather than against fixed numbers,
because the failure that matters is a subtly wrong mean, not a crash. Intervals
crossing a bin boundary and the clipped last bin of a chromosome are the two
cases that get them wrong. The tolerance matches the awk output format of six
significant digits.
"""

import random
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "bin_bedgraph.awk"


def run_awk(tmp_path, sizes, intervals, width):
    sizes_file = tmp_path / "chrom.sizes"
    sizes_file.write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
    bedgraph = tmp_path / "in.bg"
    bedgraph.write_text("".join(f"{c}\t{s}\t{e}\t{v}\n" for c, s, e, v in intervals))
    out = subprocess.run(
        ["awk", "-v", f"width={width}", "-f", str(SCRIPT),
         str(sizes_file), str(bedgraph)],
        capture_output=True, text=True, check=True,
    ).stdout
    return [line.split("\t") for line in out.splitlines()]


def reference(sizes, intervals, width):
    """Per base coverage, then the mean over each bin, done the slow obvious way.

    Adjacent bins printing the same value are merged, as the awk does.
    """
    per_base = {c: [0.0] * n for c, n in sizes.items()}
    for chrom, start, end, value in intervals:
        for position in range(start, end):
            per_base[chrom][position] = value

    expected = []
    for chrom, length in sizes.items():
        for lo in range(0, length, width):
            hi = min(lo + width, length)
            total = sum(per_base[chrom][lo:hi])
            if total <= 0:
                continue
            value = float(f"{total / (hi - lo):.6g}")
            if expected and expected[-1][0] == chrom and expected[-1][2] == lo \
                    and expected[-1][3] == value:
                expected[-1] = (chrom, expected[-1][1], hi, value)
            else:
                expected.append((chrom, lo, hi, value))
    return expected


def compare(observed, expected):
    assert len(observed) == len(expected)
    for got, want in zip(observed, expected, strict=True):
        assert got[0] == want[0]
        assert int(got[1]) == want[1]
        assert int(got[2]) == want[2]
        assert float(got[3]) == pytest.approx(want[3], rel=1e-5)


def test_interval_inside_one_bin(tmp_path):
    sizes = {"chr1": 100}
    intervals = [("chr1", 10, 20, 2.0)]
    compare(run_awk(tmp_path, sizes, intervals, 10),
            reference(sizes, intervals, 10))


def test_interval_crossing_a_bin_boundary(tmp_path):
    sizes = {"chr1": 100}
    intervals = [("chr1", 5, 25, 4.0)]
    compare(run_awk(tmp_path, sizes, intervals, 10),
            reference(sizes, intervals, 10))


def test_last_bin_is_clipped_to_the_chromosome(tmp_path):
    """A bin past the chromosome end makes bedGraphToBigWig reject the file."""
    sizes = {"chr1": 95}
    intervals = [("chr1", 90, 95, 3.0)]
    observed = run_awk(tmp_path, sizes, intervals, 10)
    assert int(observed[-1][2]) == 95
    compare(observed, reference(sizes, intervals, 10))


def test_equal_adjacent_bins_merge_into_one_row(tmp_path):
    """Without merging, binning can emit more rows than the input had."""
    sizes = {"chr1": 100}
    intervals = [("chr1", 0, 60, 3.0)]
    observed = run_awk(tmp_path, sizes, intervals, 10)
    assert len(observed) == 1
    assert int(observed[0][1]) == 0
    assert int(observed[0][2]) == 60
    compare(observed, reference(sizes, intervals, 10))


def test_several_chromosomes(tmp_path):
    sizes = {"chr1": 60, "chr2": 45}
    intervals = [("chr1", 0, 15, 1.0), ("chr1", 30, 31, 5.0),
                 ("chr2", 8, 42, 2.5)]
    compare(run_awk(tmp_path, sizes, intervals, 10),
            reference(sizes, intervals, 10))


def test_random_sorted_input_matches_the_reference(tmp_path):
    random.seed(0)
    sizes = {"chr1": 500, "chr2": 313}
    intervals = []
    for chrom, length in sizes.items():
        position = 0
        while position < length:
            gap = random.randint(0, 4)
            span = random.randint(1, 12)
            start = position + gap
            end = min(start + span, length)
            if start >= length:
                break
            intervals.append((chrom, start, end, round(random.uniform(0.001, 9), 5)))
            position = end
    compare(run_awk(tmp_path, sizes, intervals, 10),
            reference(sizes, intervals, 10))
