"""The junction level acceptor readout against rMATS A3SS, on coordinates.

The fault this guards against is an off-by-one between two coordinate
conventions: STAR writes intron bases, rMATS writes exon bounds, and a wrong
constant returns an overlap of zero that reads as two methods disagreeing.
The script measures the offset instead of assuming it, so the tests plant a
known offset and check it is recovered.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import acceptor_rmats_overlap as aro  # noqa: E402

COMPETING_COLUMNS = ["chrom", "donor", "strand", "acceptor_major",
                     "acceptor_minor", "offset_nt", "minor_annotated",
                     "sample_id", "reads_major", "reads_minor", "psi_minor"]

SITE_COLUMNS = ["contrast", "chrom", "strand", "acceptor", "role", "shift_nt"]


def write_competing(path, rows):
    """One row per pair and library, the shape junction_stats.py writes."""
    frame = pd.DataFrame(rows)
    for column in COMPETING_COLUMNS:
        if column not in frame:
            frame[column] = 0
    frame[COMPETING_COLUMNS].to_csv(path, sep="\t", index=False)
    return path


def write_sites(path, rows):
    frame = pd.DataFrame(rows)
    for column in SITE_COLUMNS:
        if column not in frame:
            frame[column] = "cryptic" if column == "role" else 0
    frame[SITE_COLUMNS].to_csv(path, sep="\t", index=False)
    return path


def plant(tmp_path, n=40, offset_plus=0, offset_minus=2, shift=15, matched=None):
    """`n` acceptors per strand, of which `matched` also appear as a pair."""
    matched = n if matched is None else matched
    sites, pairs = [], []
    for strand, offset in (("+", offset_plus), ("-", offset_minus)):
        for index in range(n):
            acceptor = 100000 + 1000 * index + (0 if strand == "+" else 500000)
            sites.append({"contrast": "K700E_vs_intergenic", "chrom": "chr1",
                          "strand": strand, "acceptor": acceptor,
                          "role": "cryptic", "shift_nt": shift})
            if index < matched:
                pairs.append({"chrom": "chr1", "donor": acceptor - 500,
                              "strand": strand,
                              "acceptor_major": acceptor + offset + shift,
                              "acceptor_minor": acceptor + offset,
                              "offset_nt": -shift})
    return (write_competing(tmp_path / "competing.tsv", pairs),
            write_sites(tmp_path / "sites.tsv", sites))


def run(tmp_path, **kwargs):
    competing, sites = plant(tmp_path, **kwargs)
    overlap = tmp_path / "overlap.tsv"
    offsets = tmp_path / "offsets.tsv"
    aro.main(["--competing", str(competing), "--sites", str(sites),
              "--overlap-output", str(overlap), "--offset-output", str(offsets)])
    return pd.read_table(overlap), pd.read_table(offsets)


def test_the_planted_offset_is_recovered_per_strand(tmp_path):
    _, offsets = run(tmp_path, offset_plus=0, offset_minus=2)
    best = offsets.loc[offsets.groupby("strand")["matched"].idxmax()]
    assert dict(zip(best["strand"], best["offset"])) == {"+": 0, "-": 2}


def test_a_different_offset_is_recovered_too(tmp_path):
    _, offsets = run(tmp_path, offset_plus=-1, offset_minus=3)
    best = offsets.loc[offsets.groupby("strand")["matched"].idxmax()]
    assert dict(zip(best["strand"], best["offset"])) == {"+": -1, "-": 3}


def test_every_site_matching_gives_a_fraction_of_one(tmp_path):
    overlap, _ = run(tmp_path)
    total = overlap[overlap["contrast"] == "all contrasts"].iloc[0]
    assert total["sites"] == 80
    assert total["matched"] == 80
    assert total["fraction_matched"] == 1.0


def test_the_unmatched_share_is_counted(tmp_path):
    overlap, _ = run(tmp_path, n=40, matched=30)
    total = overlap[overlap["contrast"] == "all contrasts"].iloc[0]
    assert total["matched"] == 60
    assert total["fraction_matched"] == pytest.approx(0.75)


def test_coordinates_that_do_not_line_up_are_refused(tmp_path):
    """No offset in the range matches, so there is no convention to report."""
    competing, sites = plant(tmp_path, offset_plus=50, offset_minus=50)
    with pytest.raises(SystemExit, match="not describing the same coordinates"):
        aro.main(["--competing", str(competing), "--sites", str(sites),
                  "--overlap-output", str(tmp_path / "o.tsv"),
                  "--offset-output", str(tmp_path / "f.tsv")])


def test_only_pairs_inside_the_shift_window_are_read(tmp_path):
    competing = write_competing(tmp_path / "competing.tsv", [
        {"chrom": "chr1", "donor": 1, "strand": "+", "acceptor_major": 1015,
         "acceptor_minor": 1000, "offset_nt": -15},
        {"chrom": "chr1", "donor": 2, "strand": "+", "acceptor_major": 2005,
         "acceptor_minor": 2000, "offset_nt": -5},
        {"chrom": "chr1", "donor": 3, "strand": "+", "acceptor_major": 3040,
         "acceptor_minor": 3000, "offset_nt": -40},
        # Downstream, so not a shifted acceptor of this kind.
        {"chrom": "chr1", "donor": 4, "strand": "+", "acceptor_major": 3985,
         "acceptor_minor": 4000, "offset_nt": 15},
    ])
    kept = aro.competing_pairs(competing, 10, 30)
    assert list(kept["acceptor_minor"]) == [1000]


def test_one_pair_measured_in_many_libraries_is_one_pair(tmp_path):
    competing = write_competing(tmp_path / "competing.tsv", [
        {"chrom": "chr1", "donor": 1, "strand": "+", "acceptor_major": 1015,
         "acceptor_minor": 1000, "offset_nt": -15, "sample_id": name}
        for name in ("d6_A1_r1", "d6_A1_r2", "d6_A1_r3")])
    assert len(aro.competing_pairs(competing, 10, 30)) == 1


def test_a_role_with_no_rows_says_so(tmp_path):
    competing, sites = plant(tmp_path)
    with pytest.raises(SystemExit, match="no canonical acceptor"):
        aro.main(["--competing", str(competing), "--sites", str(sites),
                  "--role", "canonical",
                  "--overlap-output", str(tmp_path / "o.tsv"),
                  "--offset-output", str(tmp_path / "f.tsv")])


def test_the_offset_table_covers_every_candidate(tmp_path):
    _, offsets = run(tmp_path)
    assert list(offsets.columns) == aro.OFFSET_COLUMNS
    assert set(offsets["offset"]) == set(aro.OFFSETS)
    assert (offsets["matched"] <= offsets["sites"]).all()
