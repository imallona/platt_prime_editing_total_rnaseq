"""Tests for tang_splice_events.py.

The strand is the part with no margin for error. The shared coordinate is
written first in both intervals of a competing pair, which is the donor of an
alternative 3 prime event and the acceptor of an alternative 5 prime one, so the
two event types read the strand from opposite sides. Getting that backwards
gives coordinates that look right and join to nothing.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import tang_splice_events as tse  # noqa: E402
from test_tang_supplement import build_workbook  # noqa: E402

HEADER = ["Event type", "Event coordinates", "WT 1 PSI", "WT 2 PSI",
          "WT 3 PSI", "K700E 1 PSI", "K700E 2 PSI", "K700E 3 PSI",
          "Delta PSI", "p-value", "corrected p-value"]

# chr2 SEPTIN2 is on the plus strand, chr6 on the minus, chr7 on the plus.
ROWS = [
    ["alternative 3' SS", "chr2:241335212-241335958_chr2:241335212-241335974"],
    ["alternative 3' SS", "chr6:137206962-137206308_chr6:137206962-137206206"],
    ["alternative 5' SS", "chr7:103298567-103297953_chr7:103298567-103297558"],
    ["intron retention", "chr19:14411172-14411505"],
]

VALUES = ["1.0", "2.0", "3.0", "4.0", "5.0", "6.0", "18.7", "1E-4", "2E-3"]

STRINGS = HEADER + [cell for row in ROWS for cell in row] + VALUES
IDX = {value: index for index, value in enumerate(STRINGS)}


def workbook(tmp_path):
    """One sheet named Fig3a, which is where build_workbook puts sheet 1."""
    body = [[IDX[row[0]], IDX[row[1]]] + [IDX[v] for v in VALUES]
            for row in ROWS]
    return build_workbook(tmp_path / "s3.xlsx", STRINGS,
                          [[IDX[column] for column in HEADER]] + body, [])


def events(tmp_path):
    return list(tse.event_rows(workbook(tmp_path), "Fig3a"))


def test_every_row_is_kept(tmp_path):
    assert len(events(tmp_path)) == len(ROWS)


def test_an_acceptor_event_reads_its_strand_from_the_donor(tmp_path):
    plus, minus = events(tmp_path)[0], events(tmp_path)[1]
    assert (plus["chrom"], plus["strand"]) == ("chr2", "+")
    assert (minus["chrom"], minus["strand"]) == ("chr6", "-")


def test_a_donor_event_reads_its_strand_from_the_other_side(tmp_path):
    """Its shared coordinate is the acceptor, so the same test would invert."""
    event = events(tmp_path)[2]
    assert event["site"] < event["anchor"]
    assert event["strand"] == "+"


def test_the_shift_is_between_the_two_variable_ends(tmp_path):
    assert events(tmp_path)[0]["shift_nt"] == 16
    assert events(tmp_path)[1]["shift_nt"] == 102


def test_a_single_interval_carries_no_strand_and_no_shift(tmp_path):
    retained = events(tmp_path)[3]
    assert retained["strand"] == ""
    assert retained["site_alt"] == ""
    assert retained["shift_nt"] == ""
    assert (retained["anchor"], retained["site"]) == (14411172, 14411505)


def test_the_psi_columns_land_in_order(tmp_path):
    event = events(tmp_path)[0]
    assert event["psi_wt_1"] == "1.0"
    assert event["psi_k700e_3"] == "6.0"
    assert event["delta_psi"] == "18.7"
    assert event["fdr"] == "2E-3"


def test_a_pair_on_two_contigs_is_dropped():
    parsed = tse.intervals("chr1:100-200_chr2:100-300")
    assert tse.competing_sites(parsed, tse.ALT_ACCEPTOR) is None


def test_main_writes_one_row_per_event(tmp_path):
    out = tmp_path / "events.tsv"
    tse.main(["--xlsx", str(workbook(tmp_path)), "--sheet", "Fig3a",
              "--output", str(out)])
    lines = out.read_text().splitlines()
    assert len(lines) == len(ROWS) + 1
    assert lines[0].split("\t") == tse.COLUMNS
