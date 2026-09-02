"""Tests for tang_isoform_acceptors.py.

The acceptor of an intron is the block start on the plus strand and the block
end on the minus one, and a file read with that backwards yields coordinates
that are all valid and all wrong. The other trap is the denominator: usage is a
share of the gene, so every isoform of a gene counts towards it, including the
single exon ones that contribute no acceptor.
"""

import io
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import tang_isoform_acceptors as tia  # noqa: E402


def psl(name, chrom, strand, sizes, starts, productivity="PRO",
        expression=(1,) * 9):
    """One extended PSL line, with only the columns this script reads filled."""
    fields = [""] * 33
    fields[tia.STRAND] = strand
    fields[tia.NAME] = name
    fields[tia.CHROM] = chrom
    fields[tia.BLOCK_SIZES] = ",".join(str(size) for size in sizes) + ","
    fields[tia.BLOCK_STARTS] = ",".join(str(start) for start in starts) + ","
    fields[tia.PRODUCTIVITY] = productivity
    fields[tia.EXPRESSION] = [str(value) for value in expression]
    return "\t".join(fields)


def tally(lines):
    return tia.tally(io.StringIO("\n".join(lines) + "\n"))


def test_the_plus_strand_acceptor_is_the_block_start():
    assert tia.acceptors_of("+", [10, 10, 10], [100, 300, 500]) == [300, 500]


def test_the_minus_strand_acceptor_is_the_block_end():
    """The transcript reads right to left, so the intron ends at the block end."""
    assert tia.acceptors_of("-", [10, 10, 10], [100, 300, 500]) == [110, 310]


def test_a_single_exon_isoform_contributes_no_acceptor():
    per_acceptor, per_gene = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [100], [500]),
    ])
    assert per_acceptor == {}
    assert per_gene["ENSG1"] == pytest.approx([1.0, 1.0, 1.0])


def test_a_single_exon_isoform_still_counts_in_its_gene():
    """Otherwise a gene's usage shares would sum to one whatever it expresses."""
    per_acceptor, per_gene = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [10, 10], [100, 300]),
        psl("read2_ENSG1_PRO", "chr1", "+", [100], [500]),
    ])
    rows = list(tia.rows(per_acceptor, per_gene))
    assert len(rows) == 1
    assert rows[0]["acceptor"] == 300
    assert rows[0]["usage_wt"] == pytest.approx(0.5)


def test_isoforms_sharing_an_acceptor_are_summed():
    per_acceptor, per_gene = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [10, 10], [100, 300]),
        psl("read2_ENSG1_PTC", "chr1", "+", [20, 10], [90, 300],
            productivity="PTC"),
    ])
    row = next(iter(tia.rows(per_acceptor, per_gene)))
    assert row["isoforms"] == 2
    assert row["unproductive_isoforms"] == 1
    assert row["usage_wt"] == pytest.approx(1.0)


def test_the_same_base_on_each_strand_stays_two_acceptors():
    per_acceptor, _ = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [10, 10], [100, 300]),
        psl("read2_ENSG2_PRO", "chr1", "-", [10, 10], [300, 500]),
    ])
    assert {key[1] for key in per_acceptor} == {"+", "-"}
    assert {key[2] for key in per_acceptor} == {300, 310}


def test_the_usage_change_is_k700e_minus_wt():
    per_acceptor, per_gene = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [10, 10], [100, 300],
            expression=(1, 1, 1, 3, 3, 3, 0, 0, 0)),
        psl("read2_ENSG1_PRO", "chr1", "+", [100], [500],
            expression=(3, 3, 3, 1, 1, 1, 0, 0, 0)),
    ])
    row = next(iter(tia.rows(per_acceptor, per_gene)))
    assert row["usage_wt"] == pytest.approx(0.25)
    assert row["usage_k700e"] == pytest.approx(0.75)
    assert row["delta_usage"] == pytest.approx(0.5)


def test_a_gene_with_no_expression_gives_a_usage_of_zero():
    per_acceptor, per_gene = tally([
        psl("read1_ENSG1_PRO", "chr1", "+", [10, 10], [100, 300],
            expression=(0,) * 9),
    ])
    row = next(iter(tia.rows(per_acceptor, per_gene)))
    assert row["usage_wt"] == 0.0
    assert row["delta_usage"] == 0.0
