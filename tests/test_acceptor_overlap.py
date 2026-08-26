"""Tests for the shared acceptor count and its null.

The count itself is a set intersection and hard to get wrong. The null is not:
a shift that moves every site by the same offset, or one small enough to land
back on the published acceptor, would return a p value that means nothing.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import acceptor_overlap as ao


def frame(chrom_acceptor):
    return pd.DataFrame(chrom_acceptor, columns=["chrom", "acceptor"])


def test_only_the_same_base_on_the_same_contig_counts():
    ours = frame([("chr1", 100), ("chr2", 100), ("chr1", 200)])
    theirs = frame([("chr1", 100), ("chr3", 200)])
    assert ao.matching_acceptors(ours, theirs) == {("chr1", 100)}


def test_offsets_are_signed_and_never_zero():
    offsets = ao.offset_values(5, 8)
    assert set(offsets) == {-8, -7, -6, -5, 5, 6, 7, 8}


def test_the_null_moves_each_site_independently():
    """Every site shifted by one shared offset would preserve the overlap."""
    ours = frame([("chr1", 100), ("chr1", 200), ("chr1", 300)])
    theirs_keys = {("chr1", 100), ("chr1", 200), ("chr1", 300)}
    generator = np.random.default_rng(3)
    counts = {ao.shifted_overlap(ours, theirs_keys, ao.offset_values(100, 100),
                                 generator)
              for _ in range(20)}
    # With one possible magnitude and a random sign per site, an overlap of 3
    # would mean the sites moved together.
    assert max(counts) < 3


def test_a_perfect_overlap_is_significant():
    ours = frame([("chr1", 1000 * i) for i in range(1, 30)])
    result = ao.overlap_test(ours, ours, draws=200, seed=1, min_shift=200,
                             max_shift=20000)
    assert result["observed"] == 29
    assert result["null_mean"] < 1
    assert result["p_empirical"] < 0.01


def test_no_overlap_is_not_significant():
    ours = frame([("chr1", 1000 * i) for i in range(1, 30)])
    theirs = frame([("chr9", 7 * i) for i in range(1, 30)])
    result = ao.overlap_test(ours, theirs, draws=100, seed=1, min_shift=200,
                             max_shift=20000)
    assert result["observed"] == 0
    assert result["p_empirical"] == pytest.approx(1.0)


def test_the_p_value_is_never_zero():
    ours = frame([("chr1", 1000 * i) for i in range(1, 50)])
    result = ao.overlap_test(ours, ours, draws=50, seed=2, min_shift=200,
                             max_shift=20000)
    assert result["p_empirical"] > 0
    assert result["p_empirical"] == pytest.approx(1 / 51)


def test_our_acceptors_are_the_cryptic_ones_per_condition():
    sites = pd.DataFrame({
        "contrast": ["K700E_vs_intergenic", "K700E_vs_intergenic",
                     "K700E_vs_intergenic"],
        "role": ["cryptic", "canonical", "background_cryptic"],
        "chrom": ["chr1", "chr1", "chr1"],
        "acceptor": [100, 200, 300],
    })
    ours = ao.our_acceptors(sites)
    assert len(ours) == 1
    assert ours.iloc[0]["condition_id"] == "K700E"
    assert ours.iloc[0]["acceptor"] == 100


def test_only_the_upstream_uveal_acceptor_is_taken():
    pairs = pd.DataFrame({
        "chrom": ["chr1", "chr2"],
        "acceptor_minor": [100, 200],
        "minor_upstream": ["True", "False"],
    })
    kept = ao.uveal_acceptors(pairs)
    assert list(kept["acceptor"]) == [100]


def test_the_cll_alternative_acceptor_is_taken():
    events = pd.DataFrame({
        "chrom": ["chr19"],
        "acceptor_canonical": [11447692],
        "acceptor_alternative": [11447722],
    })
    assert list(ao.cll_acceptors(events)["acceptor"]) == [11447722]


def test_main_writes_one_row_per_cohort(tmp_path):
    sites = tmp_path / "sites.tsv"
    pd.DataFrame({
        "contrast": ["K700E_vs_intergenic"] * 2,
        "role": ["cryptic"] * 2,
        "chrom": ["chr19", "chr14"],
        "acceptor": [11447722, 73893796],
    }).to_csv(sites, sep="\t", index=False)

    pairs = tmp_path / "pairs.tsv"
    pd.DataFrame({"chrom": ["chr19"], "acceptor_minor": [11447722],
                  "minor_upstream": ["True"]}).to_csv(pairs, sep="\t",
                                                      index=False)
    events = tmp_path / "events.tsv"
    pd.DataFrame({"chrom": ["chr14"], "acceptor_alternative": [73893796]}) \
        .to_csv(events, sep="\t", index=False)

    out = tmp_path / "overlap.tsv"
    ao.main(["--sites", str(sites), "--uveal-pairs", str(pairs),
             "--cll-events", str(events), "--output", str(out), "--draws", "20"])
    table = pd.read_table(out)
    assert list(table["cohort"]) == ["uveal melanoma", "CLL"]
    assert (table["observed"] == 1).all()
