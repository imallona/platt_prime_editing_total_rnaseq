"""Tests for cohort_sharing.py.

The three sharing numbers are computed here rather than taken from a library, so
Jaccard, the overlap coefficient and the size bound are checked against sets
small enough to count by hand. The rest guards the joins and the bookkeeping: a
class label lost on the way in, an A5SS donor compared against an A3SS acceptor,
or the pooled edit set compared with one of its own members would all give a
table that looks right and reads wrong.
"""

import csv
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import cohort_sharing as cs  # noqa: E402

SPANS = {"chr1": 2_000_000, "chr2": 2_000_000}


def sites(chrom, strand, positions):
    return {(chrom, strand, position) for position in positions}


def write_table(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def write_inputs(tmp_path, spladder_rows=None):
    """The four required inputs plus an optional SplAdder BED, as a command line.

    K700E and the uveal set share four acceptors, G915R and the uveal set share
    none, so the two contrasts are told apart by every statistic here.
    """
    shared = [1_000_100, 1_000_200, 1_000_300, 1_000_400]
    ours = tmp_path / "acceptor_sites.tsv"
    rows = []
    for position in shared + [1_000_500, 1_000_600]:
        rows.append(["K700E_vs_ctrl", "cryptic", "chr1", "+", position])
    for position in range(1_500_000, 1_500_600, 100):
        rows.append(["G915R_vs_ctrl", "cryptic", "chr1", "+", position])
    for position in range(1_700_000, 1_700_600, 100):
        rows.append(["K700E_vs_ctrl", "background_cryptic", "chr1", "+", position])
    write_table(ours, ["contrast", "role", "chrom", "strand", "acceptor"], rows)

    uveal = tmp_path / "uveal.tsv"
    write_table(uveal, ["chrom", "strand", "acceptor_minor"],
                [["chr1", "+", p] for p in shared + [1_200_000, 1_200_100]])

    cll = tmp_path / "cll.tsv"
    write_table(cll, ["chrom", "strand", "acceptor_upstream"],
                [["chr2", "-", p] for p in range(1_300_000, 1_300_600, 100)])

    pancan = tmp_path / "pancan.bed"
    with open(pancan, "w") as handle:
        for position in range(1_400_000, 1_400_600, 100):
            handle.write(f"chr2\t{position - 1}\t{position}\tseiler\t0\t-\n")

    argv = ["--ours", str(ours), "--uveal", str(uveal), "--cll", str(cll),
            "--pancan", str(pancan), "--draws", "20", "--seed", "1",
            "--pairs-output", str(tmp_path / "pairs.tsv"),
            "--sets-output", str(tmp_path / "sets.tsv")]
    if spladder_rows is not None:
        bed = tmp_path / "spladder.bed"
        with open(bed, "w") as handle:
            for chrom, position, name, strand in spladder_rows:
                handle.write(f"{chrom}\t{position - 1}\t{position}\t{name}"
                             f"\t0\t{strand}\n")
        argv += ["--spladder", str(bed)]
    return argv


def spladder_lines(name_change, cohort, klass, positions, chrom="chr3",
                   strand="+"):
    """One BED line per site, with the pipe separated name the liftover keeps."""
    lines = []
    for index, position in enumerate(positions):
        side = "a" if index % 2 == 0 else "b"
        name = f"{name_change}|{cohort}|{klass}|TAF15|{position}|{position + 40}" \
               f"|0.3978|{side}"
        lines.append((chrom, position, name, strand))
    return lines


def read_rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(tmp_path, argv):
    cs.main(argv)
    return (read_rows(tmp_path / "pairs.tsv"), read_rows(tmp_path / "sets.tsv"))


def test_the_null_stays_below_a_real_overlap():
    """Five sites that truly match beat the count two shifted lists reach."""
    rng = np.random.default_rng(0)
    smaller = sites("chr1", "+", range(1_000_000, 1_000_500, 100))
    larger = smaller | sites("chr1", "+", range(1_100_000, 1_101_000, 100))
    null = cs.shifted_null(smaller, larger, 200, rng, SPANS)
    assert len(null) == 200
    assert null.mean() < len(smaller & larger)


def test_a_pair_that_overlaps_beats_its_null_and_a_disjoint_pair_does_not():
    rng = np.random.default_rng(0)
    smaller = sites("chr1", "+", range(1_000_000, 1_000_500, 100))
    larger = smaller | sites("chr1", "+", range(1_100_000, 1_101_000, 100))
    apart = sites("chr1", "+", range(1_800_000, 1_801_000, 100))
    matched = cs.statistics(smaller, larger, 200, rng, SPANS)
    unmatched = cs.statistics(smaller, apart, 200, rng, SPANS)
    assert matched["n_shared"] > matched["null_q95"]
    assert matched["p_empirical"] < 0.05
    assert unmatched["n_shared"] == 0
    assert unmatched["p_empirical"] == 1.0


def test_jaccard_and_the_overlap_coefficient_match_a_hand_count():
    """Three sites against four, two of them shared: 2 of 5 and 2 of 3."""
    rng = np.random.default_rng(0)
    first = sites("chr1", "+", [100, 200, 300])
    second = sites("chr1", "+", [200, 300, 400, 500])
    result = cs.statistics(first, second, 10, rng, SPANS)
    assert result["n_shared"] == 2
    assert result["jaccard"] == pytest.approx(2 / 5)
    assert result["overlap_coefficient"] == pytest.approx(2 / 3)


def test_the_size_bound_is_the_smaller_set_over_the_union():
    """Three against four with nothing shared caps Jaccard at 3 of 7."""
    rng = np.random.default_rng(0)
    first = sites("chr1", "+", [100, 200, 300])
    second = sites("chr1", "+", [400, 500, 600, 700])
    result = cs.statistics(first, second, 10, rng, SPANS)
    assert result["size_bound"] == pytest.approx(3 / 7)
    assert result["jaccard"] == 0.0
    assert result["jaccard"] <= result["size_bound"]


def test_a_site_on_the_other_strand_is_not_shared():
    rng = np.random.default_rng(0)
    first = sites("chr1", "+", [100, 200, 300])
    second = sites("chr1", "-", [100, 200, 300])
    assert cs.statistics(first, second, 10, rng, SPANS)["n_shared"] == 0


def test_the_spladder_name_gives_the_change_the_cohort_and_the_class(tmp_path):
    bed = tmp_path / "spladder.bed"
    lines = (spladder_lines("R625H", "UVM", "A3SS", [34171753, 34171798])
             + spladder_lines("R625H", "UVM", "A5SS", [34500000])
             + spladder_lines("K666T", "BRCA", "A3SS", [34600000]))
    with open(bed, "w") as handle:
        for chrom, position, name, strand in lines:
            handle.write(f"{chrom}\t{position - 1}\t{position}\t{name}"
                         f"\t0\t{strand}\n")
    parsed = cs.spladder_sets(bed)
    assert set(parsed) == {("R625H, UVM", "A3SS"), ("R625H, UVM", "A5SS"),
                           ("K666T, BRCA", "A3SS")}
    assert parsed[("R625H, UVM", "A3SS")] == {("chr3", "+", 34171753),
                                              ("chr3", "+", 34171798)}


def test_both_competing_sites_of_a_spladder_event_join_the_set(tmp_path):
    """The a and b lines of one event are two members, not one."""
    bed = tmp_path / "spladder.bed"
    with open(bed, "w") as handle:
        handle.write("chr3\t99\t100\tR625H|UVM|A3SS|TAF15|100|140|0.4|a\t0\t+\n")
        handle.write("chr3\t139\t140\tR625H|UVM|A3SS|TAF15|100|140|0.4|b\t0\t+\n")
    assert len(cs.spladder_sets(bed)[("R625H, UVM", "A3SS")]) == 2


def test_a_spladder_bed_without_pipes_is_refused(tmp_path):
    bed = tmp_path / "spladder.bed"
    bed.write_text("chr3\t99\t100\tsomename\t0\t+\n")
    with pytest.raises(SystemExit, match="pipe separated"):
        cs.spladder_sets(bed)


def test_the_run_without_a_spladder_bed_is_all_acceptors(tmp_path):
    pairs, sets = run(tmp_path, write_inputs(tmp_path))
    assert list(pairs[0]) == cs.PAIR_COLUMNS
    assert list(sets[0]) == cs.SET_COLUMNS
    assert {row["class"] for row in pairs} == {"A3SS"}
    assert {row["class"] for row in sets} == {"A3SS"}
    names = {row["a"] for row in pairs} | {row["b"] for row in pairs}
    assert names == {"K700E", "G915R", "all edits", "uveal melanoma", "CLL",
                     "pan-cancer"}


def test_the_called_contrast_beats_the_one_that_shares_nothing(tmp_path):
    pairs, _ = run(tmp_path, write_inputs(tmp_path))
    by_pair = {frozenset([row["a"], row["b"]]): row for row in pairs}
    matched = by_pair[frozenset(["K700E", "uveal melanoma"])]
    unmatched = by_pair[frozenset(["G915R", "uveal melanoma"])]
    assert int(matched["n_shared"]) == 4
    assert int(unmatched["n_shared"]) == 0
    assert float(matched["overlap_coefficient"]) > float(
        unmatched["overlap_coefficient"])


def test_the_pooled_edits_are_not_compared_with_their_own_members(tmp_path):
    pairs, _ = run(tmp_path, write_inputs(tmp_path))
    partners = {row["b"] for row in pairs if row["a"] == cs.POOLED}
    partners |= {row["a"] for row in pairs if row["b"] == cs.POOLED}
    assert partners == {"uveal melanoma", "CLL", "pan-cancer"}
    assert "K700E" not in partners


def test_the_pooled_set_holds_every_edit_site(tmp_path):
    _, sets = run(tmp_path, write_inputs(tmp_path))
    pooled = {row["acceptor"] for row in sets if row["set"] == cs.POOLED}
    edits = {row["acceptor"] for row in sets
             if row["kind"] == cs.EDITS and row["set"] != cs.POOLED}
    assert pooled == edits
    assert len(pooled) == 12


def test_the_background_acceptors_are_left_out(tmp_path):
    _, sets = run(tmp_path, write_inputs(tmp_path))
    positions = {int(row["acceptor"]) for row in sets}
    assert not any(1_700_000 <= p < 1_701_000 for p in positions), \
        "background_cryptic is not the cryptic role"


def test_a_table_with_no_cryptic_role_is_refused(tmp_path):
    ours = tmp_path / "ours.tsv"
    write_table(ours, ["contrast", "role", "chrom", "strand", "acceptor"],
                [["K700E_vs_ctrl", "background_cryptic", "chr1", "+", 100]])
    with pytest.raises(SystemExit, match="no acceptor has role cryptic"):
        cs.our_sets(ours)


def test_the_two_classes_are_kept_apart(tmp_path):
    a3ss = spladder_lines("R625H", "UVM", "A3SS", range(2_000_000, 2_000_600, 100))
    a5ss = spladder_lines("R625H", "UVM", "A5SS", range(2_100_000, 2_100_600, 100))
    other = spladder_lines("K666T", "BRCA", "A5SS",
                           range(2_200_000, 2_200_600, 100))
    argv = write_inputs(tmp_path, a3ss + a5ss + other)
    pairs, sets = run(tmp_path, argv + ["--classes", "A3SS,A5SS"])
    assert {row["class"] for row in pairs} == {"A3SS", "A5SS"}
    donors = {row["a"] for row in pairs if row["class"] == "A5SS"}
    donors |= {row["b"] for row in pairs if row["class"] == "A5SS"}
    assert donors == {"R625H, UVM", "K666T, BRCA"}, \
        "the acceptor only sources do not enter the A5SS class"
    both = [row for row in pairs
            if {row["a"], row["b"]} == {"R625H, UVM", "uveal melanoma"}]
    assert [row["class"] for row in both] == ["A3SS"]
    assert len({(row["class"], row["set"]) for row in sets
                if row["set"] == "R625H, UVM"}) == 2


def test_only_the_wanted_classes_are_compared(tmp_path):
    a5ss = spladder_lines("R625H", "UVM", "A5SS", range(2_100_000, 2_100_600, 100))
    other = spladder_lines("K666T", "BRCA", "A5SS",
                           range(2_200_000, 2_200_600, 100))
    pairs, _ = run(tmp_path, write_inputs(tmp_path, a5ss + other))
    assert {row["class"] for row in pairs} == {"A3SS"}, \
        "A3SS alone is the default"


def test_a_set_below_min_sites_is_skipped(tmp_path):
    small = spladder_lines("K666T", "BRCA", "A3SS", [2_300_000, 2_300_100])
    big = spladder_lines("R625H", "UVM", "A3SS", range(2_000_000, 2_000_600, 100))
    _, sets = run(tmp_path, write_inputs(tmp_path, small + big))
    names = {row["set"] for row in sets}
    assert "R625H, UVM" in names
    assert "K666T, BRCA" not in names, "two sites is below the default of five"


def test_a_lower_min_sites_keeps_the_small_set(tmp_path):
    small = spladder_lines("K666T", "BRCA", "A3SS", [2_300_000, 2_300_100])
    argv = write_inputs(tmp_path, small)
    _, sets = run(tmp_path, argv + ["--min-sites", "2"])
    assert "K666T, BRCA" in {row["set"] for row in sets}


def test_a_class_with_one_set_is_dropped(tmp_path):
    lonely = spladder_lines("R625H", "UVM", "A5SS",
                            range(2_100_000, 2_100_600, 100))
    argv = write_inputs(tmp_path, lonely)
    pairs, sets = run(tmp_path, argv + ["--classes", "A3SS,A5SS"])
    assert {row["class"] for row in pairs} == {"A3SS"}
    assert "A5SS" not in {row["class"] for row in sets}


def test_no_class_with_two_sets_is_an_error(tmp_path):
    argv = write_inputs(tmp_path)
    with pytest.raises(SystemExit, match="no class has two sets"):
        cs.main(argv + ["--classes", "A5SS"])


def test_the_same_seed_gives_the_same_p_values(tmp_path):
    pairs, _ = run(tmp_path, write_inputs(tmp_path))
    again, _ = run(tmp_path, write_inputs(tmp_path))
    assert [row["p_empirical"] for row in pairs] == \
        [row["p_empirical"] for row in again]


def test_the_pair_kinds_name_both_sides(tmp_path):
    pairs, _ = run(tmp_path, write_inputs(tmp_path))
    kinds = {frozenset([row["a"], row["b"]]): row["kind"] for row in pairs}
    assert kinds[frozenset(["K700E", "G915R"])] == "edit against edit"
    assert kinds[frozenset(["K700E", "uveal melanoma"])] == "edit against cohort"
    assert kinds[frozenset(["uveal melanoma", "CLL"])] == "cohort against cohort"
