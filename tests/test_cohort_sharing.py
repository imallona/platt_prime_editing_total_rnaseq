"""Tests for cohort_sharing.py and spladder_events.py.

The hypergeometric tail is checked against math.comb and a hand counted case,
and one pair row against numbers small enough to count: the comparison sits
inside the intersection of the two universes, a set without a universe borrows
the other one, and two sets without one give no row. The bookkeeping is then
pinned: sets under min_events are dropped, a class needs two sets, the pooled
edits carry the union of the edit universes and are never paired with one of
their own members, the uveal and CLL loaders key their events the way the
embedding does. The end to end runs use the synthetic tree of the embedding
tests with a second, unrelated mutation group planted on the events the K700E
edit does not call.
"""

import sys
from math import comb, log
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from test_sample_embedding import (  # noqa: E402
    BACKGROUND, CLL_HEADER, MUTATION_COLUMNS, N_EVENTS, TUMOUR_STRENGTH, build_tree,
    class_key, effect, mutation_rows, write_table)

import cohort_sharing as cs  # noqa: E402
import sample_embedding as se  # noqa: E402
import spladder_events as sp  # noqa: E402

K700E_EVENTS = range(0, 8)
G915R_EVENTS = range(4, 11)
SECOND_EVENTS = range(8, 12)
SECOND_CHANGE = "E622D"
SECOND_PATIENTS = range(26, 31)
UVEAL_GROUP = f"R625, {se.UVEAL}"
CLL_GROUP = f"K700E, {se.CLL}"


# Fixtures


def plant_second_group(root):
    """Five wild type patients become E622D carriers moved on events 8 to 11."""
    psi_path = root / "BRCA_PSI.txt.gz"
    matrix = pd.read_table(psi_path, dtype=str)
    columns = [f"TCGA-WT-{i:04d}-01A-11R-A001-07.u{i}.aligned" for i in SECOND_PATIENTS]
    for klass in se.CLASSES:
        for index in SECOND_EVENTS:
            rows = matrix["SpliceEvent"] == f"{klass}_{index}"
            shifted = matrix.loc[rows, columns].astype(float) + TUMOUR_STRENGTH * effect(index)
            matrix.loc[rows, columns] = shifted.clip(0, 1).map("{:.3f}".format)
    matrix.to_csv(psi_path, sep="\t", index=False)
    calls = mutation_rows() + [
        [f"TCGA-WT-{i:04d}", "BRCA", 622, "E/D", "Missense_Mutation", "2", "198267500",
         "G", "C", True] for i in SECOND_PATIENTS]
    write_table(root / "sf3b1_mutations.tsv", MUTATION_COLUMNS, calls)


@pytest.fixture(scope="module")
def tree(tmp_path_factory):
    root = tmp_path_factory.mktemp("sharing")
    build_tree(root)
    plant_second_group(root)
    return root


def spladder_argv(root, residues, output_dir):
    return ["--psi", str(root / "BRCA_PSI.txt.gz"), "--cohort", "BRCA",
            "--mutations", str(root / "sf3b1_mutations.tsv"),
            "--catalogue", str(root / "catalogue.hg19.tsv"),
            "--lifted", str(root / "catalogue.hg38.bed"),
            "--residues", residues, "--delta-psi", "0.08",
            "--output", str(output_dir / "moved.tsv"),
            "--universe-output", str(output_dir / "universe.tsv")]


@pytest.fixture(scope="module")
def spladder_run(tree):
    out = tree / "spladder"
    out.mkdir()
    sp.main(spladder_argv(tree, "700,622", out))
    return out


@pytest.fixture(scope="module")
def sharing_run(tree, spladder_run):
    out = tree / "sharing"
    out.mkdir()
    mats = sorted(str(p) for p in tree.glob("all_reads/*/*.MATS.JC.txt"))
    cs.main(["--mats", *mats, "--event-stats", str(tree / "event_stats.tsv"),
             "--fdr", "0.05", "--min-delta-psi", "0.1",
             "--min-reads-per-replicate", "10", "--background", BACKGROUND,
             "--spladder", str(spladder_run / "moved.tsv"),
             "--spladder-universes", str(spladder_run / "universe.tsv"),
             "--uveal-pairs", str(tree / "acceptor_pairs.hg38.tsv"),
             "--uveal-usage", str(tree / "acceptor_usage.tsv"),
             "--sdrf", str(tree / "sdrf.txt"), "--wild-type", "wild type genotype",
             "--uveal-min-reads", "10", "--uveal-min-wild-type", "3",
             "--cll-events", str(tree / "splice_events.hg38.tsv"),
             "--min-events", "4",
             "--pairs-output", str(out / "pairs.tsv"),
             "--sets-output", str(out / "sets.tsv"),
             "--members-output", str(out / "members.tsv")])
    return out


def index_of_key():
    return {class_key(klass, index): (klass, index)
            for klass in se.CLASSES for index in range(N_EVENTS)}


def pair(pairs, klass, first, second):
    """The one row of a class comparing two names, whichever way round."""
    rows = pairs[(pairs["class"] == klass)
                 & (((pairs["a"] == first) & (pairs["b"] == second))
                    | ((pairs["a"] == second) & (pairs["b"] == first)))]
    assert len(rows) == 1, (klass, first, second)
    return rows.iloc[0]


# The statistic


def test_log_choose_matches_math_comb():
    for n in range(0, 25):
        for k in range(0, n + 1):
            assert cs.log_choose(n, k) == pytest.approx(log(comb(n, k)), abs=1e-9)
    assert cs.log_choose(5, -1) == float("-inf")
    assert cs.log_choose(5, 6) == float("-inf")


def test_hypergeometric_tail_on_a_hand_counted_case():
    # C(4,2)C(6,1) + C(4,3)C(6,0) over C(10,3) is (36 + 4) / 120.
    assert cs.hypergeometric_tail(10, 4, 3, 2) == pytest.approx(1 / 3)
    assert cs.hypergeometric_tail(10, 4, 3, 3) == pytest.approx(4 / 120)
    assert cs.hypergeometric_tail(10, 4, 3, 0) == 1.0
    assert cs.hypergeometric_tail(10, 4, 3, -1) == 1.0
    assert cs.hypergeometric_tail(10, 4, 3, 4) == 0.0
    assert cs.hypergeometric_tail(10, 4, 5, 5) == 0.0


def test_hypergeometric_tail_on_a_large_universe_does_not_overflow():
    p = cs.hypergeometric_tail(60000, 800, 900, 60)
    assert not np.isnan(p)
    assert 0 < p < 1e-6
    assert cs.hypergeometric_tail(60000, 800, 900, 12) > 0.4
    assert cs.hypergeometric_tail(60000, 800, 900, 0) == 1.0


# One pair


def kinds_of(*cohorts):
    kinds = {"K700E": cs.EDITS, "G915R": cs.EDITS, cs.POOLED: cs.EDITS}
    kinds.update({name: cs.COHORT for name in cohorts})
    return kinds


def test_pair_row_compares_inside_the_intersection_of_the_universes():
    sets = {"K700E": {1, 2, 3, 4, 5}, "K700E, BRCA": {1, 4, 5, 6, 11}}
    universes = {"K700E": set(range(1, 11)), "K700E, BRCA": set(range(3, 13))}
    row = cs.pair_row("SE", "K700E", "K700E, BRCA", sets, universes,
                      kinds_of("K700E, BRCA"))
    # Key 1 is in both sets but outside the BRCA universe, so it counts nowhere.
    assert row["universe"] == 8
    assert row["n_a"] == 3
    assert row["n_b"] == 3
    assert row["n_shared"] == 2
    assert row["expected"] == pytest.approx(3 * 3 / 8)
    assert row["fold"] == pytest.approx(2 / 1.125, abs=1e-3)
    assert row["jaccard"] == pytest.approx(2 / 4)
    assert row["overlap_coefficient"] == pytest.approx(2 / 3, abs=1e-4)
    # C(3,2)C(5,1) + C(3,3) over C(8,3).
    assert row["p_hypergeometric"] == pytest.approx(16 / 56)
    assert row["kind"] == "edit against cohort"
    assert row["class"] == "SE"
    assert row["a"] == "K700E"
    assert row["b"] == "K700E, BRCA"


def test_pair_row_borrows_the_universe_of_the_other_side():
    sets = {"K700E": {1, 2, 3, 4, 5}, CLL_GROUP: {1, 4, 5, 6, 11}}
    universes = {"K700E": set(range(1, 11))}
    kinds = kinds_of(CLL_GROUP)
    row = cs.pair_row("SE", "K700E", CLL_GROUP, sets, universes, kinds)
    assert row["universe"] == 10
    assert row["n_a"] == 5
    assert row["n_b"] == 4, "key 11 is outside the borrowed universe"
    assert row["n_shared"] == 3
    assert row["expected"] == pytest.approx(5 * 4 / 10)
    assert row["fold"] == pytest.approx(1.5)
    assert row["jaccard"] == pytest.approx(3 / 6)
    assert row["overlap_coefficient"] == pytest.approx(3 / 4)
    # C(5,3)C(5,1) + C(5,4)C(5,0) over C(10,4).
    assert row["p_hypergeometric"] == pytest.approx(55 / 210)
    mirrored = cs.pair_row("SE", CLL_GROUP, "K700E", sets, universes, kinds)
    assert mirrored["universe"] == 10
    assert (mirrored["n_a"], mirrored["n_b"], mirrored["n_shared"]) == (4, 5, 3)
    assert mirrored["p_hypergeometric"] == pytest.approx(row["p_hypergeometric"])


def test_pair_row_is_none_without_any_universe():
    sets = {CLL_GROUP: {1, 2}, "R625, UVM": {1, 3}}
    kinds = kinds_of(CLL_GROUP, "R625, UVM")
    assert cs.pair_row("SE", CLL_GROUP, "R625, UVM", sets, {}, kinds) is None
    assert cs.pair_kind(kinds, CLL_GROUP, "R625, UVM") == "cohort against cohort"
    assert cs.pair_kind(kinds, "K700E", "G915R") == "edit against edit"
    assert cs.pair_kind(kinds, "K700E", cs.POOLED) == "edit against edit"


# Sets per class and the pairs of a class


def three_classes():
    """A3SS has two edits and a cohort, SE one set only, RI an edit and CLL."""
    sets = {("K700E", "A3SS"): {"a", "b", "c"}, ("G915R", "A3SS"): {"c", "d"},
            ("K700E, BRCA", "A3SS"): {"a", "c"}, (CLL_GROUP, "A3SS"): {"a"},
            ("K700E", "SE"): {"s1", "s2"}, (CLL_GROUP, "SE"): {"s1"},
            ("K700E", "RI"): {"r1", "r2"}, (CLL_GROUP, "RI"): {"r1", "r2"}}
    universes = {("K700E", "A3SS"): set("abcde"), ("G915R", "A3SS"): set("abcdef"),
                 ("K700E, BRCA", "A3SS"): {"a", "c", "e", "g"},
                 ("K700E", "SE"): {"s1", "s2", "s3"},
                 ("K700E", "RI"): {"r1", "r2", "r3"}}
    return sets, universes, kinds_of("K700E, BRCA", CLL_GROUP)


def test_sets_per_class_drops_small_sets_and_lonely_classes():
    sets, universes, kinds = three_classes()
    by_class = cs.sets_per_class(sets, universes, kinds, ["A3SS", "SE", "RI"], 2)
    assert set(by_class) == {"A3SS", "RI", cs.JOINT}
    members, universe_of = by_class["A3SS"]
    assert set(members) == {"K700E", "G915R", "K700E, BRCA", cs.POOLED}, \
        "the CLL set has one event and is dropped"
    assert members[cs.POOLED] == {"a", "b", "c", "d"}
    assert universe_of[cs.POOLED] == set("abcdef")
    assert universe_of["K700E, BRCA"] == {"a", "c", "e", "g"}
    members, universe_of = by_class["RI"]
    assert set(members) == {"K700E", CLL_GROUP, cs.POOLED}
    assert members[cs.POOLED] == {"r1", "r2"}
    assert universe_of[CLL_GROUP] is None


def test_sets_per_class_pools_every_class_into_joint():
    sets, universes, kinds = three_classes()
    by_class = cs.sets_per_class(sets, universes, kinds, ["A3SS", "SE", "RI"], 2)
    members, universe_of = by_class[cs.JOINT]
    assert members["K700E"] == {"a", "b", "c", "r1", "r2"}
    assert members["G915R"] == {"c", "d"}
    assert members["K700E, BRCA"] == {"a", "c"}
    assert members[CLL_GROUP] == {"a", "r1", "r2"}, \
        "the A3SS set too small for its class still joins the pooled set"
    assert members[cs.POOLED] == {"a", "b", "c", "d", "r1", "r2"}
    assert universe_of["K700E"] == set("abcde") | {"r1", "r2", "r3"}
    assert universe_of[cs.POOLED] == set("abcdef") | {"r1", "r2", "r3"}
    assert universe_of["K700E, BRCA"] == {"a", "c", "e", "g"}
    assert universe_of[CLL_GROUP] is None
    assert not cs.sets_per_class(sets, universes, kinds, ["A3SS"], 2).get(cs.JOINT), \
        "one class alone has no joint"
    assert cs.sets_per_class(sets, universes, kinds, ["A3SS", "SE", "RI"], 3) == {}


def test_joint_universe_keeps_the_classes_an_edit_is_too_small_for():
    sets = {("K700E", "A3SS"): {"a", "b"}, ("G915R", "A3SS"): {"a"},
            ("K700E", "RI"): {"r1", "r2"}, ("G915R", "RI"): {"r1", "r2"},
            ("K700E, BRCA", "A3SS"): {"a", "e"}, ("K700E, BRCA", "RI"): {"r1", "r3"}}
    universes = {("K700E", "A3SS"): set("abcde"), ("G915R", "A3SS"): set("abcde"),
                 ("K700E", "RI"): {"r1", "r2", "r3"}, ("G915R", "RI"): {"r1", "r2", "r3"},
                 ("K700E, BRCA", "A3SS"): {"a", "e"},
                 ("K700E, BRCA", "RI"): {"r1", "r3"}}
    kinds = kinds_of("K700E, BRCA")
    by_class = cs.sets_per_class(sets, universes, kinds, ["A3SS", "RI"], 2)
    assert "G915R" not in by_class["A3SS"][0], "one A3SS call is under min_events"
    members, universe_of = by_class[cs.JOINT]
    assert universe_of["G915R"] == universe_of["K700E"]
    assert members["G915R"] == {"a", "r1", "r2"}
    rows = [cs.pair_row(cs.JOINT, edit, "K700E, BRCA", members, universe_of, kinds)
            for edit in ("K700E", "G915R")]
    assert rows[0]["n_b"] == rows[1]["n_b"] == 4


def test_our_sets_give_every_edit_the_tested_keys_of_every_class(monkeypatch):
    called = {"A3SS": {"K700E": {"a": 0.2}, BACKGROUND: {}},
              "RI": {"G915R": {"r1": 0.3}}}
    tested = {"A3SS": set("abc"), "RI": {"r1", "r2"}}
    monkeypatch.setattr(cs.se, "our_calls", lambda *args: (called, tested))
    sets, universes = cs.our_sets([], {}, None, BACKGROUND)
    assert universes[("G915R", "A3SS")] == set("abc")
    assert universes[("K700E", "RI")] == {"r1", "r2"}
    assert sets[("G915R", "A3SS")] == set()
    assert (BACKGROUND, "A3SS") not in sets


def test_a_cohort_has_one_size_against_every_edit(sharing_run):
    pairs = pd.read_table(sharing_run / "pairs.tsv")
    across = pairs[(pairs["kind"] == "edit against cohort")
                   & (pairs["a"] != cs.POOLED) & (pairs["b"] != cs.POOLED)]
    sets = pd.read_table(sharing_run / "sets.tsv")
    cohorts = set(sets.loc[sets["kind"] == cs.COHORT, "set"])
    cohort_side = np.where(across["a"].isin(cohorts), across["n_a"], across["n_b"])
    name = np.where(across["a"].isin(cohorts), across["a"], across["b"])
    sizes = pd.DataFrame({"class": across["class"], "cohort": name, "n": cohort_side})
    assert (sizes.groupby(["class", "cohort"])["n"].nunique() == 1).all()


def test_class_rows_skip_the_pooled_set_against_its_own_edits():
    members = {"K700E": {"a", "b"}, "G915R": {"b", "c"}, "K700E, BRCA": {"a"},
               UVEAL_GROUP: {"a", "c"}, CLL_GROUP: {"b"}, cs.POOLED: {"a", "b", "c"}}
    universe = set("abcd")
    universe_of = {name: universe for name in members if name != CLL_GROUP}
    universe_of[CLL_GROUP] = None
    kinds = kinds_of("K700E, BRCA", UVEAL_GROUP, CLL_GROUP)
    rows = list(cs.class_rows("A3SS", members, universe_of, kinds))
    pairs = {frozenset((row["a"], row["b"])): row["kind"] for row in rows}
    assert len(rows) == len(pairs) == 13, "15 pairs of six names minus the two pooled ones"
    assert frozenset(("K700E", cs.POOLED)) not in pairs
    assert frozenset(("G915R", cs.POOLED)) not in pairs
    assert pairs[frozenset(("K700E", "G915R"))] == "edit against edit"
    assert pairs[frozenset(("K700E", "K700E, BRCA"))] == "edit against cohort"
    assert pairs[frozenset((cs.POOLED, UVEAL_GROUP))] == "edit against cohort"
    assert pairs[frozenset(("K700E, BRCA", UVEAL_GROUP))] == "cohort against cohort"
    assert pairs[frozenset(("K700E, BRCA", CLL_GROUP))] == "cohort against cohort"
    assert all(row["class"] == "A3SS" for row in rows)
    without_universe = {**universe_of, "K700E, BRCA": None}
    rows = list(cs.class_rows("A3SS", members, without_universe, kinds))
    assert frozenset(("K700E, BRCA", CLL_GROUP)) not in {
        frozenset((row["a"], row["b"])) for row in rows}


# Uveal melanoma and CLL loaders


def test_uveal_sets_take_the_moved_pairs_over_the_quantified_universe(tmp_path):
    write_table(tmp_path / "pairs.tsv",
                ["pair_id", "chrom", "strand", "donor", "acceptor_major",
                 "acceptor_minor", "shift_nt", "minor_upstream"],
                [["p1", "chr1", "+", 900, 1050, 1000, 50, True],
                 ["p2", "chr1", "+", 1900, 2050, 2000, 50, True],
                 ["p3", "chr1", "+", 2900, 3050, 3000, 50, True]])
    minor_psi = {"p1": {"W1": 0.2, "W2": 0.2, "C1": 0.5, "C2": 0.5, "C3": 0.2},
                 "p2": {"W1": 0.5, "W2": 0.5, "C1": 0.55, "C2": 0.5, "C3": 0.9},
                 "p3": {"W1": 0.3, "W2": 0.3, "C1": 0.9, "C2": 0.9, "C3": 0.9}}
    usage = [[pair_id, sample, *((3, 2) if (pair_id, sample) == ("p3", "W2") else (50, 50)),
              psi]
             for pair_id, by_sample in minor_psi.items()
             for sample, psi in by_sample.items()]
    write_table(tmp_path / "usage.tsv",
                ["pair_id", "sample", "reads_major", "reads_minor", "psi_minor"], usage)
    genotypes = {"W1": "wild type genotype", "W2": "wild type genotype",
                 "C1": "R625H", "C2": "R625H", "C3": "K666N"}
    write_table(tmp_path / "sdrf.txt",
                ["Source Name", "Characteristics[genotype]", "Derived Array Data File"],
                [[s, g, f"{s}.junctions.bed"] for s, g in genotypes.items()])
    sets, universes = cs.uveal_sets(tmp_path / "pairs.tsv", tmp_path / "usage.tsv",
                                    tmp_path / "sdrf.txt", "wild type genotype",
                                    10, 0.1, 2)
    p1, p2 = "A3SS:chr1:+:1000:1050", "A3SS:chr1:+:2000:2050"
    assert set(sets) == {(UVEAL_GROUP, "A3SS"), (f"K666, {se.UVEAL}", "A3SS")}
    assert sets[(UVEAL_GROUP, "A3SS")] == {p1}
    assert sets[(f"K666, {se.UVEAL}", "A3SS")] == {p2}
    assert universes[(UVEAL_GROUP, "A3SS")] == {p1, p2}, \
        "p3 is quantified in one wild type tumour, under the two asked for"
    assert universes[(f"K666, {se.UVEAL}", "A3SS")] == {p1, p2}


def test_cll_sets_key_acceptors_directly_and_skipped_exons_by_uniqueness(tmp_path):
    values = [80, 70, 60, 30, 20, 10, -45, 0.001, 0.01]
    rows = [["alternative 3' SS", "chr1", "+", 900, 1050, 1000, 50] + values,
            ["alternative 5' SS", "chr2", "-", 3000, 2500, 2530, 30] + values,
            ["exon_skipping", "chr3", "", 2000, 2100, "", ""] + values,
            ["exon_skipping", "chr3", "", 3000, 3100, "", ""] + values,
            ["exon_skipping", "chr3", "", 5000, 5100, "", ""] + values,
            ["intron retention", "chr4", "", 4100, 4400, "", ""] + values,
            ["mutually exclusive", "chr5", "", 1, 2, "", ""] + values]
    path = tmp_path / "cll.tsv"
    write_table(path, CLL_HEADER, rows)
    candidates = {"A3SS": set(), "A5SS": set(),
                  "SE": {"SE:chr3:+:1900:2000:2100:2200", "SE:chr3:+:2900:3000:3100:3200",
                         "SE:chr3:-:2950:3000:3100:3150"},
                  "RI": {"RI:chr4:-:4100:4400"}}
    sets, universes = cs.cll_sets(path, candidates)
    assert universes == {}
    assert sets == {(CLL_GROUP, "A3SS"): {"A3SS:chr1:+:1000:1050"},
                    (CLL_GROUP, "A5SS"): {"A5SS:chr2:-:2500:2530"},
                    (CLL_GROUP, "SE"): {"SE:chr3:+:1900:2000:2100:2200"},
                    (CLL_GROUP, "RI"): {"RI:chr4:-:4100:4400"}}


# Moved events


def test_moved_events_is_carrier_minus_wild_type_over_present_events():
    values = pd.DataFrame({
        "c1": [0.8, 0.8, 0.8, 0.51], "c2": [0.7, np.nan, 0.7, 0.5],
        "c3": [0.9, np.nan, 0.9, 0.49],
        "w1": [0.5, 0.5, 0.5, 0.5], "w2": [0.4, 0.4, np.nan, 0.5],
        "w3": [0.6, 0.6, np.nan, 0.5], "w4": [0.5, 0.5, np.nan, 0.5]},
        index=["moved", "few_carriers", "few_wild", "still"])
    carriers, wild = ["c1", "c2", "c3"], ["w1", "w2", "w3", "w4"]
    moved = sp.moved_events(values, carriers, wild, 0.1, 2)
    assert moved.index.tolist() == ["moved"]
    assert moved["moved"] == pytest.approx(0.8 - 0.5)
    lowered = values.copy()
    lowered.loc["moved", carriers] = [0.2, 0.1, 0.3]
    assert sp.moved_events(lowered, carriers, wild, 0.1, 2)["moved"] == pytest.approx(-0.3)
    assert sp.moved_events(values, carriers, wild, 0.1, 1).index.tolist() \
        == ["moved", "few_carriers", "few_wild"]
    assert sp.moved_events(values, carriers, ["w1"], 0.1, 2) is None
    assert sp.moved_events(values, [], wild, 0.1, 2) is None
    # One carrier needs one value, however large min_present is.
    single = sp.moved_events(values, ["c1"], wild, 0.1, 4)
    assert single.index.tolist() == ["moved", "few_carriers"]


# End to end: moved events


def test_moved_table_recovers_the_planted_groups_with_their_sign(spladder_run):
    moved = pd.read_table(spladder_run / "moved.tsv")
    assert moved.columns.tolist() == sp.COLUMNS
    assert (moved["cohort"] == "BRCA").all()
    assert (moved["n_carriers"] == 5).all()
    of_key = index_of_key()
    planted = {"K700E": set(K700E_EVENTS), SECOND_CHANGE: set(SECOND_EVENTS)}
    for change, rows in moved.groupby("change"):
        found = {of_key[key] for key in rows["key"]}
        assert found == {(klass, index) for klass in se.CLASSES
                         for index in planted[change]}, change
        for key, klass, gene, delta in zip(rows["key"], rows["class"], rows["gene"],
                                           rows["delta_psi"], strict=True):
            key_class, index = of_key[key]
            assert klass == key_class
            assert gene == f"G{klass}{index}"
            assert np.sign(delta) == np.sign(effect(index))
            assert abs(delta) == pytest.approx(TUMOUR_STRENGTH * abs(effect(index)), abs=0.06)
    assert set(moved["change"]) == {"K700E", SECOND_CHANGE}


def test_universe_table_lists_every_quantified_catalogue_event(spladder_run):
    universe = pd.read_table(spladder_run / "universe.tsv")
    assert universe.columns.tolist() == sp.UNIVERSE_COLUMNS
    assert (universe["cohort"] == "BRCA").all()
    assert not universe["key"].duplicated().any()
    assert set(universe["key"]) == set(index_of_key())
    assert (universe["class"] == universe["key"].str.split(":").str[0]).all()
    assert universe.groupby("class").size().to_dict() == {k: N_EVENTS for k in se.CLASSES}


def test_residues_restrict_the_carriers(tree, tmp_path):
    sp.main(spladder_argv(tree, "700", tmp_path))
    moved = pd.read_table(tmp_path / "moved.tsv")
    assert set(moved["change"]) == {"K700E"}
    assert len(moved) == 4 * len(K700E_EVENTS)
    sp.main(spladder_argv(tree, "", tmp_path))
    moved = pd.read_table(tmp_path / "moved.tsv")
    carriers = moved.groupby("change")["n_carriers"].first().to_dict()
    assert carriers == {"K700E": 5, SECOND_CHANGE: 5, "R625H": 1}, \
        "every single missense carrier counts, the double mutant does not"
    universe = pd.read_table(tmp_path / "universe.tsv")
    assert len(universe) == 4 * N_EVENTS


# End to end: sharing


def test_sharing_writes_the_three_tables_with_their_columns(sharing_run):
    pairs = pd.read_table(sharing_run / "pairs.tsv")
    sets = pd.read_table(sharing_run / "sets.tsv")
    members = pd.read_table(sharing_run / "members.tsv")
    assert pairs.columns.tolist() == cs.PAIR_COLUMNS
    assert sets.columns.tolist() == cs.SET_COLUMNS
    assert members.columns.tolist() == cs.MEMBER_COLUMNS
    assert set(pairs["class"]) == set(se.CLASSES) | {cs.JOINT}
    assert set(members["class"]) == set(se.CLASSES), "no joint rows in the members"
    assert set(pairs["kind"]) == {"edit against edit", "edit against cohort",
                                  "cohort against cohort"}
    named = sets.set_index(["class", "set"])
    for klass in se.CLASSES:
        assert named.loc[(klass, "K700E"), "n_events"] == len(K700E_EVENTS)
        assert named.loc[(klass, "G915R"), "n_events"] == len(G915R_EVENTS)
        assert named.loc[(klass, cs.POOLED), ["kind", "n_events", "n_universe"]].tolist() \
            == [cs.EDITS, len(set(K700E_EVENTS) | set(G915R_EVENTS)), N_EVENTS]
        assert named.loc[(klass, "K700E, BRCA"), ["kind", "n_events", "n_universe"]].tolist() \
            == [cs.COHORT, len(K700E_EVENTS), N_EVENTS]
        assert named.loc[(klass, f"{SECOND_CHANGE}, BRCA"), "n_events"] == len(SECOND_EVENTS)
    assert (UVEAL_GROUP in named.loc["A3SS"].index) and (UVEAL_GROUP not in named.loc["SE"].index)
    assert CLL_GROUP not in set(sets["set"]), "under min_events in every class"
    assert named.loc[(cs.JOINT, "K700E"), "n_events"] == 4 * len(K700E_EVENTS)
    counted = members.groupby(["class", "set"]).size()
    for (klass, name), n_events in named["n_events"].items():
        if klass != cs.JOINT:
            assert counted[(klass, name)] == n_events, (klass, name)


def test_sharing_finds_the_planted_overlap_and_not_the_unrelated_group(sharing_run):
    pairs = pd.read_table(sharing_run / "pairs.tsv")
    of_key = index_of_key()
    members = pd.read_table(sharing_run / "members.tsv")
    for klass in se.CLASSES:
        row = pair(pairs, klass, cs.POOLED, "K700E, BRCA")
        assert row["n_shared"] == len(K700E_EVENTS)
        assert row["universe"] == N_EVENTS
        assert row["kind"] == "edit against cohort"
        own = pair(pairs, klass, "K700E", "K700E, BRCA")
        assert own["n_shared"] == len(K700E_EVENTS)
        assert own["p_hypergeometric"] == pytest.approx(1 / comb(N_EVENTS, len(K700E_EVENTS)))
        assert own["p_hypergeometric"] < 0.01
        assert own["jaccard"] == 1.0
        unrelated = pair(pairs, klass, "K700E", f"{SECOND_CHANGE}, BRCA")
        assert unrelated["n_shared"] == 0
        assert unrelated["p_hypergeometric"] == 1.0
        assert unrelated["fold"] == 0.0
        between = pair(pairs, klass, "K700E, BRCA", f"{SECOND_CHANGE}, BRCA")
        assert between["kind"] == "cohort against cohort"
        assert between["n_shared"] == 0
        kept = members[(members["class"] == klass) & (members["set"] == "K700E, BRCA")]
        assert {of_key[k][1] for k in kept["key"]} == set(K700E_EVENTS)
    joint = pair(pairs, cs.JOINT, cs.POOLED, "K700E, BRCA")
    assert joint["n_shared"] == 4 * len(K700E_EVENTS)
    assert joint["universe"] == 4 * N_EVENTS
    # C(44,32) over C(48,32) with the pooled edits on 44 of the 48 events.
    assert joint["p_hypergeometric"] == pytest.approx(comb(44, 32) / comb(48, 32))
    assert joint["p_hypergeometric"] < 0.01
    uveal = pair(pairs, "A3SS", "K700E", UVEAL_GROUP)
    assert uveal["n_shared"] >= len(K700E_EVENTS) - 1, "pair 5 has too few reads"
    assert uveal["p_hypergeometric"] < 0.05


def test_every_pair_sits_inside_both_universes(sharing_run):
    pairs = pd.read_table(sharing_run / "pairs.tsv")
    sets = pd.read_table(sharing_run / "sets.tsv")
    n_universe = sets.set_index(["class", "set"])["n_universe"]
    n_events = sets.set_index(["class", "set"])["n_events"]
    for row in pairs.itertuples():
        bound = min(n_universe[(row._1, row.a)], n_universe[(row._1, row.b)])
        assert row.universe <= bound, (row.a, row.b)
        assert row.n_a <= min(row.universe, n_events[(row._1, row.a)])
        assert row.n_b <= min(row.universe, n_events[(row._1, row.b)])
        assert row.n_shared <= min(row.n_a, row.n_b)
        assert row.expected == pytest.approx(row.n_a * row.n_b / row.universe, abs=1e-3)
        assert 0 <= row.p_hypergeometric <= 1
    assert not pairs.duplicated(["class", "a", "b"]).any()
    assert set(zip(pairs["a"], pairs["b"], strict=True)).isdisjoint(
        {("K700E", cs.POOLED), ("G915R", cs.POOLED), (cs.POOLED, "K700E"),
         (cs.POOLED, "G915R")})
