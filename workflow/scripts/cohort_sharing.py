"""Splicing events shared between the prime editing edits and the cohorts.

One set of event keys per edit and per mutation group, per class, and every
pair within a class compared. Keys are the class keys of sample_embedding.py,
so an event is the same event whatever pipeline reported it. ADR 0034.

Each set carries the universe its pipeline could have reported: the tested
rMATS events for an edit, the quantified catalogue events for a TCGA group,
the quantified acceptor pairs for a uveal group. The CLL call set publishes
no universe and borrows the other side's. A pair is compared inside the
intersection of the two universes, and the null is hypergeometric there: the
smaller set drawn at random from the events both pipelines could have
reported. That is the difference from a shifted null over the genome, where
any shared splice site is unlikely and every pair comes out significant.

Sources: the MATS tables per edit, the SplAdder groups of spladder_events.py,
the uveal acceptor pairs per residue group against the wild type tumours, and
the CLL K700E call set.
"""

import argparse
import csv
from collections import defaultdict
from math import exp, lgamma

import pandas as pd

import rmats_tables as rt
import sample_embedding as se

PAIR_COLUMNS = ["class", "a", "b", "kind", "universe", "n_a", "n_b", "n_shared",
                "expected", "fold", "jaccard", "overlap_coefficient",
                "p_hypergeometric"]
SET_COLUMNS = ["class", "set", "kind", "n_events", "n_universe"]
MEMBER_COLUMNS = ["class", "set", "key"]
EDITS = se.OURS
POOLED = "all edits"
COHORT = "cohort"
JOINT = se.JOINT


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def hypergeometric_tail(universe, k_a, n_b, shared):
    """P(X >= shared) for X hypergeometric over universe with k_a marked
    and n_b drawn."""
    if shared <= 0:
        return 1.0
    upper = min(k_a, n_b)
    if shared > upper:
        return 0.0
    total = log_choose(universe, n_b)
    terms = [log_choose(k_a, x) + log_choose(universe - k_a, n_b - x) - total
             for x in range(shared, upper + 1)]
    peak = max(terms)
    return float(min(1.0, exp(peak) * sum(exp(t - peak) for t in terms)))


def our_sets(mats, thresholds, keys_filter, background):
    """Called keys per class and edit, and the tested keys of the class as
    every edit's universe, whether or not the edit calls anything there."""
    called, tested = se.our_calls(mats, thresholds, keys_filter, background)
    edits = {edit for by_edit in called.values() for edit in by_edit} - {background}
    sets, universes = {}, {}
    for klass, keys_tested in tested.items():
        by_edit = called.get(klass, {})
        control = set(by_edit.get(background, {}))
        for edit in edits:
            sets[(edit, klass)] = set(by_edit.get(edit, {})) - control
            universes[(edit, klass)] = keys_tested
    return sets, universes


def spladder_sets(paths, universe_paths):
    sets, universes = {}, {}
    by_cohort = defaultdict(dict)
    for path in universe_paths:
        table = pd.read_table(path)
        for (cohort, klass), rows in table.groupby(["cohort", "class"]):
            by_cohort[cohort][klass] = set(rows["key"])
    for path in paths:
        table = pd.read_table(path)
        for (change, cohort, klass), rows in table.groupby(["change", "cohort", "class"]):
            name = f"{change}, {cohort}"
            sets[(name, klass)] = set(rows["key"])
            universes[(name, klass)] = by_cohort[cohort].get(klass, set())
    return sets, universes


def uveal_sets(pairs_path, usage_path, sdrf_path, wild_type, min_reads, min_delta,
               min_wild_type):
    """Acceptor pairs whose minor acceptor rises by min_delta in the carriers
    of one residue over the wild type tumours; the universe is every pair
    quantified in min_wild_type wild type tumours."""
    frames, samples = se.uveal_psi(pairs_path, usage_path, sdrf_path, wild_type,
                                   min_reads)
    psi = frames["A3SS"]
    wild = [s for s in samples.loc[samples["status"] == se.WILD_TYPE, "sample_id"]
            if s in psi.columns]
    quantified = psi[wild].notna().sum(axis=1) >= min_wild_type
    universe = set(psi.index[quantified])
    baseline = psi.loc[quantified, wild].mean(axis=1)
    sets, universes = {}, {}
    carriers = samples[samples["status"] == se.CARRIER]
    for residue, rows in carriers.groupby("residue"):
        ids = [s for s in rows["sample_id"] if s in psi.columns]
        if not ids:
            continue
        difference = (psi.loc[quantified, ids].mean(axis=1) - baseline).abs()
        name = f"{residue}, {se.UVEAL}"
        sets[(name, "A3SS")] = set(difference.index[difference >= min_delta])
        universes[(name, "A3SS")] = universe
    return sets, universes


def cll_sets(events_path, candidate_universe):
    """The CLL K700E call set keyed against the classes; no universe."""
    table = pd.read_table(events_path)
    sets = defaultdict(set)
    for _row, klass, key in se.cll_event_keys(table, candidate_universe):
        sets[(f"K700E, {se.CLL}", klass)].add(key)
    return dict(sets), {}


def pair_kind(kinds, first, second):
    if kinds[first] == kinds[second] == COHORT:
        return "cohort against cohort"
    if kinds[first] == kinds[second] == EDITS:
        return "edit against edit"
    return "edit against cohort"


def pair_row(klass, first, second, sets, universes, kinds):
    """One comparison inside the intersection of the two universes."""
    universe_a = universes.get(first)
    universe_b = universes.get(second)
    if universe_a is None and universe_b is None:
        return None
    universe = universe_a & universe_b if universe_a is not None and universe_b is not None \
        else (universe_a if universe_a is not None else universe_b)
    a = sets[first] & universe
    b = sets[second] & universe
    shared = len(a & b)
    union = len(a | b)
    smaller = min(len(a), len(b))
    expected = len(a) * len(b) / len(universe) if universe else float("nan")
    return {"class": klass, "a": first, "b": second,
            "kind": pair_kind(kinds, first, second), "universe": len(universe),
            "n_a": len(a), "n_b": len(b), "n_shared": shared,
            "expected": round(expected, 3),
            "fold": round(shared / expected, 3) if expected else float("nan"),
            "jaccard": round(shared / union, 4) if union else float("nan"),
            "overlap_coefficient": round(shared / smaller, 4) if smaller else float("nan"),
            "p_hypergeometric": hypergeometric_tail(len(universe), len(a), len(b), shared)
            if universe else float("nan")}


def sets_per_class(sets, universes, kinds, classes, min_events):
    """Sets of each class with at least min_events, plus the pooled edits."""
    by_class = {}
    for klass in classes:
        members = {name: keys for (name, name_class), keys in sets.items()
                   if name_class == klass and len(keys) >= min_events}
        if len(members) < 2:
            print(f"{klass}: fewer than two sets of {min_events} events or more")
            continue
        universe_of = {name: universes.get((name, klass)) for name in members}
        ours = [name for name in members if kinds[name] == EDITS]
        if ours:
            members[POOLED] = set().union(*(members[n] for n in ours))
            universe_of[POOLED] = set().union(*(universe_of[n] for n in ours))
        by_class[klass] = (members, universe_of)
    if len(by_class) > 1:
        by_class[JOINT] = joint_sets(by_class, sets, universes, kinds)
    return by_class


def joint_sets(by_class, sets, universes, kinds):
    """The sets that enter any class, each pooled over every class.

    A set and its universe take every class, including the classes where the
    set was too small to enter. Otherwise an edit with few calls in a class
    loses that class's universe, and a cohort is counted over a different
    universe against each edit.
    """
    classes = list(by_class)
    names = set().union(*(members for members, _ in by_class.values())) - {POOLED}
    members, universe_of = {}, {}
    for name in names:
        members[name] = set().union(*(sets.get((name, k), set()) for k in classes))
        known = [universes[(name, k)] for k in classes if (name, k) in universes]
        universe_of[name] = set().union(*known) if known else None
    ours = [name for name in members if kinds[name] == EDITS]
    if ours:
        members[POOLED] = set().union(*(members[n] for n in ours))
        universe_of[POOLED] = set().union(*(universe_of[n] for n in ours
                                            if universe_of[n] is not None))
    return members, universe_of


def class_rows(klass, members, universe_of, kinds):
    names = list(members)
    for index, first in enumerate(names):
        for second in names[index + 1:]:
            if POOLED in (first, second) and kinds[first] == kinds[second] == EDITS:
                continue
            row = pair_row(klass, first, second, members, universe_of, kinds)
            if row is not None:
                yield row


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--event-stats", default="")
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, required=True)
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    parser.add_argument("--background", required=True)
    parser.add_argument("--spladder", nargs="*", default=[],
                        help="moved event tables, one per cohort")
    parser.add_argument("--spladder-universes", nargs="*", default=[])
    parser.add_argument("--uveal-pairs", required=True)
    parser.add_argument("--uveal-usage", required=True)
    parser.add_argument("--sdrf", required=True)
    parser.add_argument("--wild-type", required=True)
    parser.add_argument("--uveal-min-reads", type=int, default=10)
    parser.add_argument("--uveal-min-delta", type=float, default=0.1)
    parser.add_argument("--uveal-min-wild-type", type=int, default=10)
    parser.add_argument("--cll-events", required=True)
    parser.add_argument("--classes", default="A3SS,A5SS,SE,RI")
    parser.add_argument("--min-events", type=int, default=5,
                        help="a set smaller than this is left out of its class")
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--sets-output", required=True)
    parser.add_argument("--members-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    classes = [c for c in args.classes.split(",") if c]
    thresholds = {"fdr": args.fdr, "min_delta_psi": args.min_delta_psi,
                  "min_reads": args.min_reads_per_replicate}
    stats = rt.read_event_stats(args.event_stats)
    keys_filter = None if stats is None else rt.variable_events(
        stats, args.psi_floor, args.min_mean_reads)

    sets, universes = our_sets(args.mats, thresholds, keys_filter, args.background)
    kinds = {name: EDITS for name, _ in sets}
    for loader in (
            lambda: spladder_sets(args.spladder, args.spladder_universes),
            lambda: uveal_sets(args.uveal_pairs, args.uveal_usage, args.sdrf,
                               args.wild_type, args.uveal_min_reads,
                               args.uveal_min_delta, args.uveal_min_wild_type),
            lambda: cll_sets(args.cll_events, {
                klass: set().union(*(u for (n, k), u in universes.items() if k == klass))
                for klass in classes})):
        more_sets, more_universes = loader()
        sets.update(more_sets)
        universes.update(more_universes)
        for name, _ in more_sets:
            kinds[name] = COHORT
    kinds[POOLED] = EDITS

    by_class = sets_per_class(sets, universes, kinds, classes, args.min_events)
    if not by_class:
        raise SystemExit("no class has two sets with enough events")
    rows = []
    for klass, (members, universe_of) in by_class.items():
        rows.extend(class_rows(klass, members, universe_of, kinds))

    with open(args.pairs_output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PAIR_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with open(args.sets_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(SET_COLUMNS)
        for klass, (members, universe_of) in by_class.items():
            for name, keys in members.items():
                universe = universe_of.get(name)
                writer.writerow([klass, name, kinds[name], len(keys),
                                 len(universe) if universe is not None else ""])
    with open(args.members_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(MEMBER_COLUMNS)
        for klass, (members, _) in by_class.items():
            if klass == JOINT:
                continue
            for name, keys in members.items():
                for key in sorted(keys):
                    writer.writerow([klass, name, key])

    print(f"{sum(len(m) for m, _ in by_class.values())} sets over "
          f"{len(by_class)} classes, {len(rows)} pairs")
    for row in sorted(rows, key=lambda r: r["p_hypergeometric"])[:12]:
        print(f"  {row['class']:5s} {row['a']:22s} {row['b']:22s} shared "
              f"{row['n_shared']:4d} expected {row['expected']:7.2f} "
              f"p {row['p_hypergeometric']:.2e}")


if __name__ == "__main__":
    main()
