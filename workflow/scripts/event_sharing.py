"""How much of two edits' splicing event lists is the same event.

The UpSet panels show that most called events belong to one edit. What they do
not answer is whether the overlaps that do exist group the edits, so this writes
a distance between every pair.

Three numbers per pair, because none of them is honest alone.

`jaccard` is shared over union. It is bounded above by the ratio of the two set
sizes, so an edit calling 400 events and one calling 12 are far apart whatever
they share, and the edits here span that range. `size_bound` is that ceiling.

`overlap_coefficient` is shared over the smaller set, which drops the size bound
and asks how much of the smaller list the larger one contains.

The null draws each edit a set of **its own observed size** from the events of
that class the filters left interpretable, which is the set an edit could have
called. Size enters the null rather than being corrected out of the statistic,
so a pair is asked whether it shares more than two lists of those two sizes
would. The null does not know that a well covered event is callable in every
edit, so a pair sharing only the easy events still clears it.

Rarefying both sets to the smaller one is the wrong fix here and is not done:
cutting the 400 event edit to 12 discards the events that could have been
shared, so a small list fully contained in a large one comes out lower after
rarefaction than before.

Events are keyed on their coordinates, not the rMATS ID, which is renumbered per
run. The pooled set prefixes the class, so an A3SS and an SE cannot collide on
one coordinate string.
"""

import argparse
from collections import defaultdict

import numpy as np
import pandas as pd

import rmats_tables as rt

POOLED = "all"


def read_sets(paths, fdr, min_delta_psi, min_reads, keys):
    """Called and interpretable event keys, per event class and contrast."""
    called = defaultdict(lambda: defaultdict(set))
    universe = defaultdict(set)
    for path in paths:
        parsed = rt.parse_path(path)
        event_class, contrast = parsed["event"], parsed["contrast"]
        table = rt.read_mats(path)
        hit = set(rt.event_key(rt.called(table, fdr, min_delta_psi, min_reads,
                                         keys)))
        tested = set(rt.event_key(rt.interpretable(table, min_reads, keys)))
        called[event_class][contrast] |= hit
        universe[event_class] |= tested
        called[POOLED][contrast] |= {f"{event_class}:{key}" for key in hit}
        universe[POOLED] |= {f"{event_class}:{key}" for key in tested}
    return ({name: dict(by_contrast) for name, by_contrast in called.items()},
            dict(universe))


def jaccard(left, right):
    """Shared over union. Two empty sets are 0, not undefined."""
    union = len(left | right)
    return len(left & right) / union if union else 0.0


def overlap_coefficient(left, right):
    """Shared over the smaller set, so the size difference does not bound it."""
    smaller = min(len(left), len(right))
    return len(left & right) / smaller if smaller else 0.0


def _draw(values, size, generator):
    return set(generator.choice(values, size=min(size, len(values)),
                                replace=False))


def null_jaccard(universe, n_left, n_right, draws, generator):
    """Jaccard of two random sets of those sizes out of the tested events."""
    universe = np.array(sorted(universe))
    return np.array([jaccard(_draw(universe, n_left, generator),
                             _draw(universe, n_right, generator))
                     for _ in range(draws)])


def benjamini_hochberg(p_values):
    p_values = np.asarray(p_values, dtype=float)
    if not len(p_values):
        return p_values
    order = np.argsort(p_values)
    ranks = np.arange(1, len(p_values) + 1)
    scaled = p_values[order] * len(p_values) / ranks
    adjusted = np.minimum.accumulate(scaled[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return out


PAIR_COLUMNS = ["event", "edit_a", "edit_b", "n_a", "n_b", "n_shared",
                "jaccard", "size_bound", "overlap_coefficient",
                "null_mean", "null_q95", "p_value", "q_value"]

SET_COLUMNS = ["event", "edit", "n_events", "n_interpretable"]


def pair_table(sets, universe, event_class, draws, generator):
    """Every pair of edits once, observed against a same-size null."""
    edits = sorted(sets)
    rows = []
    for position, left in enumerate(edits):
        for right in edits[position + 1:]:
            value = jaccard(sets[left], sets[right])
            drawn = null_jaccard(universe, len(sets[left]), len(sets[right]),
                                 draws, generator)
            sizes = sorted((len(sets[left]), len(sets[right])))
            rows.append({
                "event": event_class,
                "edit_a": left,
                "edit_b": right,
                "n_a": len(sets[left]),
                "n_b": len(sets[right]),
                "n_shared": len(sets[left] & sets[right]),
                "jaccard": value,
                "size_bound": sizes[0] / sizes[1] if sizes[1] else 0.0,
                "overlap_coefficient": overlap_coefficient(sets[left],
                                                           sets[right]),
                "null_mean": float(drawn.mean()),
                "null_q95": float(np.quantile(drawn, 0.95)),
                "p_value": float((1 + (drawn >= value).sum())
                                 / (len(drawn) + 1)),
            })
    table = pd.DataFrame(rows)
    table["q_value"] = benjamini_hochberg(table["p_value"])
    return table[PAIR_COLUMNS]


def usable_sets(sets, min_events, background):
    """Edits over the floor, with the control's own calls taken out.

    The control against control contrast is not an edit. Its calls are what two
    populations with no SF3B1 change between them differ by, so they are
    subtracted rather than compared, the way
    splicing_event_overlaps_across_edits.Rmd does it.
    """
    controls = sets.get(background, set())
    out = {}
    for contrast, called in sets.items():
        if contrast == background:
            continue
        kept = called - controls
        if len(kept) >= min_events:
            out[contrast.split("_vs_")[0]] = kept
    return out


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--sets-output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    parser.add_argument("--event-stats", default="")
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    parser.add_argument("--background", default="chr10_vs_chr6a")
    parser.add_argument("--min-events", type=int, default=10)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260904)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    stats = rt.read_event_stats(args.event_stats)
    keys = None if stats is None else set(
        rt.variable_events(stats, args.psi_floor, args.min_mean_reads))

    called, universe = read_sets(args.mats, args.fdr, args.min_delta_psi,
                                 args.min_reads_per_replicate, keys)
    generator = np.random.default_rng(args.seed)
    pairs, sets_rows = [], []
    for event_class in sorted(called):
        usable = usable_sets(called[event_class], args.min_events,
                             args.background)
        if len(usable) < 2:
            print(f"{event_class}: {len(usable)} edits over "
                  f"{args.min_events} events, no pair")
            continue
        table = pair_table(usable, universe[event_class], event_class,
                           args.draws, generator)
        pairs.append(table)
        sets_rows += [{"event": event_class, "edit": edit,
                       "n_events": len(events),
                       "n_interpretable": len(universe[event_class])}
                      for edit, events in sorted(usable.items())]
        print(f"{event_class}: {len(usable)} edits, "
              f"jaccard {table['jaccard'].min():.3f} to "
              f"{table['jaccard'].max():.3f}, "
              f"{int((table['q_value'] <= 0.05).sum())} of {len(table)} pairs "
              "over the null")

    if not pairs:
        raise SystemExit("no event class has two edits over the floor")
    pd.concat(pairs, ignore_index=True).to_csv(args.pairs_output, sep="\t",
                                               index=False)
    pd.DataFrame(sets_rows, columns=SET_COLUMNS).to_csv(args.sets_output,
                                                        sep="\t", index=False)


if __name__ == "__main__":
    main()
