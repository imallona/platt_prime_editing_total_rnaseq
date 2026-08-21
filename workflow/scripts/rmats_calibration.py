"""Count rMATS calls over a grid of thresholds.

One row per read set, contrast, event class and threshold combination. The
control against control contrast is counted like any other, and the edit counts
are read against it. ADR 0007.

The three thresholds here are applied to tables rMATS has already written, so
they need no rerun. The fourth, --cstat, changes what rMATS computes and needs
one run per value; rmats_cstat_run does that for a subset.

The FDR is recomputed for every coverage and PSI threshold in the grid, because
each one leaves a different set of events to correct across. ADR 0008.
"""

import argparse
import itertools
from pathlib import Path

import pandas as pd
import rmats_tables as rt


def count_grid(path, fdrs, deltas, min_reads, psi_floors, key_sets):
    """Every threshold combination, one Benjamini-Hochberg pass per filtered set."""
    table = rt.read_mats(path)
    tested = table.dropna(subset=rt.REQUIRED_COLUMNS)

    rows = []
    for floor, psi_floor in itertools.product(min_reads, psi_floors):
        kept = rt.interpretable(table, floor, key_sets[psi_floor])
        adjusted = rt.benjamini_hochberg(kept["PValue"])
        delta = kept["IncLevelDifference"].abs().to_numpy()
        for one_fdr, one_delta in itertools.product(fdrs, deltas):
            rows.append({
                "fdr": one_fdr,
                "min_delta_psi": one_delta,
                "min_reads_per_replicate": floor,
                "psi_floor": psi_floor,
                "n_tested": len(tested),
                "n_supported": int((tested["informative"] >= floor).sum()),
                "n_interpretable": len(kept),
                "n_significant": int(((adjusted <= one_fdr)
                                      & (delta >= one_delta)).sum()),
            })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", nargs="+", type=float, required=True)
    parser.add_argument("--min-delta-psi", nargs="+", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", nargs="+", type=int,
                        required=True)
    parser.add_argument("--event-stats",
                        help="rmats_event_stats.py output, for the shared filter")
    parser.add_argument("--psi-floor", nargs="+", type=float, default=[0.0])
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    parser.add_argument("--cstat", type=float, default=None,
                        help="recorded in a column, for a sweep over rMATS runs")
    args = parser.parse_args()

    stats = rt.read_event_stats(args.event_stats)
    key_sets = {
        floor: None if stats is None else rt.variable_events(
            stats, floor, args.min_mean_reads)
        for floor in args.psi_floor
    }

    rows = []
    for path in args.mats:
        header = rt.parse_path(path)
        if args.cstat is not None:
            header["cstat"] = args.cstat
        rows += [
            header | counts
            for counts in count_grid(path, args.fdr, args.min_delta_psi,
                                     args.min_reads_per_replicate,
                                     args.psi_floor, key_sets)
        ]
    if not rows:
        raise SystemExit("no rMATS tables given")

    table = pd.DataFrame(rows).sort_values(
        [c for c in ["read_set", "cstat", "contrast", "event", "fdr",
                     "min_delta_psi", "min_reads_per_replicate", "psi_floor"]
         if c in rows[0]])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
