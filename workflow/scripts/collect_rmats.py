"""Count significant rMATS events per class, per contrast, per read set.

An event counts when it is in the shared set --event-stats and the two filter
thresholds leave, carries at least --min-reads-per-replicate informative reads
in every replicate of both groups, and then clears the recomputed FDR and the
deltaPSI threshold. rmats_tables.py holds the rules; ADR 0007 and ADR 0008 hold
the reasons.

Paths are results/splicing/rmats/<read_set>/<contrast>/<event>.MATS.JC.txt, and
the read set, contrast and event class are taken from them.

The two read sets are the same comparison run on all reads and on the 125 nt
reads alone. Their counts disagreeing is the read length effect showing up,
which rMATS cannot carry as a covariate.
"""

import argparse
from pathlib import Path

import pandas as pd
import rmats_tables as rt


def count_events(path, fdr, min_delta_psi, min_reads, keys):
    table = rt.read_mats(path)
    tested = table.dropna(subset=rt.REQUIRED_COLUMNS)
    supported = tested[tested["informative"] >= min_reads]
    kept = rt.interpretable(table, min_reads, keys)
    hit = rt.called(table, fdr, min_delta_psi, min_reads, keys)

    # What selecting on the rMATS FDR before filtering would have called. Kept
    # as the size of the ordering fault, not as a result. ADR 0008.
    rmats_order = tested[(tested["FDR"] <= fdr)
                         & (tested["IncLevelDifference"].abs() >= min_delta_psi)]
    return {
        "n_events": len(table),
        "n_tested": len(tested),
        "n_supported": len(supported),
        "n_interpretable": len(kept),
        "n_significant": len(hit),
        "n_significant_rmats_order": len(rmats_order),
        "n_more_inclusion": int((hit["IncLevelDifference"] > 0).sum()),
        "n_less_inclusion": int((hit["IncLevelDifference"] < 0).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    parser.add_argument("--event-stats",
                        help="rmats_event_stats.py output. Without it no shared "
                             "filter is applied and each contrast corrects "
                             "across whatever it could count")
    parser.add_argument("--psi-floor", type=float, default=0.0,
                        help="drop events whose PSI stays below this in every "
                             "library, or above 1 minus it in every library")
    parser.add_argument("--min-mean-reads", type=float, default=0.0,
                        help="drop events below this mean coverage over all "
                             "libraries")
    args = parser.parse_args()

    stats = rt.read_event_stats(args.event_stats)
    keys = None if stats is None else rt.variable_events(
        stats, args.psi_floor, args.min_mean_reads)

    rows = [
        rt.parse_path(path)
        | count_events(path, args.fdr, args.min_delta_psi,
                       args.min_reads_per_replicate, keys)
        for path in args.mats
    ]
    if not rows:
        raise SystemExit("no rMATS tables given")

    table = pd.DataFrame(rows).sort_values(["read_set", "contrast", "event"])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
