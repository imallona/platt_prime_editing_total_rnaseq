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

    rmats_order = tested[(tested["FDR"] < fdr)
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    parser.add_argument("--event-stats")
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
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
