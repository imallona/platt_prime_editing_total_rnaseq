"""Significant rMATS events with their gene, and the genes that could be tested.

The events are the ones collect_rmats.py counts: the same shared filter, the
same coverage rule and the same recomputed FDR, taken from rmats_tables.py. The
tested table lists, per contrast and gene, how many events survived the filters
before the test, so a gene without a significant event can be told apart from a
gene that was never testable. ADR 0039.
"""

import argparse
from pathlib import Path

import pandas as pd
import rmats_tables as rt

EVENT_COLUMNS = ["read_set", "contrast", "event", "key", "event_id", "gene_id", "gene_name",
                 "delta_psi", "refiltered_fdr", "informative"]


def one_table(path, fdr, min_delta_psi, min_reads, keys):
    labels = rt.parse_path(path)
    table = rt.read_mats(path)
    kept = rt.interpretable(table, min_reads, keys)
    hit = rt.called(table, fdr, min_delta_psi, min_reads, keys)
    events = pd.DataFrame({
        **labels,
        "key": rt.event_key(hit).values,
        "event_id": hit["ID"].values,
        "gene_id": hit["GeneID"].values,
        "gene_name": hit["geneSymbol"].values,
        "delta_psi": hit["IncLevelDifference"].values,
        "refiltered_fdr": hit["refiltered_fdr"].values,
        "informative": hit["informative"].values,
    }, columns=EVENT_COLUMNS)
    tested = (kept.groupby("GeneID").size().rename("n_interpretable")
              .reset_index().rename(columns={"GeneID": "gene_id"}))
    for name, value in labels.items():
        tested[name] = value
    return events, tested


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--events-output", required=True)
    parser.add_argument("--tested-output", required=True)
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

    parts = [one_table(path, args.fdr, args.min_delta_psi,
                       args.min_reads_per_replicate, keys) for path in args.mats]
    if not parts:
        raise SystemExit("no rMATS tables given")
    events = pd.concat([events for events, _ in parts], ignore_index=True)
    tested = pd.concat([tested for _, tested in parts], ignore_index=True)
    tested = tested[["read_set", "contrast", "event", "gene_id", "n_interpretable"]]

    for path, table in ((args.events_output, events), (args.tested_output, tested)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(path, sep="\t", index=False)
    print(f"{len(events)} significant events over {events['contrast'].nunique()} "
          f"contrasts; {tested['gene_id'].nunique()} testable genes")


if __name__ == "__main__":
    main()
