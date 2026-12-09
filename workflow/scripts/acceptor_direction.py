import argparse

import pandas as pd

import cryptic_acceptors as ca
import junction_stats as js
import rmats_tables as rt

UPSTREAM = "upstream"
DOWNSTREAM = "downstream"


def annotated_acceptors(gtf_path):
    _, introns, _ = js.annotated_introns(gtf_path)
    out = set()
    for chrom, start, end, strand in introns:
        out.add((chrom, strand, end if strand == "+" else start - 2))
    return out


def gained_and_lost(table):
    upstream = table["IncLevelDifference"] > 0
    long_anchor = ca.acceptor_anchor(table, ca.GAINED_LONG)
    short_anchor = ca.acceptor_anchor(table, ca.GAINED_SHORT)
    gained = long_anchor.where(upstream, short_anchor)
    lost = short_anchor.where(upstream, long_anchor)
    return gained, lost


EVENT_COLUMNS = ["contrast", "event_id", "gene_symbol", "chrom", "strand",
                 "direction", "shift_nt", "in_window", "delta_psi", "fdr",
                 "gained_acceptor", "gained_annotated", "lost_acceptor",
                 "lost_annotated"]


def event_table(table, contrast, annotated, min_shift, max_shift):
    gained, lost = gained_and_lost(table)
    shift = ca.acceptor_shift(table)
    keys = list(zip(table["chr"], table["strand"], strict=True))
    return pd.DataFrame({
        "contrast": contrast,
        "event_id": table["ID"].astype(str),
        "gene_symbol": table["geneSymbol"],
        "chrom": table["chr"],
        "strand": table["strand"],
        "direction": [UPSTREAM if d > 0 else DOWNSTREAM
                      for d in table["IncLevelDifference"]],
        "shift_nt": shift.astype(int),
        "in_window": (shift >= min_shift) & (shift <= max_shift),
        "delta_psi": table["IncLevelDifference"],
        "fdr": table["refiltered_fdr"],
        "gained_acceptor": gained.astype(int),
        "gained_annotated": [(c, s, a) in annotated
                             for (c, s), a in zip(keys, gained, strict=True)],
        "lost_acceptor": lost.astype(int),
        "lost_annotated": [(c, s, a) in annotated
                           for (c, s), a in zip(keys, lost, strict=True)],
    }, columns=EVENT_COLUMNS)


OFFSETS = range(-3, 4)


def offset_modes(events, annotated):
    out = {}
    for strand, frame in events.groupby("strand"):
        keys = list(zip(frame["chrom"], frame["lost_acceptor"], strict=True))
        hits = {offset: sum((chrom, strand, anchor + offset) in annotated
                            for chrom, anchor in keys)
                for offset in OFFSETS}
        best = max(hits, key=hits.get)
        runner_up = max(v for k, v in hits.items() if k != best)
        out[strand] = {"best": best, "hits": hits[best],
                       "runner_up": runner_up, "sites": len(frame)}
    return out


SUMMARY_COLUMNS = ["contrast", "called", "upstream", "downstream",
                   "window_upstream", "window_downstream",
                   "window_upstream_novel", "window_downstream_novel",
                   "lost_annotated_fraction"]


def summary_table(events):
    rows = []
    for contrast, frame in events.groupby("contrast", sort=True):
        window = frame[frame["in_window"]]
        up = frame["direction"] == UPSTREAM
        window_up = window["direction"] == UPSTREAM
        rows.append({
            "contrast": contrast,
            "called": len(frame),
            "upstream": int(up.sum()),
            "downstream": int((~up).sum()),
            "window_upstream": int(window_up.sum()),
            "window_downstream": int((~window_up).sum()),
            "window_upstream_novel":
                int((window_up & ~window["gained_annotated"]).sum()),
            "window_downstream_novel":
                int((~window_up & ~window["gained_annotated"]).sum()),
            "lost_annotated_fraction":
                float(frame["lost_annotated"].mean()) if len(frame) else float("nan"),
        })
    return pd.DataFrame(rows, columns=SUMMARY_COLUMNS)


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--events-output", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    parser.add_argument("--event-stats", default="")
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    parser.add_argument("--min-shift", type=int, default=10)
    parser.add_argument("--max-shift", type=int, default=30)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    stats = rt.read_event_stats(args.event_stats)
    keys = None if stats is None else set(
        rt.variable_events(stats, args.psi_floor, args.min_mean_reads))
    annotated = annotated_acceptors(args.gtf)

    frames = []
    for path in args.mats:
        parsed = rt.parse_path(path)
        if parsed["event"] != "A3SS":
            raise SystemExit(f"{path} is not an A3SS table")
        hit = rt.called(rt.read_mats(path), args.fdr, args.min_delta_psi,
                        args.min_reads_per_replicate, keys)
        frames.append(event_table(hit, parsed["contrast"], annotated,
                                  args.min_shift, args.max_shift))
    events = pd.concat(frames, ignore_index=True).astype(
        {"in_window": bool, "gained_annotated": bool, "lost_annotated": bool})
    summary = summary_table(events)

    for strand, mode in sorted(offset_modes(events, annotated).items()):
        print(f"strand {strand}: lost acceptors on the annotation at offset "
              f"{mode['best']:+d}, {mode['hits']} of {mode['sites']}, next "
              f"best offset {mode['runner_up']}")
        if mode["best"] != 0 or mode["hits"] <= 2 * mode["runner_up"]:
            raise SystemExit(
                f"on the {strand} strand the lost acceptors match the "
                f"annotation best at offset {mode['best']:+d}, not 0. The GTF "
                "and rMATS coordinates do not agree; check annotated_acceptors "
                "against acceptor_anchor.")

    events.to_csv(args.events_output, sep="\t", index=False)
    summary.to_csv(args.summary_output, sep="\t", index=False)
    print(f"{len(events)} called A3SS events over {len(summary)} contrasts, "
          f"{int(events['in_window'].sum())} in the {args.min_shift} to "
          f"{args.max_shift} nt window")
    for row in summary.itertuples():
        print(f"{row.contrast}: window upstream {row.window_upstream} "
              f"({row.window_upstream_novel} novel), downstream "
              f"{row.window_downstream} ({row.window_downstream_novel} novel)")


if __name__ == "__main__":
    main()
