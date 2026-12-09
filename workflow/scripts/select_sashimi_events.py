import argparse
from pathlib import Path

import pandas as pd
import rmats_tables as rt

REPORTED_COLUMNS = ["event", "GeneID", "geneSymbol", "chr", "strand",
                    "IncLevelDifference", "refiltered_fdr", "informative",
                    "reason"]


def literature_symbols(path):
    table = pd.read_table(path)
    if "gencode_symbol" not in table.columns:
        raise SystemExit(f"{path} has no gencode_symbol column; found "
                         f"{sorted(table.columns)}")
    return {str(v).strip().upper() for v in table["gencode_symbol"]
            if str(v).strip() and str(v) != "nan"}


def chosen(called, symbols, top):
    called = called.assign(
        reason=[("literature" if str(g).upper() in symbols else "top effect")
                for g in called["geneSymbol"]])
    literature = called[called["reason"] == "literature"]
    rest = called[called["reason"] == "top effect"]
    rest = rest.reindex(
        rest["IncLevelDifference"].abs().sort_values(ascending=False).index)
    return pd.concat([literature, rest.head(top)], ignore_index=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--literature", required=True)
    parser.add_argument("--event-stats")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--top", type=int, default=2)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    args = parser.parse_args()

    stats = rt.read_event_stats(args.event_stats)
    keys = None if stats is None else rt.variable_events(
        stats, args.psi_floor, args.min_mean_reads)

    tables, called = {}, []
    for path in args.mats:
        event = rt.parse_path(path)["event"]
        tables[event] = rt.read_mats(path)
        hit = rt.called(tables[event], args.fdr, args.min_delta_psi,
                        args.min_reads_per_replicate, keys)
        called.append(hit.assign(event=event))

    picked = chosen(pd.concat(called, ignore_index=True),
                    literature_symbols(args.literature), args.top)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for event, table in tables.items():
        columns = [c for c in table.columns
                   if c not in ("informative", "refiltered_fdr", "reason",
                                "event")]
        chosen_ids = picked.loc[picked["event"] == event, "ID"]
        rows = table.set_index("ID").reindex(chosen_ids).reset_index()
        rows[columns].to_csv(outdir / f"{event}.txt", sep="\t", index=False)

    picked[REPORTED_COLUMNS].to_csv(outdir / "chosen.tsv", sep="\t", index=False)
    print(f"{len(picked)} events, {(picked['reason'] == 'literature').sum()} "
          f"from the literature set, over "
          f"{picked['event'].nunique() if len(picked) else 0} classes")


if __name__ == "__main__":
    main()
