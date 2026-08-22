"""Choose the events to draw as sashimi plots, and write them in MATS format.

Two sources. The literature set is every event rMATS called in a gene from
literature_genes.tsv, the positive control: a gene reported as misspliced in
SF3B1 mutants either moves here or it does not. The discovery set is the --top
events by |dPSI| among the rest, taken across all five classes of a contrast
rather than within each, so a contrast whose signal is all A3SS does not also
get its two weakest SE events drawn.

rmats2sashimiplot reads one rMATS output file per event class, so the output is
one file per class holding the rows chosen for it. A class with nothing chosen
gets a header-only file, which the plotting rule skips.
"""

import argparse
from pathlib import Path

import pandas as pd
import rmats_tables as rt

REPORTED_COLUMNS = ["event", "GeneID", "geneSymbol", "chr", "strand",
                    "IncLevelDifference", "refiltered_fdr", "informative",
                    "reason"]


def literature_symbols(path):
    """Symbols from literature_genes.tsv, the copy resolved against GENCODE.

    gencode_symbol rather than the name in the lab csv, which spells two genes
    the way an older annotation did; rMATS writes GENCODE names.
    """
    table = pd.read_table(path)
    if "gencode_symbol" not in table.columns:
        raise SystemExit(f"{path} has no gencode_symbol column; found "
                         f"{sorted(table.columns)}")
    return {str(v).strip().upper() for v in table["gencode_symbol"]
            if str(v).strip() and str(v) != "nan"}


def chosen(called, symbols, top):
    """Literature hits, then the strongest of the rest across every class.

    An event in a literature gene is kept whatever its rank, so the positive
    control set is drawn in full. The reason column records which route put an
    event on the list.
    """
    called = called.assign(
        reason=[("literature" if str(g).upper() in symbols else "top effect")
                for g in called["geneSymbol"]])
    literature = called[called["reason"] == "literature"]
    rest = called[called["reason"] == "top effect"]
    rest = rest.reindex(
        rest["IncLevelDifference"].abs().sort_values(ascending=False).index)
    return pd.concat([literature, rest.head(top)], ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True,
                        help="the <event>.MATS.JC.txt files of one contrast")
    parser.add_argument("--literature", required=True)
    parser.add_argument("--event-stats")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--top", type=int, default=2,
                        help="strongest events by |dPSI| beyond the literature "
                             "set, per contrast across all classes")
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
        # rmats2sashimiplot parses by column position, so the file carries the
        # columns rMATS wrote and nothing added here.
        columns = [c for c in table.columns
                   if c not in ("informative", "refiltered_fdr", "reason",
                                "event")]
        # The rows come from the class table rather than from picked. The
        # classes name their coordinate columns differently, so concatenating
        # them leaves NaN wherever a class lacks another's columns and turns
        # the coordinates it does have into floats. rmats2sashimiplot calls
        # int() on those fields and stops at "64503429.0".
        chosen_ids = picked.loc[picked["event"] == event, "ID"]
        rows = table.set_index("ID").reindex(chosen_ids).reset_index()
        rows[columns].to_csv(outdir / f"{event}.txt", sep="\t", index=False)

    picked[REPORTED_COLUMNS].to_csv(outdir / "chosen.tsv", sep="\t", index=False)
    print(f"{len(picked)} events, {(picked['reason'] == 'literature').sum()} "
          f"from the literature set, over "
          f"{picked['event'].nunique() if len(picked) else 0} classes")


if __name__ == "__main__":
    main()
