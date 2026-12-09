import argparse
from pathlib import Path

import pandas as pd

import rmats_tables as rt

SITE_COLUMNS = [
    "contrast", "event_id", "gene_id", "gene_symbol", "chrom", "strand",
    "long_acceptor", "short_acceptor", "shift_nt", "delta_psi", "fdr",
    "informative_reads", "gained", "role", "acceptor", "window_start",
    "window_end", "name",
]

GAINED_LONG = "long"
GAINED_SHORT = "short"


def acceptor_anchor(table, which):
    plus = table["strand"] == "+"
    if which == GAINED_LONG:
        start, end = table["longExonStart_0base"], table["longExonEnd"]
    else:
        start, end = table["shortES"], table["shortEE"]
    return start.where(plus, end - 1)


def gained_form(table):
    return pd.Series(
        [GAINED_LONG if d > 0 else GAINED_SHORT
         for d in table["IncLevelDifference"]], index=table.index)


def acceptor_shift(table):
    plus = table["strand"] == "+"
    return (table["shortES"] - table["longExonStart_0base"]).where(
        plus, table["longExonEnd"] - table["shortEE"])


def window_bounds(anchor, strand, upstream, downstream):
    plus = strand == "+"
    start = (anchor - upstream).where(plus, anchor - downstream + 1)
    end = (anchor + downstream).where(plus, anchor + upstream + 1)
    return start, end


def select(table, min_shift, max_shift):
    kept = table[table["IncLevelDifference"] > 0].copy()
    shift = acceptor_shift(kept)
    return kept[(shift >= min_shift) & (shift <= max_shift)]


def sites(table, contrast, upstream, downstream):
    frames = []
    for role, which in (("cryptic", GAINED_LONG), ("canonical", GAINED_SHORT)):
        anchor = acceptor_anchor(table, which)
        start, end = window_bounds(anchor, table["strand"], upstream, downstream)
        frames.append(pd.DataFrame({
            "contrast": contrast,
            "event_id": table["ID"].astype(str),
            "gene_id": table["GeneID"],
            "gene_symbol": table["geneSymbol"],
            "chrom": table["chr"],
            "strand": table["strand"],
            "long_acceptor": acceptor_anchor(table, GAINED_LONG),
            "short_acceptor": acceptor_anchor(table, GAINED_SHORT),
            "shift_nt": acceptor_shift(table),
            "delta_psi": table["IncLevelDifference"],
            "fdr": table["refiltered_fdr"],
            "informative_reads": table["informative"],
            "gained": gained_form(table),
            "role": role,
            "acceptor": anchor,
            "window_start": start,
            "window_end": end,
        }))
    out = pd.concat(frames, ignore_index=True)
    out["name"] = (out["contrast"] + "|" + out["event_id"] + "|" + out["role"])
    return out[SITE_COLUMNS]


def background(table, called_ids, upstream, downstream, contrast, limit, seed):
    rest = table[~table["ID"].astype(str).isin(called_ids)]
    if len(rest) > limit:
        rest = rest.sample(limit, random_state=seed)
    rest = rest.assign(refiltered_fdr=pd.NA)
    out = sites(rest, contrast, upstream, downstream)
    out["role"] = "background_" + out["role"]
    out["name"] = out["contrast"] + "|" + out["event_id"] + "|" + out["role"]
    return out


def bed(frame):
    return frame.assign(score=0)[
        ["chrom", "window_start", "window_end", "name", "score", "strand"]]


FUNNEL_COLUMNS = ["contrast", "tested", "interpretable", "called", "upstream",
                  "in_window"]


def funnel_row(contrast, table, interpretable, called, upstream, in_window):
    return {
        "contrast": contrast,
        "tested": len(table),
        "interpretable": len(interpretable),
        "called": len(called),
        "upstream": len(upstream),
        "in_window": len(in_window),
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--event-stats", required=True)
    parser.add_argument("--sites", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--funnel")
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, required=True)
    parser.add_argument("--psi-floor", type=float, required=True)
    parser.add_argument("--min-mean-reads", type=float, required=True)
    parser.add_argument("--min-shift", type=int, default=10)
    parser.add_argument("--max-shift", type=int, default=30)
    parser.add_argument("--upstream", type=int, default=50)
    parser.add_argument("--downstream", type=int, default=5)
    parser.add_argument("--background-per-contrast", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    stats = rt.read_event_stats(args.event_stats)
    keys = rt.variable_events(stats, args.psi_floor, args.min_mean_reads)

    frames = []
    funnel = []
    for path in args.mats:
        contrast = rt.parse_path(path)["contrast"]
        table = rt.read_mats(path)
        called = rt.called(table, args.fdr, args.min_delta_psi,
                           args.min_reads_per_replicate, keys)
        upstream = called[gained_form(called) == "short"] if len(called) \
            else called
        early = select(called, args.min_shift, args.max_shift)
        if not early.empty:
            frames.append(sites(early, contrast, args.upstream, args.downstream))
        tested = rt.interpretable(table, args.min_reads_per_replicate, keys)
        funnel.append(funnel_row(contrast, table, tested, called, upstream,
                                 early))
        tested = tested[acceptor_shift(tested).between(args.min_shift,
                                                       args.max_shift)]
        if not tested.empty:
            frames.append(background(
                tested, set(early["ID"].astype(str)), args.upstream,
                args.downstream, contrast, args.background_per_contrast,
                args.seed))

    out = (pd.concat(frames, ignore_index=True) if frames
           else pd.DataFrame(columns=SITE_COLUMNS))
    out = out[out["window_start"] >= 0]
    Path(args.sites).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.sites, sep="\t", index=False)
    bed(out).to_csv(args.bed, sep="\t", index=False, header=False)
    if args.funnel:
        pd.DataFrame(funnel, columns=FUNNEL_COLUMNS).to_csv(
            args.funnel, sep="\t", index=False)
    print(f"{len(out)} windows over "
          f"{out['contrast'].nunique() if len(out) else 0} contrasts")


if __name__ == "__main__":
    main()
