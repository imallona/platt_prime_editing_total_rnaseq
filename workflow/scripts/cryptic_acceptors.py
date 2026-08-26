"""A3SS events where the gained acceptor sits upstream of the canonical one.

Alsafadi et al. 2016 (Nat Commun 7:10615) placed the SF3B1 cryptic 3' splice
site 10 to 30 nt into the intron, reached through a different branch point.
rMATS gives the pair of acceptors without saying which one gained usage or how
far apart they are, so both are derived here.

Writes one row per event and a BED of windows around each acceptor for bedtools
getfasta -s. The window is anchored on the first exonic base, so the acceptor AG
lands at the same offset in every row.
"""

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

# rMATS scores A3SS by inclusion of the long exon, so a positive difference is
# the upstream acceptor gaining usage in the test group.
GAINED_LONG = "long"
GAINED_SHORT = "short"


def acceptor_anchor(table, which):
    """The first exonic base of one A3SS form, 0-based, in transcript order.

    On the plus strand that is the exon start; on the minus strand the exon end
    minus one, because the transcript reads the exon from its high coordinate.
    """
    plus = table["strand"] == "+"
    if which == GAINED_LONG:
        start, end = table["longExonStart_0base"], table["longExonEnd"]
    else:
        start, end = table["shortES"], table["shortEE"]
    return start.where(plus, end - 1)


def gained_form(table):
    """Which A3SS form gained usage, per row, from the sign of the difference."""
    return pd.Series(
        [GAINED_LONG if d > 0 else GAINED_SHORT
         for d in table["IncLevelDifference"]], index=table.index)


def acceptor_shift(table):
    """Distance between the two acceptors, in nucleotides, always positive."""
    plus = table["strand"] == "+"
    return (table["shortES"] - table["longExonStart_0base"]).where(
        plus, table["longExonEnd"] - table["shortEE"])


def window_bounds(anchor, strand, upstream, downstream):
    """Genomic half-open window around an anchor, in transcript orientation.

    Upstream means into the intron, so it is the low side on the plus strand
    and the high side on the minus strand. bedtools getfasta -s reverse
    complements the minus strand entries, which puts the acceptor AG at
    offsets upstream-2 and upstream-1 of every returned sequence.
    """
    plus = strand == "+"
    start = (anchor - upstream).where(plus, anchor - downstream + 1)
    end = (anchor + downstream).where(plus, anchor + upstream + 1)
    return start, end


def select(table, min_shift, max_shift):
    """Called events whose gained acceptor is the upstream one, in the window.

    A shift of several hundred nucleotides is an alternative first or internal
    exon, so events outside the window are excluded as a different phenotype.
    """
    kept = table[table["IncLevelDifference"] > 0].copy()
    shift = acceptor_shift(kept)
    return kept[(shift >= min_shift) & (shift <= max_shift)]


def sites(table, contrast, upstream, downstream):
    """Both acceptors of every event, as rows ready for BED output.

    The canonical acceptor is kept so the report can compare it against the
    cryptic one. A logo of 3' splice sites looks alike whatever the biology, so
    the two have to be read side by side.
    """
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
    """Acceptors of tested events that were not selected, as the null.

    Same tables and same filters as the selected set. It is not a set of
    uncalled events: an event called with the downstream acceptor gaining is
    tested, called, and still here, because it is a different phenotype rather
    than a negative. Capped because a contrast tests tens of thousands of events
    and the base frequencies settle on far fewer.
    """
    rest = table[~table["ID"].astype(str).isin(called_ids)]
    if len(rest) > limit:
        rest = rest.sample(limit, random_state=seed)
    rest = rest.assign(refiltered_fdr=pd.NA)
    out = sites(rest, contrast, upstream, downstream)
    out["role"] = "background_" + out["role"]
    out["name"] = out["contrast"] + "|" + out["event_id"] + "|" + out["role"]
    return out


def bed(frame):
    """The six BED columns bedtools getfasta needs, score left at zero."""
    return frame.assign(score=0)[
        ["chrom", "window_start", "window_end", "name", "score", "strand"]]


FUNNEL_COLUMNS = ["contrast", "tested", "interpretable", "called", "upstream",
                  "in_window"]


def funnel_row(contrast, table, interpretable, called, upstream, in_window):
    """How many A3SS events survive each step, for one contrast.

    The counts a reader needs to see why an edit has a dozen windows: the
    reduction is at the calling step, not at the cryptic filters.
    """
    return {
        "contrast": contrast,
        "tested": len(table),
        "interpretable": len(interpretable),
        "called": len(called),
        "upstream": len(upstream),
        "in_window": len(in_window),
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True,
                        help="A3SS.MATS.JC.txt, one per contrast")
    parser.add_argument("--event-stats", required=True)
    parser.add_argument("--sites", required=True, help="output table")
    parser.add_argument("--bed", required=True, help="output windows")
    parser.add_argument("--funnel", help="output counts per selection step")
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
    # A window running off the start of a contig cannot be extracted and would
    # come back short, which shifts every offset in that row.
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
