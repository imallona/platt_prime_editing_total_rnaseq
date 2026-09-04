"""Whether the competing acceptor readout and rMATS A3SS see the same sites.

Two ways of finding a shifted 3 prime splice site are in this workflow. rMATS
tests A3SS events, which are two acceptors sharing a donor inside its
transcriptome-derived event set, and reports a dPSI per event.
`junction_stats.py` reads the STAR SJ files directly and reports, for every pair
of acceptors sharing a donor, the share of the donor's reads the upstream one
took. The second finds pairs the first never tests; the first carries a test the
second does not have.

This counts the overlap on coordinates rather than arguing about it, in both
directions: how many of the acceptors rMATS called are in the junction level
table, and how many of the junction level pairs sit on an acceptor rMATS tested
as A3SS at all. The second is the one that says whether the junction level
readout adds anything.

The two coordinate conventions are measured, not assumed. STAR writes the first
and last intron base; rMATS writes the exon start 0-based and the exon end. The
constant relating them differs by strand, so the overlap is counted at every
offset in a small range and the one that matches most sites is reported with the
count. A convention that changed upstream shows as a shifted mode rather than as
a silent loss of every match.
"""

import argparse

import numpy as np
import pandas as pd

import cryptic_acceptors as ca
import rmats_tables as rt

OFFSETS = range(-3, 4)


def competing_pairs(path, min_shift, max_shift):
    """Distinct acceptor pairs whose minor site is in the shift window.

    One row per pair rather than per library: the question is which sites the
    two methods see, not how many reads took them.
    """
    table = pd.read_table(path, usecols=["chrom", "donor", "strand",
                                         "acceptor_major", "acceptor_minor",
                                         "offset_nt"])
    shift = table["offset_nt"].abs()
    kept = table[(table["offset_nt"] < 0) & (shift >= min_shift)
                 & (shift <= max_shift)]
    return kept.drop_duplicates(["chrom", "strand", "donor", "acceptor_minor"])


def rmats_acceptors(path, role):
    """The acceptors rMATS called, one row per contrast and site."""
    table = pd.read_table(path, usecols=["contrast", "chrom", "strand",
                                         "acceptor", "role", "shift_nt"])
    return table[table["role"] == role].drop_duplicates(
        ["contrast", "chrom", "strand", "acceptor"])


def matches_at(sites, pairs, offset):
    """Whether each rMATS acceptor has a junction level pair at that offset."""
    keys = set(zip(pairs["chrom"], pairs["strand"], pairs["acceptor_minor"],
                   strict=True))
    shifted = zip(sites["chrom"], sites["strand"], sites["acceptor"] + offset,
                  strict=True)
    return np.fromiter((key in keys for key in shifted), dtype=bool,
                       count=len(sites))


OFFSET_COLUMNS = ["strand", "offset", "matched", "sites"]


def offset_table(sites, pairs):
    """Matched sites at each candidate offset, per strand."""
    rows = []
    for strand, group in sites.groupby("strand"):
        strand_pairs = pairs[pairs["strand"] == strand]
        for offset in OFFSETS:
            rows.append({"strand": strand, "offset": offset,
                         "matched": int(matches_at(group, strand_pairs,
                                                   offset).sum()),
                         "sites": len(group)})
    return pd.DataFrame(rows, columns=OFFSET_COLUMNS)


def best_offsets(offsets):
    """The offset matching most sites per strand, and whether it is a mode.

    A tie, or a best offset matching no more than the next one, means the two
    tables do not describe the same sites and the counts below would be noise.
    """
    out = {}
    for strand, group in offsets.groupby("strand"):
        ranked = group.sort_values("matched", ascending=False)
        best = ranked.iloc[0]
        runner_up = ranked.iloc[1]["matched"] if len(ranked) > 1 else 0
        out[strand] = {"offset": int(best["offset"]),
                       "matched": int(best["matched"]),
                       "runner_up": int(runner_up)}
    return out


OVERLAP_COLUMNS = ["contrast", "sites", "matched", "fraction_matched"]


def overlap_table(sites, pairs, offsets):
    """Per contrast: rMATS acceptors, and how many the junction table also has."""
    matched = np.zeros(len(sites), dtype=bool)
    for strand, best in offsets.items():
        rows = (sites["strand"] == strand).to_numpy()
        matched[rows] = matches_at(sites[rows], pairs[pairs["strand"] == strand],
                                   best["offset"])
    counted = sites.assign(matched=matched)
    table = counted.groupby("contrast").agg(
        sites=("acceptor", "size"), matched=("matched", "sum")).reset_index()
    table["matched"] = table["matched"].astype(int)
    table["fraction_matched"] = table["matched"] / table["sites"]
    total = pd.DataFrame([{"contrast": "all contrasts",
                           "sites": len(counted),
                           "matched": int(matched.sum()),
                           "fraction_matched": float(matched.mean())}])
    return pd.concat([table, total], ignore_index=True)[OVERLAP_COLUMNS]


def tested_a3ss_acceptors(paths, min_reads):
    """Both acceptors of every A3SS event rMATS could test, one row per site.

    Interpretable rather than called: the question is what rMATS looked at, not
    what it found. The anchoring is cryptic_acceptors.py's, so the coordinates
    are the ones acceptor_sites.tsv carries.
    """
    frames = []
    for path in paths:
        table = rt.interpretable(rt.read_mats(path), min_reads)
        for which in (ca.GAINED_LONG, ca.GAINED_SHORT):
            frames.append(pd.DataFrame({
                "chrom": table["chr"], "strand": table["strand"],
                "acceptor": ca.acceptor_anchor(table, which)}))
    if not frames:
        return pd.DataFrame(columns=["chrom", "strand", "acceptor"])
    return pd.concat(frames, ignore_index=True).drop_duplicates()


def pairs_on_tested_acceptors(pairs, tested, offsets):
    """How many junction level pairs sit on an acceptor rMATS tested.

    The offsets are the ones measured against the called set, since both rMATS
    tables use one convention.
    """
    matched = np.zeros(len(pairs), dtype=bool)
    for strand, best in offsets.items():
        rows = (pairs["strand"] == strand).to_numpy()
        keys = set(zip(tested["chrom"], tested["strand"],
                       tested["acceptor"] + best["offset"], strict=True))
        matched[rows] = [key in keys for key in
                         zip(pairs.loc[rows, "chrom"],
                             pairs.loc[rows, "strand"],
                             pairs.loc[rows, "acceptor_minor"], strict=True)]
    return matched


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--competing", required=True)
    parser.add_argument("--sites", required=True)
    parser.add_argument("--overlap-output", required=True)
    parser.add_argument("--offset-output", required=True)
    parser.add_argument("--role", default="cryptic")
    parser.add_argument("--min-shift", type=int, default=10)
    parser.add_argument("--max-shift", type=int, default=30)
    parser.add_argument("--a3ss", nargs="*", default=[],
                        help="A3SS MATS files, for the reverse direction")
    parser.add_argument("--min-reads-per-replicate", type=int, default=20)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    pairs = competing_pairs(args.competing, args.min_shift, args.max_shift)
    sites = rmats_acceptors(args.sites, args.role)
    if sites.empty:
        raise SystemExit(f"{args.sites} holds no {args.role} acceptor")

    offsets = offset_table(sites, pairs)
    best = best_offsets(offsets)
    for strand, row in best.items():
        if row["matched"] <= row["runner_up"]:
            raise SystemExit(
                f"on the {strand} strand no offset matches more sites than "
                f"another: {row['matched']} at {row['offset']} against "
                f"{row['runner_up']}. The two tables are not describing the "
                "same coordinates.")

    overlap = overlap_table(sites, pairs, best)
    offsets.to_csv(args.offset_output, sep="\t", index=False)
    overlap.to_csv(args.overlap_output, sep="\t", index=False)

    print(f"{len(pairs)} junction level pairs in the {args.min_shift} to "
          f"{args.max_shift} nt window, {len(sites)} rMATS {args.role} "
          "acceptors")
    for strand, row in sorted(best.items()):
        print(f"strand {strand}: offset {row['offset']} matches "
              f"{row['matched']}, next best {row['runner_up']}")
    total = overlap[overlap["contrast"] == "all contrasts"].iloc[0]
    print(f"{total['matched']} of {total['sites']} rMATS acceptors are also a "
          f"junction level pair ({total['fraction_matched']:.1%})")

    if args.a3ss:
        tested = tested_a3ss_acceptors(args.a3ss, args.min_reads_per_replicate)
        on_tested = pairs_on_tested_acceptors(pairs, tested, best)
        overlap = pd.concat([overlap, pd.DataFrame([{
            "contrast": "junction pairs on a tested A3SS acceptor",
            "sites": len(pairs), "matched": int(on_tested.sum()),
            "fraction_matched": float(on_tested.mean())}])],
            ignore_index=True)
        overlap.to_csv(args.overlap_output, sep="\t", index=False)
        print(f"{int(on_tested.sum())} of {len(pairs)} junction level pairs sit "
              f"on an acceptor rMATS tested as A3SS ({on_tested.mean():.1%}); "
              f"the other {int((~on_tested).sum())} are outside its event set")


if __name__ == "__main__":
    main()
