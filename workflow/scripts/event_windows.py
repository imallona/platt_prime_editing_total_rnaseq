"""Pick the competing acceptor pairs worth a track figure, and slice the GTF.

Whole gene coverage cannot show this phenotype: a 400 bin grid over a 39 kb
locus puts a 14 nt acceptor shift inside a single bin. The windows written here
are a few hundred bases wide, so at that scale the shift is a step in coverage
over exactly the bases between the two acceptors.

The GTF slice exists because the events are not confined to the literature gene
set, so the report needs a gene model at loci the literature GTF does not cover.
Slicing here rather than in the report keeps a 1.6 GB import out of R.
"""

import argparse
from pathlib import Path

import pandas as pd

WINDOW_COLUMNS = [
    "label", "chrom", "strand", "donor", "acceptor_major", "acceptor_minor",
    "offset_nt", "minor_annotated", "window_start", "window_end",
    "condition_id", "psi_edited", "psi_control", "delta_psi", "n_libraries",
    "total_reads",
]

# GENCODE names the other 169 contigs after their accession, GL000008.2 and the
# like. They are dropped: an unplaced scaffold has no gene model to read the
# shift against, and it would take one of the few figure slots.
PRIMARY_CHROMS = frozenset(
    [f"chr{n}" for n in range(1, 23)] + ["chrX", "chrY", "chrM"])


def rank_pairs(competing, samples, shift_window, min_reads):
    """Rank acceptor pairs by the single condition that moves furthest from the
    controls.

    Averaging every edited condition together dilutes a genotype specific
    effect: the SF3B1 phenotype is expected in the hotspot variants and not in
    the synonymous edits, so pooling them halves the difference and buries the
    strongest events. The ranking is therefore the largest absolute deviation of
    any one edited condition from the control mean, and the condition that
    produced it is reported alongside.

    Only pairs measured in every library are ranked, so a difference is a change
    in usage rather than a pair that fell below the read threshold on one side.
    """
    low, high = shift_window
    frame = competing[(competing["offset_nt"] >= -high)
                      & (competing["offset_nt"] <= -low)].copy()
    group_of = dict(zip(samples["sample_id"], samples["group"], strict=True))
    condition_of = dict(zip(samples["sample_id"], samples["condition_id"],
                           strict=True))
    frame["group"] = frame["sample_id"].map(group_of)
    frame["condition_id"] = frame["sample_id"].map(condition_of)
    frame = frame[frame["group"].notna()]
    frame["pair"] = (frame["chrom"] + ":" + frame["donor"].astype(str) + ":"
                     + frame["acceptor_minor"].astype(str))
    frame["total_reads"] = frame["reads_major"] + frame["reads_minor"]

    n_libraries = frame["sample_id"].nunique()
    complete = frame.groupby("pair")["sample_id"].nunique()
    frame = frame[frame["pair"].isin(complete[complete == n_libraries].index)]
    if frame.empty:
        return frame

    deep = frame.groupby("pair")["total_reads"].sum()
    frame = frame[frame["pair"].isin(deep[deep >= min_reads].index)]

    control_psi = (frame[frame["group"] == "control"]
                   .groupby("pair")["psi_minor"].mean().rename("control"))
    per_condition = (frame[frame["group"] == "edited"]
                     .groupby(["pair", "condition_id"])["psi_minor"].mean()
                     .rename("edited").reset_index()
                     .join(control_psi, on="pair"))
    per_condition["delta_psi"] = (per_condition["edited"]
                                  - per_condition["control"])

    strongest = per_condition.reindex(
        per_condition["delta_psi"].abs().sort_values(ascending=False).index)
    strongest = strongest.drop_duplicates("pair").set_index("pair")
    strongest = strongest.reindex(
        strongest["delta_psi"].abs().sort_values(ascending=False).index)

    first = frame.drop_duplicates("pair").set_index("pair")
    ranked = strongest.join(first[["chrom", "strand", "donor",
                                   "acceptor_major", "acceptor_minor",
                                   "offset_nt", "minor_annotated"]])
    ranked["n_libraries"] = n_libraries
    ranked["total_reads"] = deep.reindex(ranked.index)
    return ranked


def slice_gtf(gtf_path, windows, output_path):
    """Copy the exon and transcript records overlapping any window."""
    by_chrom = {}
    for window in windows.itertuples():
        by_chrom.setdefault(window.chrom, []).append(
            (window.window_start, window.window_end))

    kept = 0
    with open(gtf_path) as handle, open(output_path, "w") as out:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 5)
            if len(fields) < 5:
                continue
            spans = by_chrom.get(fields[0])
            if not spans:
                continue
            start, end = int(fields[3]), int(fields[4])
            if any(start <= high and end >= low for low, high in spans):
                out.write(line)
                kept += 1
    return kept


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--competing", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--windows", required=True)
    parser.add_argument("--gtf-slice", required=True)
    parser.add_argument("--top", type=int, default=12,
                        help="how many events get a figure")
    parser.add_argument("--flank", type=int, default=250,
                        help="bases either side of the acceptor pair; a few "
                             "hundred keeps the shift resolvable")
    parser.add_argument("--min-reads", type=int, default=200,
                        help="summed over every library, so a pair carried by "
                             "a handful of reads does not win on noise")
    parser.add_argument("--shift-min", type=int, default=10)
    parser.add_argument("--shift-max", type=int, default=30)
    args = parser.parse_args()

    competing = pd.read_table(args.competing)
    samples = pd.read_table(args.samples, dtype=str)

    on_primary = competing["chrom"].isin(PRIMARY_CHROMS)
    if not on_primary.all():
        dropped = competing.loc[~on_primary, "chrom"].nunique()
        print(f"dropped {(~on_primary).sum()} rows on {dropped} non primary "
              "contigs before ranking")
        competing = competing[on_primary]

    windows = pd.DataFrame(columns=WINDOW_COLUMNS)
    if not competing.empty:
        ranked = rank_pairs(competing, samples,
                            (args.shift_min, args.shift_max), args.min_reads)
        if not ranked.empty:
            ranked = ranked.head(args.top).reset_index()
            low = ranked[["acceptor_major", "acceptor_minor"]].min(axis=1)
            high = ranked[["acceptor_major", "acceptor_minor"]].max(axis=1)
            windows = pd.DataFrame({
                "label": ranked["pair"],
                "chrom": ranked["chrom"],
                "strand": ranked["strand"],
                "donor": ranked["donor"],
                "acceptor_major": ranked["acceptor_major"],
                "acceptor_minor": ranked["acceptor_minor"],
                "offset_nt": ranked["offset_nt"],
                "minor_annotated": ranked["minor_annotated"],
                "condition_id": ranked["condition_id"],
                "window_start": (low - args.flank).clip(lower=1),
                "window_end": high + args.flank,
                "psi_edited": ranked["edited"],
                "psi_control": ranked["control"],
                "delta_psi": ranked["delta_psi"],
                "n_libraries": ranked["n_libraries"],
                "total_reads": ranked["total_reads"],
            })

    Path(args.windows).parent.mkdir(parents=True, exist_ok=True)
    windows.to_csv(args.windows, sep="\t", index=False)

    kept = slice_gtf(args.gtf, windows, args.gtf_slice) if not windows.empty \
        else (open(args.gtf_slice, "w").close() or 0)
    print(f"{len(windows)} event windows, {kept} annotation records kept")
    if not windows.empty:
        best = windows.iloc[0]
        print(f"largest shift: {best.label}, {best.condition_id} deltaPSI "
              f"{best.delta_psi:.3f} over {int(best.total_reads)} reads")


if __name__ == "__main__":
    main()
