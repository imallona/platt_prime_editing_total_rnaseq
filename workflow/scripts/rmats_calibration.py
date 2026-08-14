"""Count rMATS calls over a grid of thresholds, so they can be chosen later.

One row per read set, contrast, event class and threshold combination. The
control against control contrast is in there like any other, and it is what the
grid is read against: the thresholds worth using are the ones that bring it near
zero while leaving the edits standing. ADR 0007.

The three thresholds here are applied to tables rMATS has already written, so
this is cheap and needs no rerun. The fourth, --cstat, changes what rMATS
computes and needs one run per value; rmats_cstat_run does that for a subset.
"""

import argparse
import itertools
from pathlib import Path

import pandas as pd

REQUIRED_COLUMNS = ["FDR", "IncLevelDifference"]
COUNT_COLUMNS = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]


def parse_path(path, cstat):
    parts = Path(path).parts
    row = {"read_set": parts[-3], "contrast": parts[-2],
           "event": Path(path).name.split(".")[0]}
    if cstat is not None:
        row["cstat"] = cstat
    return row


def informative_reads(table):
    """Lowest inclusion plus skipping count over the replicates of both groups."""
    def per_group(inclusion, skipping):
        pairs = zip(table[inclusion].astype(str), table[skipping].astype(str))
        return [
            min(int(i) + int(s) for i, s in zip(a.split(","), b.split(",")))
            for a, b in pairs
        ]

    group_1 = per_group("IJC_SAMPLE_1", "SJC_SAMPLE_1")
    group_2 = per_group("IJC_SAMPLE_2", "SJC_SAMPLE_2")
    return pd.Series([min(a, b) for a, b in zip(group_1, group_2)], index=table.index)


def count_grid(path, fdrs, deltas, read_floors):
    """Every threshold combination, counted in one pass over the table."""
    table = pd.read_table(path)
    missing = (set(REQUIRED_COLUMNS) | set(COUNT_COLUMNS)) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}; is it an rMATS MATS file?")

    tested = table.dropna(subset=REQUIRED_COLUMNS)
    fdr = tested["FDR"].to_numpy()
    delta = tested["IncLevelDifference"].abs().to_numpy()
    reads = informative_reads(tested).to_numpy()

    rows = []
    for one_fdr, one_delta, floor in itertools.product(fdrs, deltas, read_floors):
        hit = (fdr <= one_fdr) & (delta >= one_delta) & (reads >= floor)
        rows.append({
            "fdr": one_fdr,
            "min_delta_psi": one_delta,
            "min_reads_per_replicate": floor,
            "n_tested": len(tested),
            "n_supported": int((reads >= floor).sum()),
            "n_significant": int(hit.sum()),
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", nargs="+", type=float, required=True)
    parser.add_argument("--min-delta-psi", nargs="+", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", nargs="+", type=int,
                        required=True)
    parser.add_argument("--cstat", type=float, default=None,
                        help="recorded in a column, for a sweep over rMATS runs")
    args = parser.parse_args()

    rows = [
        parse_path(path, args.cstat) | counts
        for path in args.mats
        for counts in count_grid(path, args.fdr, args.min_delta_psi,
                                 args.min_reads_per_replicate)
    ]
    if not rows:
        raise SystemExit("no rMATS tables given")

    table = pd.DataFrame(rows).sort_values(
        [c for c in ["read_set", "cstat", "contrast", "event", "fdr",
                     "min_delta_psi", "min_reads_per_replicate"]
         if c in rows[0]])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
