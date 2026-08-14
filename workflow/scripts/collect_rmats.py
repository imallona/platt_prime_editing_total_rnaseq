"""Count significant rMATS events per class, per contrast, per read set.

An event counts when it clears the FDR and deltaPSI thresholds and carries at
least --min-reads-per-replicate informative reads in every replicate of both
groups. ADR 0007.

Paths are results/splicing/rmats/<read_set>/<contrast>/<event>.MATS.JC.txt, and
the read set, contrast and event class are taken from them.

The two read sets are the same comparison run on all reads and on
the 125 nt reads alone. Their counts disagreeing is the read length
effect showing up, which rMATS cannot carry as a covariate.
"""

import argparse
from pathlib import Path

import pandas as pd

# rMATS writes NA rather than a number when a test could not be run.
REQUIRED_COLUMNS = ["FDR", "IncLevelDifference"]

# Inclusion and skipping junction counts, comma separated, one value per
# replicate. The same rule is in workflow/report/rmats.R for the reports; ADR
# 0007 explains why an event needs read support to count.
COUNT_COLUMNS = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]


def informative_reads(table):
    """Lowest inclusion plus skipping count over the replicates of both groups."""
    missing = set(COUNT_COLUMNS) - set(table.columns)
    if missing:
        raise SystemExit(f"the table lacks {sorted(missing)}; count columns are needed")

    def per_group(inclusion, skipping):
        pairs = zip(table[inclusion].astype(str), table[skipping].astype(str))
        return [
            min(int(i) + int(s) for i, s in zip(a.split(","), b.split(",")))
            for a, b in pairs
        ]

    group_1 = per_group("IJC_SAMPLE_1", "SJC_SAMPLE_1")
    group_2 = per_group("IJC_SAMPLE_2", "SJC_SAMPLE_2")
    return pd.Series([min(a, b) for a, b in zip(group_1, group_2)], index=table.index)


def parse_path(path):
    parts = Path(path).parts
    event = Path(path).name.split(".")[0]
    return {"read_set": parts[-3], "contrast": parts[-2], "event": event}


def count_events(path, fdr, min_delta_psi, min_reads):
    table = pd.read_table(path)
    missing = set(REQUIRED_COLUMNS) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}; is it an rMATS MATS file?")

    table = table.assign(informative=informative_reads(table))
    tested = table.dropna(subset=REQUIRED_COLUMNS)
    supported = tested[tested["informative"] >= min_reads]
    delta = supported["IncLevelDifference"]
    hit = supported[(supported["FDR"] <= fdr) & (delta.abs() >= min_delta_psi)]
    unfiltered = tested[(tested["FDR"] <= fdr)
                        & (tested["IncLevelDifference"].abs() >= min_delta_psi)]
    return {
        "n_events": len(table),
        "n_tested": len(tested),
        "n_supported": len(supported),
        "n_significant": len(hit),
        "n_significant_unsupported": len(unfiltered) - len(hit),
        "n_more_inclusion": int((hit["IncLevelDifference"] > 0).sum()),
        "n_less_inclusion": int((hit["IncLevelDifference"] < 0).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, default=0)
    args = parser.parse_args()

    rows = [
        parse_path(path)
        | count_events(path, args.fdr, args.min_delta_psi,
                       args.min_reads_per_replicate)
        for path in args.mats
    ]
    if not rows:
        raise SystemExit("no rMATS tables given")

    table = pd.DataFrame(rows).sort_values(["read_set", "contrast", "event"])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
