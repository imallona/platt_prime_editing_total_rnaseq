"""Count significant rMATS events per class, per contrast, per read set.

Paths are results/splicing/rmats/<read_set>/<contrast>/<event>.MATS.JC.txt, and
the read set, contrast and event class are taken from them.

The merged and uniform read sets are the same comparison run on all reads and on
the one pool every library shares. Their counts disagreeing is the read length
effect showing up, which rMATS cannot carry as a covariate.
"""

import argparse
from pathlib import Path

import pandas as pd

# rMATS writes NA rather than a number when a test could not be run.
REQUIRED_COLUMNS = ["FDR", "IncLevelDifference"]


def parse_path(path):
    parts = Path(path).parts
    event = Path(path).name.split(".")[0]
    return {"read_set": parts[-3], "contrast": parts[-2], "event": event}


def count_events(path, fdr, min_delta_psi):
    table = pd.read_table(path)
    missing = set(REQUIRED_COLUMNS) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}; is it an rMATS MATS file?")

    tested = table.dropna(subset=REQUIRED_COLUMNS)
    delta = tested["IncLevelDifference"]
    hit = tested[(tested["FDR"] <= fdr) & (delta.abs() >= min_delta_psi)]
    return {
        "n_events": len(table),
        "n_tested": len(tested),
        "n_significant": len(hit),
        "n_more_inclusion": int((hit["IncLevelDifference"] > 0).sum()),
        "n_less_inclusion": int((hit["IncLevelDifference"] < 0).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    args = parser.parse_args()

    rows = [
        parse_path(path) | count_events(path, args.fdr, args.min_delta_psi)
        for path in args.mats
    ]
    if not rows:
        raise SystemExit("no rMATS tables given")

    table = pd.DataFrame(rows).sort_values(["read_set", "contrast", "event"])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
