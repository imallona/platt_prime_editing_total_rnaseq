"""Write the per-cell labels from the single cell h5ad to a small table.

The object is about 11 GB and this project needs four of its obs columns, so
they are extracted once. Reading is backed="r", which keeps the count matrix on
disk.

The column names come from the lab: `perturbation` is the variant, `NTC` its
intergenic control level, and `mixscape_class_global` says whether a cell was
called perturbed. This checks they are present, not what they contain.
"""

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd

DEFAULT_COLUMNS = ["perturbation", "mixscape_class_global"]


def cell_day(index, day_column, obs):
    """Day per cell, from a column when there is one and the barcode when not.

    cNMF usage barcodes carry the day as a suffix, so the same convention is
    used here and the two join without a second lookup.
    """
    if day_column and day_column in obs.columns:
        return obs[day_column].astype(str)
    return pd.Series(index, index=obs.index).str.rsplit("-", n=1).str[-1]


def extract(path, columns, day_column):
    obs = ad.read_h5ad(path, backed="r").obs
    missing = [c for c in columns if c not in obs.columns]
    if missing:
        raise SystemExit(
            f"{path} has no {missing}. Present: {sorted(obs.columns)[:40]}")
    out = obs[columns].astype(str).copy()
    out.insert(0, "barcode", obs.index.astype(str))
    out.insert(1, "day", cell_day(obs.index.astype(str), day_column, obs))
    return out.reset_index(drop=True)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--columns", nargs="+", default=DEFAULT_COLUMNS)
    parser.add_argument("--day-column", default="day")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table = extract(args.h5ad, args.columns, args.day_column)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)
    print(f"{len(table)} cells over days {sorted(table['day'].unique())}")
    for column in args.columns:
        print(f"{column}: {table[column].nunique()} levels")


if __name__ == "__main__":
    main()
