import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rmats_tables as rt


def per_library(text):
    return np.array([float(v) for v in str(text).split(",")
                     if v not in ("NA", "nan", "")])


def event_stats(path):
    table = pd.read_table(path)
    rt.require_columns(table, ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IncLevel1"], path)
    rows = []
    keys = rt.event_key(table)
    for key, inclusion, skipping, psi in zip(
            keys, table["IJC_SAMPLE_1"], table["SJC_SAMPLE_1"],
            table["IncLevel1"], strict=True):
        reads = per_library(inclusion) + per_library(skipping)
        values = per_library(psi)
        rows.append({
            "key": key,
            "n_libraries": len(values),
            "mean_reads": round(float(reads.mean()), 3) if reads.size else 0.0,
            "min_reads": float(reads.min()) if reads.size else 0.0,
            "psi_q05": round(float(np.quantile(values, 0.05)), rt.PSI_DECIMALS)
                       if values.size else float("nan"),
            "psi_q95": round(float(np.quantile(values, 0.95)), rt.PSI_DECIMALS)
                       if values.size else float("nan"),
        })
    return pd.DataFrame(rows).assign(event=Path(path).name.split(".")[0])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    table = pd.concat([event_stats(path) for path in args.mats],
                      ignore_index=True)
    if table.empty:
        raise SystemExit("no events in the discovery tables")
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)
    print(f"{len(table)} events over {table['n_libraries'].max()} libraries")


if __name__ == "__main__":
    main()
