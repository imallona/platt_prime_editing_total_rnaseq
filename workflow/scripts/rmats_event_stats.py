"""Per event PSI range and coverage across every library, from the discovery run.

rmats_event_set quantifies every library as one group, so its tables carry one
PSI and one read count per library for every event in the shared set. This
reduces them to a few numbers per event, which is what the contrast filters are
applied to.

The point of computing it here rather than inside a contrast is that the answer
does not depend on which nine libraries a contrast happens to use. An event
either varies somewhere in the 53 libraries or it does not, and every contrast
then corrects across the same family. ADR 0008.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rmats_tables as rt


def per_library(text):
    """The comma separated per library values of one event, NA dropped."""
    return np.array([float(v) for v in str(text).split(",")
                     if v not in ("NA", "nan", "")])


def event_stats(path):
    """One row per event: how well covered it is and how far its PSI moves."""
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
            # Percentiles rather than the extremes, so one odd library does not
            # decide whether an event counts as variable.
            "psi_q05": round(float(np.quantile(values, 0.05)), rt.PSI_DECIMALS)
                       if values.size else float("nan"),
            "psi_q95": round(float(np.quantile(values, 0.95)), rt.PSI_DECIMALS)
                       if values.size else float("nan"),
        })
    return pd.DataFrame(rows).assign(event=Path(path).name.split(".")[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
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
