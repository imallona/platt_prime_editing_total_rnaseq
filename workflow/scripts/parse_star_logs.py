"""Turn STAR Log.final.out files into one tidy table.

Everything is parsed into long format rather than a hand picked subset.
Percentages lose the percent sign; the numeric column is None when a value does
not parse. Paths are results/align/<pass>/<sample>/<pool>/Log.final.out, and the
three labels are taken from those components.
"""

import argparse
import re
from pathlib import Path

import pandas as pd

METRIC_PATTERN = re.compile(r"^\s*(?P<name>.+?)\s*\|\s*(?P<value>.*)$")


def slug(name):
    name = name.replace("%", "percent").replace("|", "")
    name = re.sub(r"[^0-9a-zA-Z]+", "_", name).strip("_").lower()
    return name


def parse_value(text):
    text = text.strip()
    if text.endswith("%"):
        text = text[:-1]
    try:
        return float(text)
    except ValueError:
        return None


def parse_log(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if "|" not in line:
            continue
        match = METRIC_PATTERN.match(line)
        if match is None:
            continue
        name = match["name"]
        value = match["value"]
        # Section headers are a name with an empty value.
        if not value.strip():
            continue
        rows.append({
            "metric": slug(name),
            "metric_label": name.strip(),
            "value": parse_value(value),
            "raw_value": value.strip(),
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--logs", nargs="+", required=True)
    parser.add_argument("--long", required=True,
                        help="tidy table, one row per sample per metric")
    parser.add_argument("--wide", required=True,
                        help="one row per sample per pass, metrics as columns")
    args = parser.parse_args()

    rows = []
    for path in args.logs:
        parts = Path(path).resolve().parts
        for row in parse_log(path):
            rows.append({
                "sample_id": parts[-3],
                "pool": parts[-2],
                "pass": parts[-4],
                **row,
            })

    long_table = pd.DataFrame(rows)
    if long_table.empty:
        raise SystemExit("no metrics parsed; check the Log.final.out paths")

    Path(args.long).parent.mkdir(parents=True, exist_ok=True)
    long_table.to_csv(args.long, sep="\t", index=False)

    wide = long_table.pivot_table(index=["sample_id", "pool", "pass"],
                                  columns="metric", values="value",
                                  aggfunc="first").reset_index()
    wide.columns.name = None
    wide.to_csv(args.wide, sep="\t", index=False)

    print(f"{long_table['sample_id'].nunique()} samples, "
          f"{long_table['metric'].nunique()} metrics, "
          f"passes: {sorted(long_table['pass'].unique())}")


if __name__ == "__main__":
    main()
