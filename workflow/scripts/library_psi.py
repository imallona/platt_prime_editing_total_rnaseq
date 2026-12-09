import argparse
from pathlib import Path

import pandas as pd
import rmats_tables as rt

COLUMNS = ["key", "event", "gene_id", "gene_name", "sample_id", "psi"]


def recurrent_keys(events, min_edits, background):
    edited = events[events["contrast"] != background]
    counts = edited.groupby("key")["contrast"].nunique()
    return set(counts[counts >= min_edits].index)


def library_rows(path, keep, members, controls_written):
    contrast = rt.parse_path(path)["contrast"]
    table = pd.read_table(path, dtype=str)
    table = table[rt.event_key(table).isin(keep).values]
    if table.empty:
        return []
    roles = members[members["contrast"] == contrast]
    test = roles.loc[roles["role"] == "test", "sample_id"].tolist()
    control = roles.loc[roles["role"] == "control", "sample_id"].tolist()
    rows = []
    for key, first, second in zip(rt.event_key(table), table["IncLevel1"],
                                  table["IncLevel2"], strict=True):
        rows.extend((key, sample, value)
                    for sample, value in zip(test, first.split(","), strict=True))
        if key in controls_written:
            continue
        controls_written.add(key)
        rows.extend((key, sample, value)
                    for sample, value in zip(control, second.split(","), strict=True))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--events", required=True)
    parser.add_argument("--contrasts", required=True)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--min-edits", type=int, default=2)
    parser.add_argument("--background", default="")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    events = pd.read_table(args.events)
    keep = recurrent_keys(events, args.min_edits, args.background)
    members = pd.read_table(args.contrasts)
    controls_written = set()
    rows = []
    for path in args.mats:
        if rt.parse_path(path)["contrast"] == args.background:
            continue
        rows.extend(library_rows(path, keep, members, controls_written))

    long = pd.DataFrame(rows, columns=["key", "sample_id", "psi"])
    long["psi"] = pd.to_numeric(long["psi"], errors="coerce")
    long = long.drop_duplicates(["key", "sample_id"])
    genes = events.drop_duplicates("key").set_index("key")[["event", "gene_id", "gene_name"]]
    long = long.join(genes, on="key")[COLUMNS]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    long.to_csv(args.output, sep="\t", index=False)
    print(f"{long['key'].nunique()} recurrent events over {long['sample_id'].nunique()} libraries")


if __name__ == "__main__":
    main()
