"""Order the fastq files of one library and one pool, one comma list per mate.

STAR takes a comma separated list in --readFilesIn, so the files never have to
be concatenated into a second copy of every read. Paired end order is
positional, so both mates must be listed in the same file order; one sorted list
of pair keys drives both outputs.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

# Illumina names the mate as _R1_ or _R1. before the suffix; some facility
# exports use _1. instead. The key is the filename with the mate marker removed,
# which is what pairs the two files.
MATE_PATTERN = re.compile(r"_(?:R)?([12])(?=[._])")


def split_mate(filename):
    """Return (pair_key, mate) or (None, None) when no mate marker is present."""
    matches = list(MATE_PATTERN.finditer(filename))
    if not matches:
        return None, None
    # Take the last marker: a sample named ..._R1_clone_... would otherwise be
    # split on the name rather than on the mate field.
    match = matches[-1]
    key = filename[: match.start()] + filename[match.end():]
    return key, match.group(1)


def collect(manifest_paths):
    pairs = defaultdict(dict)
    unpaired = []
    for manifest_path in manifest_paths:
        manifest = pd.read_table(manifest_path, dtype=str)
        for _, row in manifest.iterrows():
            key, mate = split_mate(row["filename"])
            if key is None:
                unpaired.append(row["filename"])
                continue
            if mate in pairs[key]:
                raise ValueError(
                    f"two files claim mate {mate} of {key}: "
                    f"{pairs[key][mate]['path']} and {row['path']}"
                )
            pairs[key][mate] = {
                "path": row["path"],
                "filename": row["filename"],
                "dataset_permid": row["dataset_permid"],
                "size_bytes": row["size_bytes"],
            }
    return pairs, unpaired


def write_list(paths, output):
    """One line, comma separated, which is what --readFilesIn takes."""
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    Path(output).write_text(",".join(paths) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifests", nargs="+", required=True)
    parser.add_argument("--r1", required=True,
                        help="file to write the comma separated R1 list to")
    parser.add_argument("--r2", required=True)
    parser.add_argument("--table", required=True,
                        help="tsv recording the files and the order STAR gets "
                             "them in")
    args = parser.parse_args()

    pairs, unpaired = collect(args.manifests)
    if unpaired:
        sys.exit("files with no recognisable mate marker: " + ", ".join(unpaired))
    if not pairs:
        sys.exit("no fastq files listed in the manifests")

    incomplete = {k: sorted(v) for k, v in pairs.items() if set(v) != {"1", "2"}}
    if incomplete:
        sys.exit(f"pairs missing a mate: {incomplete}")

    order = sorted(pairs)
    write_list([pairs[k]["1"]["path"] for k in order], args.r1)
    write_list([pairs[k]["2"]["path"] for k in order], args.r2)

    rows = []
    for position, key in enumerate(order, start=1):
        for mate in ("1", "2"):
            entry = pairs[key][mate]
            rows.append({
                "position": position,
                "mate": mate,
                "pair_key": key,
                "filename": entry["filename"],
                "dataset_permid": entry["dataset_permid"],
                "size_bytes": entry["size_bytes"],
                "source_path": entry["path"],
            })
    Path(args.table).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.table, sep="\t", index=False)

    datasets = sorted({r["dataset_permid"] for r in rows})
    print(f"listed {len(order)} pairs from {len(datasets)} dataset(s): "
          f"{', '.join(datasets)}")


if __name__ == "__main__":
    main()
