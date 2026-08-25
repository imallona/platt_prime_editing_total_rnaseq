"""Compare the single cell inputs against `config/single_cell_checksums.tsv`.

Those files are produced outside this workflow and are not under version
control, so a rerun upstream replaces them without any other sign. This writes
one row per file saying whether it still matches, and warns on a mismatch
instead of failing.

Files listed with a size rather than an md5 are compared on size. That catches a
replaced file and misses an edit of the same length.
"""

import argparse
import hashlib
from pathlib import Path

import pandas as pd

CHUNK = 1 << 20
MATCH = "match"
CHANGED = "changed"
MISSING = "missing"
UNCHECKED = "no baseline"
STATUS_COLUMNS = ["name", "path", "status", "expected", "observed", "recorded"]


def md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


def read_baseline(path):
    """The recorded table, skipping the comment header."""
    table = pd.read_table(path, comment="#", dtype=str).fillna("")
    return table.set_index("name")


def check(name, path, baseline):
    """One file against its baseline row, by md5 or by size."""
    if name not in baseline.index:
        return dict(name=name, path=path, status=UNCHECKED, expected="",
                    observed="", recorded="")
    row = baseline.loc[name]
    if not path or not Path(path).exists():
        return dict(name=name, path=path, status=MISSING,
                    expected=row["md5"] or row["size"], observed="",
                    recorded=row["recorded"])
    if row["md5"]:
        observed, expected = md5(path), row["md5"]
    else:
        observed, expected = str(Path(path).stat().st_size), row["size"]
    status = MATCH if observed == expected else CHANGED
    return dict(name=name, path=path, status=status, expected=expected,
                observed=observed, recorded=row["recorded"])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--file", action="append", default=[], metavar="NAME=PATH",
                        help="repeatable; the name has to match a baseline row")
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    baseline = read_baseline(args.baseline)
    rows = []
    for item in args.file:
        name, _, path = item.partition("=")
        rows.append(check(name, path, baseline))

    table = pd.DataFrame(rows, columns=STATUS_COLUMNS)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)

    for row in rows:
        print(f"{row['status']:>11}  {row['name']}")
    changed = table[table["status"] != MATCH]
    if not changed.empty:
        print(f"\nWARNING: {len(changed)} of {len(table)} inputs differ from the "
              f"baseline recorded in {args.baseline}. Every number computed from "
              "them comes from a different file than the one that was checked.")
        for _, row in changed.iterrows():
            print(f"  {row['name']}: expected {row['expected'] or 'nothing'}, "
                  f"found {row['observed'] or 'nothing'}")


if __name__ == "__main__":
    main()
