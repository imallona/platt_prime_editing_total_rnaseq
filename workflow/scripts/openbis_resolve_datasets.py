"""Map each library to its openBIS raw data datasets, one row per sample per pool.

The metadata carries sample permIds, not dataset permIds. The resulting table is
meant to be committed: permIds do not change, so the download stays reproducible
without network access and any later change shows up as a diff.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

from openbis_download import connect

COLUMNS = [
    "sample_id",
    "library_name",
    "openbis_sample_permid",
    "pool",
    "dataset_permid",
    "dataset_code",
    "dataset_type",
    "n_files",
]


def sample_datasets(openbis, permid, dataset_type):
    sample = openbis.get_sample(permid)
    datasets = sample.get_datasets(type=dataset_type)
    if isinstance(datasets, pd.DataFrame):
        return [openbis.get_dataset(p) for p in datasets["permId"]]
    return list(datasets)


def dataset_pool(dataset):
    """Return the experiment identifier, which is the pool the library ran in.

    Identifiers look like /BSSE_PLATT/PLATT/POOL-1507; the pool columns in the
    metadata csv are written without the project level, so both spellings are
    reported and the caller matches on whichever it holds.
    """
    experiment = getattr(dataset, "experiment", None)
    return experiment.identifier if experiment else ""


def count_files(dataset, suffix):
    files = dataset.get_files()
    if isinstance(files, pd.DataFrame):
        paths = files["pathInDataSet"].tolist()
    else:
        paths = [f["pathInDataSet"] for f in files]
    return sum(1 for p in paths if str(p).endswith(suffix))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--url", default="https://openbis-gfb.ethz.ch")
    parser.add_argument("--dataset-type", default="RAW_DATA")
    parser.add_argument("--suffix", default=".fastq.gz")
    args = parser.parse_args()

    samples = pd.read_table(args.samples, dtype=str)
    openbis = connect(args.url)

    rows, problems = [], []
    try:
        for _, sample in samples.iterrows():
            expected = sample["pools"].split(",")
            try:
                datasets = sample_datasets(openbis, sample["openbis_sample_permid"],
                                           args.dataset_type)
            except Exception as error:
                problems.append(f"{sample['sample_id']}: query failed ({error})")
                continue

            if not datasets:
                problems.append(f"{sample['sample_id']}: no {args.dataset_type} dataset")
                continue

            for dataset in datasets:
                pool = dataset_pool(dataset)
                rows.append({
                    "sample_id": sample["sample_id"],
                    "library_name": sample["library_name"],
                    "openbis_sample_permid": sample["openbis_sample_permid"],
                    "pool": pool,
                    "dataset_permid": dataset.permId,
                    "dataset_code": dataset.code,
                    "dataset_type": dataset.type.code if dataset.type else "",
                    "n_files": count_files(dataset, args.suffix),
                })

            # The metadata csv says how many pools a library was run in. A
            # mismatch means either the csv or openBIS is wrong, and merging
            # fastq files on a wrong count would silently halve or double a
            # library's depth.
            if len(datasets) != len(expected):
                problems.append(
                    f"{sample['sample_id']}: metadata lists {len(expected)} pool(s) "
                    f"{expected} but openBIS returns {len(datasets)} dataset(s)"
                )
    finally:
        openbis.logout()

    table = pd.DataFrame(rows, columns=COLUMNS)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)

    empty = table[table["n_files"] == 0]["sample_id"].tolist()
    if empty:
        problems.append(f"datasets holding no {args.suffix} file: {sorted(set(empty))}")

    print(f"wrote {len(table)} dataset rows for {table['sample_id'].nunique()} samples")
    print(table.groupby("pool").size().to_string() if len(table) else "no rows")

    if problems:
        print("\nproblems:", file=sys.stderr)
        for problem in problems:
            print("  " + problem, file=sys.stderr)
        sys.exit(f"{len(problems)} problem(s); the table was written for inspection "
                 f"but must not be used until they are resolved")


if __name__ == "__main__":
    main()
