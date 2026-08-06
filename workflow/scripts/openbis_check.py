"""Read-only probe of openBIS, to run before committing to a download.

Checks the session, that the sample permIds exist, that the dataset count
matches the pools the metadata claims, and how many bytes a download would move.
Transfers nothing.
"""

import argparse
import sys
from collections import defaultdict

import pandas as pd

from openbis_download import connect


def dataset_files(dataset, suffix):
    files = dataset.get_files()
    if isinstance(files, pd.DataFrame):
        rows = files.to_dict(orient="records")
    else:
        rows = list(files)

    size_key = None
    for candidate in ("fileLength", "fileSize", "size"):
        if rows and candidate in rows[0]:
            size_key = candidate
            break

    selected = []
    for row in rows:
        path = str(row.get("pathInDataSet", ""))
        if not path.endswith(suffix):
            continue
        if row.get("isDirectory"):
            continue
        selected.append((path, int(row[size_key]) if size_key else 0))
    return selected


def human_bytes(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--url", default="https://openbis-gfb.ethz.ch")
    parser.add_argument("--dataset-type", default="RAW_DATA")
    parser.add_argument("--suffix", default=".fastq.gz")
    parser.add_argument("--priority-only", action="store_true", default=True,
                        help="probe only the libraries marked priority")
    parser.add_argument("--all", dest="priority_only", action="store_false")
    args = parser.parse_args()

    samples = pd.read_table(args.samples, dtype=str)
    if args.priority_only:
        samples = samples[samples["priority"] == "TRUE"]
    print(f"probing {len(samples)} libraries against {args.url}\n")

    openbis = connect(args.url)
    print(f"session active: {openbis.is_session_active()}\n")

    problems = []
    per_pool = defaultdict(lambda: {"datasets": 0, "files": 0, "bytes": 0})
    total_bytes = total_files = 0

    try:
        for _, sample in samples.iterrows():
            sample_id = sample["sample_id"]
            expected_pools = sample["pools"].split(",")
            try:
                obj = openbis.get_sample(sample["openbis_sample_permid"])
                datasets = obj.get_datasets(type=args.dataset_type)
                if isinstance(datasets, pd.DataFrame):
                    datasets = [openbis.get_dataset(p) for p in datasets["permId"]]
                else:
                    datasets = list(datasets)
            except Exception as error:
                problems.append(f"{sample_id}: lookup failed ({error})")
                print(f"  {sample_id:14} LOOKUP FAILED")
                continue

            sample_files = sample_bytes = 0
            pools_seen = []
            for dataset in datasets:
                experiment = getattr(dataset, "experiment", None)
                pool = experiment.identifier if experiment else "unknown"
                pools_seen.append(pool)
                selected = dataset_files(dataset, args.suffix)
                size = sum(s for _, s in selected)
                per_pool[pool]["datasets"] += 1
                per_pool[pool]["files"] += len(selected)
                per_pool[pool]["bytes"] += size
                sample_files += len(selected)
                sample_bytes += size

            total_files += sample_files
            total_bytes += sample_bytes
            print(f"  {sample_id:14} {len(datasets)} dataset(s)  "
                  f"{sample_files:3} files  {human_bytes(sample_bytes):>10}")

            if len(datasets) != len(expected_pools):
                problems.append(
                    f"{sample_id}: metadata lists {len(expected_pools)} pool(s), "
                    f"openBIS returns {len(datasets)} dataset(s) {pools_seen}")
            if sample_files == 0:
                problems.append(f"{sample_id}: no {args.suffix} file")
            elif sample_files % 2:
                problems.append(
                    f"{sample_id}: {sample_files} fastq files, not an even "
                    f"number, so the pairs do not resolve")
    finally:
        openbis.logout()

    print("\nper pool:")
    for pool, counts in sorted(per_pool.items()):
        print(f"  {pool:28} {counts['datasets']:3} datasets  "
              f"{counts['files']:4} files  {human_bytes(counts['bytes']):>10}")
    print(f"\ntotal: {total_files} files, {human_bytes(total_bytes)}")

    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print("  " + problem, file=sys.stderr)
        sys.exit(1)
    print("\nno problems; the download can proceed")


if __name__ == "__main__":
    main()
