"""Read-only probe of openBIS, to run before committing to a download.

Checks the session, that the sample permIds exist, that the dataset count
matches the pools the metadata claims, and how many bytes a download would move.
Transfers nothing.

The pool of a dataset comes from config/datasets.tsv, not from its experiment.
openbis_resolve_datasets.py explains why: nothing on a dataset names the pool,
and every dataset of the project shares one experiment. Reading the pool off the
experiment identifier made all 24 libraries report zero matching datasets while
the data was there and the session was live.
"""

import argparse
import re
import sys
from collections import defaultdict

from pathlib import Path

import pandas as pd
import yaml

from openbis_download import connect, disconnect


def config_value(path, *keys, default=None):
    """Read one setting from config.yaml, so the caller needs no shell plumbing."""
    try:
        with open(path) as handle:
            node = yaml.safe_load(handle)
    except FileNotFoundError:
        return default
    for key in keys:
        if not isinstance(node, dict) or key not in node:
            return default
        node = node[key]
    return node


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


def pool_tail(identifier):
    """POOL-1507 from /BSSE_PLATT/POOL-1507 or /BSSE_PLATT/PLATT/POOL-1507.

    The metadata writes pools without the project level, openBIS includes it, so
    they are compared on the last component only.
    """
    return str(identifier).rstrip("/").split("/")[-1]


READ_CLASS = re.compile(r"_(?P<kind>[RI])(?P<mate>[12])(?=[._])")


def classify(filename):
    """R1, R2, I1, I2 or other.

    Index reads sit alongside the biological reads in some facility datasets and
    must not be counted as mates, so they are reported separately rather than
    folded into the pair count.
    """
    match = READ_CLASS.search(filename)
    if match:
        return match["kind"] + match["mate"]
    if re.search(r"_(?P<mate>[12])(?=[._])", filename):
        return "R" + re.search(r"_(?P<mate>[12])(?=[._])", filename)["mate"]
    return "other"


def human_bytes(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", default="config/samples.tsv")
    parser.add_argument("--datasets", default="config/datasets.tsv",
                        help="resolved dataset permId to pool mapping")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--url", default=None,
                        help="overrides openbis.url from --config")
    parser.add_argument("--dataset-type", default=None)
    parser.add_argument("--suffix", default=None)
    parser.add_argument("--priority-only", action="store_true", default=True,
                        help="probe only the libraries marked priority")
    parser.add_argument("--all", dest="priority_only", action="store_false")
    args = parser.parse_args()

    url = args.url or config_value(args.config, "openbis", "url",
                                   default="https://openbis-gfb.ethz.ch")
    dataset_type = args.dataset_type or config_value(
        args.config, "openbis", "dataset_type", default="RAW_DATA")
    suffix = args.suffix or config_value(
        args.config, "openbis", "file_suffix", default=".fastq.gz")

    pool_of = {}
    if Path(args.datasets).exists():
        resolved = pd.read_table(args.datasets, dtype=str)
        pool_of = dict(zip(resolved["dataset_permid"], resolved["pool"],
                           strict=True))
        print(f"{len(pool_of)} datasets carry a pool in {args.datasets}")
    else:
        print(f"{args.datasets} is missing; run `make datasets` first")

    samples = pd.read_table(args.samples, dtype=str)
    if args.priority_only:
        samples = samples[samples["priority"] == "TRUE"]
    print(f"probing {len(samples)} libraries against {url}\n")

    openbis = connect(url)
    print(f"session active: {openbis.is_session_active()}\n")

    problems = []
    per_pool = defaultdict(lambda: {"datasets": 0, "files": 0, "bytes": 0})
    read_classes = defaultdict(int)
    unresolved_pools = defaultdict(int)
    example_names = []
    total_bytes = total_files = 0

    try:
        for _, sample in samples.iterrows():
            sample_id = sample["sample_id"]
            expected_pools = sample["pools"].split(",")
            try:
                obj = openbis.get_sample(sample["openbis_sample_permid"])
                datasets = obj.get_datasets(type=dataset_type)
                if isinstance(datasets, pd.DataFrame):
                    datasets = [openbis.get_dataset(p) for p in datasets["permId"]]
                else:
                    datasets = list(datasets)
            except Exception as error:
                problems.append(f"{sample_id}: lookup failed ({error})")
                print(f"  {sample_id:14} LOOKUP FAILED")
                continue

            wanted = {pool_tail(p) for p in expected_pools}
            sample_files = sample_bytes = 0
            matched = 0
            print(f"  {sample_id}")
            for dataset in datasets:
                pool = pool_of.get(str(dataset.permId), "unresolved")
                tail = pool_tail(pool)
                selected = dataset_files(dataset, suffix)
                size = sum(s for _, s in selected)
                keep = tail in wanted
                kind = getattr(dataset.type, "code", "?") if dataset.type else "?"
                print(f"      {'keep' if keep else 'SKIP'}  {pool:34} "
                      f"{kind:12} {len(selected):3} files "
                      f"{human_bytes(size):>10}  {dataset.permId}")
                if not keep:
                    unresolved_pools[pool] += 1
                    continue
                matched += 1
                for path, _ in selected:
                    read_classes[classify(path.rsplit("/", 1)[-1])] += 1
                if not example_names:
                    example_names = [p.rsplit("/", 1)[-1] for p, _ in selected]
                per_pool[pool]["datasets"] += 1
                per_pool[pool]["files"] += len(selected)
                per_pool[pool]["bytes"] += size
                sample_files += len(selected)
                sample_bytes += size

            total_files += sample_files
            total_bytes += sample_bytes

            if matched != len(expected_pools):
                problems.append(
                    f"{sample_id}: metadata lists {len(expected_pools)} pool(s) "
                    f"{sorted(wanted)}, but {matched} dataset(s) matched")
            if sample_files == 0:
                problems.append(f"{sample_id}: no {suffix} file in the wanted pools")
    finally:
        disconnect(openbis)

    print("\nper pool:")
    for pool, counts in sorted(per_pool.items()):
        print(f"  {pool:28} {counts['datasets']:3} datasets  "
              f"{counts['files']:4} files  {human_bytes(counts['bytes']):>10}")
    print(f"\ntotal: {total_files} files, {human_bytes(total_bytes)}")

    if unresolved_pools:
        print("\ndatasets skipped, not resolved to a pool this library declares:")
        for pool, count in sorted(unresolved_pools.items()):
            print(f"  {pool:40} {count:4} dataset(s)")
        print("  these are other assays on the same biological samples; the "
              "pool columns are what selects the total RNA-seq data.")

    print("\nfile classes in the wanted pools:")
    for kind, count in sorted(read_classes.items()):
        label = {"R1": "read 1", "R2": "read 2",
                 "I1": "index 1, not a mate", "I2": "index 2, not a mate"}
        print(f"  {kind:6} {count:5}  {label.get(kind, 'unrecognised')}")
    if example_names:
        print("\nfilenames of the first library:")
        for name in sorted(example_names):
            print("  " + name)

    if read_classes["R1"] != read_classes["R2"]:
        problems.append(
            f"read 1 files ({read_classes['R1']}) and read 2 files "
            f"({read_classes['R2']}) do not match")
    if read_classes["other"]:
        problems.append(
            f"{read_classes['other']} file(s) matched no read or index pattern")
    if read_classes["I1"] or read_classes["I2"]:
        print("\nindex reads are present in these datasets. merge_fastq.py "
              "pairs on _R1/_R2 only, so they are ignored downstream.")

    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print("  " + problem, file=sys.stderr)
        sys.exit(1)
    print("\nno problems; the download can proceed")


if __name__ == "__main__":
    main()
