"""Map each library to its openBIS datasets, one row per dataset.

Nothing on a dataset names the sequencing pool, so it is derived. A pool is a
space level sample of type POOL, and a library lists its pools in `parents`.
Datasets carry only the experiment, which is the same for every pool. What
separates them is the sequencing run, encoded in the fastq filename as
GFB-<id>_<run>_<lane>_<name>_S<n>_L00<lane>_R<mate>_001.fastq.gz.

A run seen in a library that belongs to one pool belongs to that pool; the rest
are attributed to the pool only their libraries carry. The mapping is asserted
unambiguous, and the per library read counts are checked against the facility's
Total_PF_clusters, before the table is accepted.

The table is meant to be committed, so the download needs no network access to
reproduce and any later change shows up as a diff.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

from openbis_download import connect, disconnect

COLUMNS = [
    "sample_id",
    "library_name",
    "openbis_sample_permid",
    "openbis_sample_identifier",
    "pool",
    "run",
    "lane",
    "dataset_permid",
    "n_files",
    "n_reads",
]

FASTQ_RUN = re.compile(r"^GFB-\d+_(?P<run>\d+)_(?P<lane>\d+)_")


def tail(identifier):
    """POOL-1507 from /BSSE_PLATT/POOL-1507."""
    return str(identifier).rstrip("/").split("/")[-1]


def as_datasets(result, openbis):
    if isinstance(result, pd.DataFrame):
        return [openbis.get_dataset(p) for p in result["permId"]]
    return list(result or [])


def fastq_names(dataset, suffix):
    files = dataset.get_files()
    paths = (files["pathInDataSet"].tolist() if isinstance(files, pd.DataFrame)
             else [f["pathInDataSet"] for f in files])
    return [p.rsplit("/", 1)[-1] for p in paths if str(p).endswith(suffix)]


def run_and_lane(names):
    for name in sorted(names):
        match = FASTQ_RUN.match(name)
        if match:
            return match["run"], match["lane"]
    return None, None


def collect(openbis, samples, dataset_type, suffix):
    """One record per dataset, with the run but not yet the pool."""
    records, problems = [], []
    for _, sample in samples.iterrows():
        sample_id = sample["sample_id"]
        try:
            library = openbis.get_sample(sample["openbis_sample_permid"])
            datasets = as_datasets(library.get_datasets(type=dataset_type), openbis)
        except Exception as error:
            problems.append(f"{sample_id}: lookup failed ({error})")
            continue

        pools = sorted(tail(p) for p in (library.parents or []))
        declared = sorted(tail(p) for p in sample["pools"].split(","))
        if pools != declared:
            problems.append(
                f"{sample_id}: metadata says {declared}, openBIS parents say {pools}")

        for dataset in datasets:
            names = fastq_names(dataset, suffix)
            if not names:
                continue
            run, lane = run_and_lane(names)
            if run is None:
                problems.append(f"{sample_id}: no run in filename {names[0]}")
                continue
            records.append({
                "sample_id": sample_id,
                "library_name": sample["library_name"],
                "openbis_sample_permid": sample["openbis_sample_permid"],
                "openbis_sample_identifier": library.identifier,
                "pools": pools,
                "run": run,
                "lane": lane,
                "dataset_permid": dataset.permId,
                "n_files": len(names),
                "n_reads": int((dataset.props.all() or {}).get("number_reads") or 0),
            })
    return records, problems


def map_runs_to_pools(records):
    """Assign every run to exactly one pool, or explain why it cannot be done."""
    pool_sets_by_run = defaultdict(set)
    for record in records:
        pool_sets_by_run[record["run"]].add(tuple(record["pools"]))

    resolved, deferred, problems = {}, [], []
    for run, pool_sets in pool_sets_by_run.items():
        singles = {p[0] for p in pool_sets if len(p) == 1}
        if len(singles) == 1:
            resolved[run] = singles.pop()
        elif len(singles) > 1:
            problems.append(
                f"run {run} appears in libraries of several single pools "
                f"{sorted(singles)}")
        else:
            deferred.append((run, pool_sets))

    # A run seen only in multi-pool libraries belongs to whichever of their
    # shared pools no single-pool library uses.
    assigned = set(resolved.values())
    for run, pool_sets in deferred:
        shared = set.intersection(*(set(p) for p in pool_sets))
        candidates = shared - assigned
        if len(candidates) == 1:
            resolved[run] = candidates.pop()
        else:
            problems.append(
                f"run {run} cannot be attributed to one pool; "
                f"candidates {sorted(candidates) or sorted(shared)}")
    return resolved, problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--url", default="https://openbis-gfb.ethz.ch")
    parser.add_argument("--dataset-type", default="RAW_DATA")
    parser.add_argument("--suffix", default=".fastq.gz")
    parser.add_argument("--all", action="store_true",
                        help="resolve every library, not only the priority ones")
    args = parser.parse_args()

    samples = pd.read_table(args.samples, dtype=str)
    if not args.all:
        samples = samples[samples["priority"] == "TRUE"]

    openbis = connect(args.url)
    try:
        records, problems = collect(openbis, samples, args.dataset_type, args.suffix)
    finally:
        disconnect(openbis)

    run_pool, mapping_problems = map_runs_to_pools(records)
    problems += mapping_problems

    rows = []
    for record in records:
        pool = run_pool.get(record["run"])
        if pool is None:
            continue
        if pool not in record["pools"]:
            problems.append(
                f"{record['sample_id']}: run {record['run']} maps to {pool}, "
                f"not among its pools {record['pools']}")
        row = {k: v for k, v in record.items() if k != "pools"}
        row["pool"] = pool
        rows.append(row)

    table = pd.DataFrame(rows, columns=COLUMNS).sort_values(
        ["sample_id", "pool", "run", "lane"])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)

    print("run to pool:")
    for run, pool in sorted(run_pool.items(), key=lambda x: (x[1], x[0])):
        print(f"  {run:12} {pool}")
    print(f"\n{len(table)} datasets for {table['sample_id'].nunique()} libraries")
    print(table.groupby("pool").agg(
        datasets=("dataset_permid", "size"),
        libraries=("sample_id", "nunique"),
        reads=("n_reads", "sum")).to_string())

    # openBIS read counts must add up to the facility's cluster count, or some
    # dataset is missing from the table.
    declared = dict(zip(samples["sample_id"], samples["pf_clusters"].astype(int),
                        strict=True))
    observed = table.groupby("sample_id")["n_reads"].sum().to_dict()
    for sample_id, expected in declared.items():
        got = observed.get(sample_id, 0)
        if got != expected:
            problems.append(
                f"{sample_id}: openBIS reads {got} against "
                f"Total_PF_clusters {expected}")

    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print("  " + problem, file=sys.stderr)
        sys.exit("the table was written for inspection but must not be used")
    print("\nevery library matches its Total_PF_clusters")


if __name__ == "__main__":
    main()
