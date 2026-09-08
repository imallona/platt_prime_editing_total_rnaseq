"""Splicing events moved by one SF3B1 mutation group in one TCGA cohort.

OncoSplicing serves the SplAdder quantification of TCGA as one PSI matrix per
cohort. Zhang Y, et al. Nucleic Acids Res 50:D1340 (2022). Events are read
through the lifted catalogue of spladder_catalogue.py, so every moved event
carries the GRCh38 class key the rest of the sharing uses. ADR 0034, ADR 0035.

A group is one amino acid change in one cohort, over the patients carrying a
single missense SF3B1 call. An event counts as moved when the mean PSI of the
carriers differs from the mean of the wild type tumours by `delta`. The
universe of a cohort is every catalogue event quantified in enough tumours,
which the sharing reads as the events the group could have moved.
"""

import argparse
import csv

import pandas as pd

import sample_embedding as se

COLUMNS = ["change", "cohort", "n_carriers", "class", "key", "gene", "delta_psi"]
UNIVERSE_COLUMNS = ["cohort", "class", "key"]


def moved_events(values, carriers, wild, delta, min_present):
    """Signed carrier minus wild type PSI difference per event, over the
    events present in min_present carriers and wild type tumours; None when
    the cohort has too few of either."""
    if len(carriers) < 1 or len(wild) < min_present:
        return None
    readable = (values[carriers].notna().sum(axis=1) >= min(len(carriers), min_present)) \
        & (values[wild].notna().sum(axis=1) >= min_present)
    difference = values.loc[readable, carriers].mean(axis=1) \
        - values.loc[readable, wild].mean(axis=1)
    return difference[difference.abs() >= delta]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psi", required=True, help="one cohort's PSI matrix")
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--mutations", required=True, help="the SF3B1 calls")
    parser.add_argument("--catalogue", required=True)
    parser.add_argument("--lifted", required=True)
    parser.add_argument("--residues", default="",
                        help="comma separated; empty takes every residue")
    parser.add_argument("--delta-psi", type=float, default=0.10)
    parser.add_argument("--min-carriers", type=int, default=1)
    parser.add_argument("--min-present", type=int, default=10,
                        help="tumours with a value an event needs on each side")
    parser.add_argument("--output", required=True)
    parser.add_argument("--universe-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    calls = pd.read_table(args.mutations)
    residues = {r.strip() for r in args.residues.split(",") if r.strip()}
    header = [c.strip('"') for c in pd.read_table(args.psi, nrows=0).columns]
    table, _, _ = se.tcga_sample_table(header, args.cohort, calls, residues)
    wild = table.loc[table["status"] == se.WILD_TYPE, "sample_id"].tolist()

    spladder = se.spladder_keys(pd.read_table(args.catalogue), args.lifted)
    key_of = dict(zip(spladder["event"], spladder["key"], strict=True))
    class_of = dict(zip(spladder["key"], spladder["class"], strict=True))
    gene_of = dict(zip(spladder["key"], spladder["gene"], strict=True))
    values = se.tcga_psi(args.psi, set(key_of), table)
    values.index = [key_of[e] for e in values.index]
    values = values[~values.index.duplicated()]

    quantified = values[wild].notna().sum(axis=1) >= args.min_present
    with open(args.universe_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(UNIVERSE_COLUMNS)
        for key in values.index[quantified]:
            writer.writerow([args.cohort, class_of[key], key])

    rows = []
    carriers_by_change = table[table["status"] == se.CARRIER].groupby("change")
    for change, group in carriers_by_change:
        ids = group["sample_id"].tolist()
        if len(ids) < args.min_carriers:
            continue
        moved = moved_events(values, ids, wild, args.delta_psi, args.min_present)
        if moved is None:
            print(f"{change} in {args.cohort}: too few tumours to compare")
            continue
        for key, difference in moved.items():
            rows.append({"change": change, "cohort": args.cohort,
                         "n_carriers": len(ids), "class": class_of[key], "key": key,
                         "gene": gene_of[key], "delta_psi": round(float(difference), 4)})
        print(f"{change} in {args.cohort}: {len(ids)} carriers, {len(moved)} events moved")
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{args.cohort}: {int(quantified.sum())} events in the universe, "
          f"{len(rows)} moved event rows")


if __name__ == "__main__":
    main()
