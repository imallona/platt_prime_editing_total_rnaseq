import argparse
import csv
from collections import Counter
from pathlib import Path

ROLES = ("donor", "acceptor_major", "acceptor_minor")
OUT_COLUMNS = [
    "pair_id", "chrom", "strand", "donor", "acceptor_major", "acceptor_minor",
    "shift_nt", "minor_upstream",
]
UNMAPPED = "unmapped"
SPLIT_CONTIG = "sites on different contigs"
STRAND_FLIP = "strand changed"
SHIFT_CHANGED = "acceptor spacing changed"
INTRON_CHANGED = "donor to acceptor distance changed"
KEPT = "kept"


def read_lifted(path):
    lifted = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            fields = line.rstrip("\n").split("\t")
            lifted[fields[3]] = (fields[0], int(fields[1]), fields[5])
    return lifted


def read_pairs(path):
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for key in ("donor", "acceptor_major", "acceptor_minor", "shift_nt"):
                row[key] = int(row[key])
            yield row


def intron_length(donor, acceptor, strand):
    return acceptor - donor if strand == "+" else donor - acceptor


def check(pair, lifted):
    sites = {}
    for role in ROLES:
        site = lifted.get(f"{pair['pair_id']}|{role}")
        if site is None:
            return None, UNMAPPED
        sites[role] = site

    contigs = {site[0] for site in sites.values()}
    if len(contigs) != 1:
        return None, SPLIT_CONTIG

    strands = {site[2] for site in sites.values()}
    if len(strands) != 1 or strands.pop() != pair["strand"]:
        return None, STRAND_FLIP

    chrom = contigs.pop()
    donor = sites["donor"][1]
    major = sites["acceptor_major"][1]
    minor = sites["acceptor_minor"][1]

    if abs(minor - major) != pair["shift_nt"]:
        return None, SHIFT_CHANGED

    for role, acceptor in (("acceptor_major", major), ("acceptor_minor", minor)):
        before = intron_length(pair["donor"], pair[role], pair["strand"])
        after = intron_length(donor, acceptor, pair["strand"])
        if before != after:
            return None, INTRON_CHANGED

    return {
        "pair_id": pair["pair_id"], "chrom": chrom, "strand": pair["strand"],
        "donor": donor, "acceptor_major": major, "acceptor_minor": minor,
        "shift_nt": pair["shift_nt"], "minor_upstream": pair["minor_upstream"],
    }, KEPT


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--pairs", required=True)
    parser.add_argument("--lifted", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--min-kept-fraction", type=float, default=0.8)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    lifted = read_lifted(args.lifted)
    reasons = Counter()
    kept = []
    for pair in read_pairs(args.pairs):
        row, reason = check(pair, lifted)
        reasons[reason] += 1
        if row is not None:
            kept.append(row)

    total = sum(reasons.values())
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, OUT_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(kept)

    with open(args.report, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["reason", "pairs", "fraction"])
        for reason, count in reasons.most_common():
            writer.writerow([reason, count, f"{count / total:.4f}" if total else ""])

    for reason, count in reasons.most_common():
        print(f"{count:>8}  {reason}")

    fraction = reasons[KEPT] / total if total else 0.0
    if total and fraction < args.min_kept_fraction:
        raise SystemExit(
            f"only {fraction:.1%} of {total} pairs survived the liftover, below "
            f"{args.min_kept_fraction:.0%}. A loss this size is a wrong chain "
            "file or mismatched contig names rather than a property of the data.")


if __name__ == "__main__":
    main()
