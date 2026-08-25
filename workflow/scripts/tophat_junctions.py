"""Competing acceptor pairs from TopHat junctions.bed files.

E-MTAB-4097 (Alsafadi et al. 2016, Nat Commun 7:10615) ships one junctions.bed
per tumour. In that format `chromStart` and `chromEnd` span the junction
including its two anchor blocks, so the intron runs from
`chromStart + blockSizes[0]` to `chromEnd - blockSizes[1]`. Column 5 is the
supporting read count.

Two junctions sharing a donor and differing in acceptor are the A3SS geometry.
The ratio of their counts is the usage of one acceptor over the pair, which is
what PSI measures for an A3SS event.

Pairs are formed in hg19, the build the files are in, because pairing needs the
donors to be identical. The sites are lifted afterwards and the spacing checked.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

PAIR_COLUMNS = [
    "pair_id", "chrom", "strand", "donor", "acceptor_major", "acceptor_minor",
    "shift_nt", "minor_upstream",
]
USAGE_COLUMNS = ["pair_id", "sample", "reads_major", "reads_minor", "psi_minor"]


def read_junctions(path):
    """Intron coordinates and read counts from one junctions.bed.

    Yields (chrom, intron_start, intron_end, reads, strand), 0-based half open.
    """
    with open(path) as handle:
        for line in handle:
            if line.startswith(("track", "#", "browser")) or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            reads, strand = int(fields[4]), fields[5]
            left, right = (int(x) for x in fields[10].split(","))
            yield chrom, start + left, end - right, reads, strand


def splice_sites(chrom, intron_start, intron_end, strand):
    """Donor and acceptor of one intron, in transcript orientation.

    On the plus strand the donor is the low coordinate. The acceptor is the
    first exonic base after the intron, which is `intron_end` on the plus strand
    and `intron_start - 1` on the minus.
    """
    if strand == "+":
        return intron_start, intron_end
    return intron_end - 1, intron_start - 1


def collect(paths, sample_of):
    """Read counts per (chrom, strand, donor, acceptor) per sample."""
    counts = defaultdict(dict)
    for path in paths:
        sample = sample_of(path)
        for chrom, start, end, reads, strand in read_junctions(path):
            if strand not in ("+", "-"):
                continue
            donor, acceptor = splice_sites(chrom, start, end, strand)
            counts[(chrom, strand, donor, acceptor)][sample] = reads
    return counts


def pairs(counts, min_shift, max_shift):
    """Competing acceptor pairs, one row per donor and alternative acceptor.

    The acceptor with the most reads summed over samples is the major one; every
    other acceptor of that donor inside the shift window is a minor one. Ties go
    to the lower coordinate so the choice does not depend on dict order.
    """
    by_donor = defaultdict(list)
    for (chrom, strand, donor, acceptor), per_sample in counts.items():
        by_donor[(chrom, strand, donor)].append((acceptor, per_sample))

    for (chrom, strand, donor), acceptors in sorted(by_donor.items()):
        if len(acceptors) < 2:
            continue
        major, _ = max(acceptors, key=lambda a: (sum(a[1].values()), -a[0]))
        for acceptor, _ in sorted(acceptors):
            if acceptor == major:
                continue
            shift = abs(acceptor - major)
            if not min_shift <= shift <= max_shift:
                continue
            # Upstream means into the intron, away from the exon: the lower
            # coordinate on the plus strand and the higher on the minus.
            upstream = acceptor < major if strand == "+" else acceptor > major
            yield {
                "pair_id": f"{chrom}:{strand}:{donor}:{major}:{acceptor}",
                "chrom": chrom, "strand": strand, "donor": donor,
                "acceptor_major": major, "acceptor_minor": acceptor,
                "shift_nt": shift, "minor_upstream": upstream,
            }


def usage(pair, counts):
    """Reads on each acceptor of a pair, per sample, with the minor fraction.

    A sample contributes a row when either acceptor has a read. An acceptor with
    no read in a sample counts zero rather than dropping the sample, since a
    cryptic site absent from the wild type is the observation.
    """
    key = (pair["chrom"], pair["strand"], pair["donor"])
    major = counts.get((*key, pair["acceptor_major"]), {})
    minor = counts.get((*key, pair["acceptor_minor"]), {})
    for sample in sorted(set(major) | set(minor)):
        big, small = major.get(sample, 0), minor.get(sample, 0)
        total = big + small
        yield {
            "pair_id": pair["pair_id"], "sample": sample,
            "reads_major": big, "reads_minor": small,
            "psi_minor": small / total if total else "",
        }


def sites_bed(pair_rows):
    """The three splice sites of every pair, as 1 bp BED features.

    Lifted one at a time rather than as an interval: an interval can lift while
    its interior changes, which would move an acceptor without any sign.
    """
    seen = set()
    for pair in pair_rows:
        for role in ("donor", "acceptor_major", "acceptor_minor"):
            position = pair[role]
            name = f"{pair['pair_id']}|{role}"
            if name in seen:
                continue
            seen.add(name)
            yield (pair["chrom"], position, position + 1, name, 0,
                   pair["strand"])


def sample_from_filename(path):
    """The sample prefix, as the SDRF writes it: A133T5.junctions.bed."""
    return Path(path).name.split(".")[0]


def write_rows(path, rows, columns):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--junctions", nargs="+", required=True)
    parser.add_argument("--pairs", required=True)
    parser.add_argument("--usage", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--min-shift", type=int, default=10)
    parser.add_argument("--max-shift", type=int, default=30)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    counts = collect(args.junctions, sample_from_filename)
    pair_rows = list(pairs(counts, args.min_shift, args.max_shift))
    write_rows(args.pairs, pair_rows, PAIR_COLUMNS)

    usage_rows = [row for pair in pair_rows for row in usage(pair, counts)]
    write_rows(args.usage, usage_rows, USAGE_COLUMNS)

    Path(args.bed).parent.mkdir(parents=True, exist_ok=True)
    with open(args.bed, "w", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerows(sites_bed(pair_rows))

    print(f"{len(args.junctions)} samples, {len(counts)} junctions, "
          f"{len(pair_rows)} pairs, {len(usage_rows)} usage rows")


if __name__ == "__main__":
    main()
