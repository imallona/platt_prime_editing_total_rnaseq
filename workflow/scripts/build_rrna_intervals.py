"""Picard interval list of the ribosomal genes in a GENCODE annotation.

Covers nuclear rRNA, the rRNA pseudogenes and the mitochondrial Mt_rRNA genes,
which are usually what survives a Ribo-Zero depletion.

The header comes from chrom.sizes so its sequence names and order match the
genome STAR was indexed from. Picard rejects an interval on a sequence its
dictionary does not carry.
"""

import argparse
import re
from pathlib import Path

RIBOSOMAL_TYPES = {"rRNA", "rRNA_pseudogene", "Mt_rRNA"}
ATTRIBUTE_PATTERN = re.compile(r'(\S+) "([^"]*)"')


def read_sequences(path):
    """Sequence name to length, in the order chrom.sizes lists them."""
    sequences = {}
    with open(path) as handle:
        for line in handle:
            name, length = line.split()[:2]
            sequences[name] = int(length)
    return sequences


def parse_attributes(field):
    return dict(ATTRIBUTE_PATTERN.findall(field))


def ribosomal_intervals(gtf_path, sequences):
    intervals = []
    skipped = 0
    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes = parse_attributes(fields[8])
            # gene_type is GENCODE, gene_biotype is plain Ensembl.
            gene_type = attributes.get("gene_type") or attributes.get("gene_biotype")
            if gene_type not in RIBOSOMAL_TYPES:
                continue
            if fields[0] not in sequences:
                skipped += 1
                continue
            name = attributes.get("gene_name") or attributes.get("gene_id", "rRNA")
            intervals.append((fields[0], int(fields[3]), int(fields[4]),
                              fields[6], name))
    return intervals, skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--chrom-sizes", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    sequences = read_sequences(args.chrom_sizes)
    intervals, skipped = ribosomal_intervals(args.gtf, sequences)
    if not intervals:
        raise SystemExit(
            f"no gene of type {sorted(RIBOSOMAL_TYPES)} in {args.gtf}; "
            "PCT_RIBOSOMAL_BASES would be empty"
        )

    order = list(sequences)
    intervals.sort(key=lambda row: (order.index(row[0]), row[1]))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as handle:
        handle.write("@HD\tVN:1.6\tSO:coordinate\n")
        for name, length in sequences.items():
            handle.write(f"@SQ\tSN:{name}\tLN:{length}\n")
        for chrom, start, end, strand, name in intervals:
            handle.write(f"{chrom}\t{start}\t{end}\t{strand}\t{name}\n")

    print(f"{len(intervals)} ribosomal intervals written")
    if skipped:
        print(f"{skipped} skipped, on sequences absent from {args.chrom_sizes}")


if __name__ == "__main__":
    main()
