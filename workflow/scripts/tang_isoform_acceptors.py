"""Every 3 prime splice site in Tang and Brooks 2020 Supplementary Data 2.

Tang AD, Soulette CM, van Baren MJ, et al. Nat Commun 11:1438 (2020).

326699 FLAIR isoform models in extended PSL, GRCh38 by way of GENCODE v24. The
first 21 columns are PSL. Column 24 is the productivity call from the longest
ORF, one of PRO, PTC, NGO and NST. Columns 25 to 33 are normalised expression
for CLL SF3B1(WT) 1 to 3, CLL SF3B1(K700E) 1 to 3 and B cell 1 to 3.

The acceptors are what this reads it for. A count of acceptors shared between
two studies has no denominator without the set of sites the other study could
have seen, and this file carries it: the exon blocks of every isoform give the
3 prime splice sites the CLL long reads detected. ADR 0023.

Usage is the acceptor's expression over its gene's, so it is a share of the gene
rather than a splice site PSI. Two acceptors of one competing pair do not sum to
one, since the gene total includes isoforms that use neither.

The file is 108 MB and is read in one streaming pass.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

STRAND = 8
NAME = 9
CHROM = 13
BLOCK_SIZES = 18
BLOCK_STARTS = 20
PRODUCTIVITY = 23
EXPRESSION = slice(24, 33)

PRODUCTIVE = "PRO"
GROUPS = ("wt", "k700e", "bcell")

COLUMNS = ["chrom", "strand", "acceptor", "gene_id", "isoforms",
           "unproductive_isoforms", "expr_wt", "expr_k700e", "expr_bcell",
           "gene_wt", "gene_k700e", "gene_bcell", "usage_wt", "usage_k700e",
           "delta_usage"]


def gene_of(name):
    """FLAIR names an isoform readid_geneid_productivity."""
    parts = name.split("_")
    return parts[1] if len(parts) > 2 else ""


def group_means(expression):
    """Mean normalised expression of the three samples of each group."""
    return tuple(sum(expression[start:start + 3]) / 3
                 for start in (0, 3, 6))


def acceptors_of(strand, sizes, starts):
    """Genomic 3 prime splice site of every intron of one isoform.

    On the plus strand that is the start of each block after the first. On the
    minus strand the transcript reads right to left, so it is the end of each
    block before the last. Both are written the way rMATS writes an acceptor
    here: a 0-based start, or an end that is one past the last exonic base.
    """
    if strand == "+":
        return starts[1:]
    return [start + size for start, size in zip(starts[:-1], sizes[:-1],
                                                strict=True)]


def blocks(field):
    return [int(value) for value in field.rstrip(",").split(",")]


def tally(handle):
    """Per acceptor and per gene expression, over the isoforms of one file."""
    per_acceptor = {}
    per_gene = defaultdict(lambda: [0.0, 0.0, 0.0])
    for line in handle:
        fields = line.rstrip("\n").split("\t")
        expression = [float(value) for value in fields[EXPRESSION]]
        means = group_means(expression)
        gene = gene_of(fields[NAME])
        gene_totals = per_gene[gene]
        for index, value in enumerate(means):
            gene_totals[index] += value
        starts = blocks(fields[BLOCK_STARTS])
        if len(starts) < 2:
            continue
        sizes = blocks(fields[BLOCK_SIZES])
        unproductive = int(fields[PRODUCTIVITY] != PRODUCTIVE)
        for site in acceptors_of(fields[STRAND], sizes, starts):
            key = (fields[CHROM], fields[STRAND], site, gene)
            record = per_acceptor.get(key)
            if record is None:
                record = per_acceptor[key] = [0, 0, 0.0, 0.0, 0.0]
            record[0] += 1
            record[1] += unproductive
            for index, value in enumerate(means):
                record[2 + index] += value
    return per_acceptor, per_gene


def rows(per_acceptor, per_gene):
    for (chrom, strand, site, gene), record in sorted(per_acceptor.items()):
        isoforms, unproductive, *expression = record
        totals = per_gene[gene]
        usage = [value / total if total else 0.0
                 for value, total in zip(expression, totals, strict=True)]
        yield {
            "chrom": chrom, "strand": strand, "acceptor": site,
            "gene_id": gene, "isoforms": isoforms,
            "unproductive_isoforms": unproductive,
            **{f"expr_{name}": round(value, 6)
               for name, value in zip(GROUPS, expression, strict=True)},
            **{f"gene_{name}": round(value, 6)
               for name, value in zip(GROUPS, totals, strict=True)},
            "usage_wt": round(usage[0], 6),
            "usage_k700e": round(usage[1], 6),
            "delta_usage": round(usage[1] - usage[0], 6),
        }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psl", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    with open(args.psl) as handle:
        per_acceptor, per_gene = tally(handle)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as out:
        writer = csv.DictWriter(out, COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows(per_acceptor, per_gene))
    sites = {key[:3] for key in per_acceptor}
    print(f"{len(sites)} acceptors over {len(per_gene)} genes, "
          f"{len(per_acceptor)} acceptor and gene pairs")


if __name__ == "__main__":
    main()
