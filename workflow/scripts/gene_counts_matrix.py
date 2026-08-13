"""Turn STAR ReadsPerGene.out.tab files into one gene by library count matrix.

STAR writes one table per library and pool, with three count columns: reads
counted without regard to strand, reads on the first read's strand, and reads on
the second read's. Which one is right is a property of the kit, so the column is
chosen by the measured strandedness rather than guessed. infer_strandedness
reports what the libraries actually are; this reads the same value from config.

A library sequenced in two pools has two tables. They are a top up of one
library, not two samples, so their counts are summed, which is what merging
their BAMs does for every other readout.

The four N_ rows STAR puts at the top are not genes. They go to a separate
table, because the share of reads with no feature is the first thing to look at
when a count matrix is thin.
"""

import argparse
from pathlib import Path

import pandas as pd

# Column offsets within ReadsPerGene.out.tab, after the gene id.
STRAND_COLUMNS = {"unstranded": 1, "forward": 2, "reverse": 3}

SUMMARY_ROWS = ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")


def read_counts(path, column):
    """Gene counts and the N_ rows of one ReadsPerGene.out.tab, as two Series."""
    table = pd.read_table(path, header=None, index_col=0,
                          usecols=[0, column], names=["gene_id", "count"])
    counts = table["count"]
    is_summary = counts.index.isin(SUMMARY_ROWS)
    return counts[~is_summary], counts[is_summary]


def sample_of(path):
    """results/align/pass2/<sample>/<pool>/ReadsPerGene.out.tab."""
    return Path(path).parent.parent.name


def build(paths, strandedness):
    column = STRAND_COLUMNS[strandedness]
    genes = {}
    summaries = {}
    for path in paths:
        sample = sample_of(path)
        counts, summary = read_counts(path, column)
        if sample not in genes:
            genes[sample] = counts
            summaries[sample] = summary
            continue
        # Same library, another pool. STAR writes the genes of one annotation in
        # one order, so anything else means the pools were counted against
        # different references and the sum would align the wrong rows.
        if not counts.index.equals(genes[sample].index):
            raise ValueError(
                f"genes differ between the pools of {sample}: {path} has "
                f"{len(counts)} genes against {len(genes[sample])}, first "
                f"mismatch at "
                f"{next(iter(counts.index.symmetric_difference(genes[sample].index)), 'a reordering')}")
        genes[sample] = genes[sample] + counts
        summaries[sample] = summaries[sample] + summary

    first = next(iter(genes.values())).index
    for sample, counts in genes.items():
        if not counts.index.equals(first):
            raise ValueError(f"genes differ between libraries: {sample}")

    matrix = pd.DataFrame(genes).sort_index(axis=1).astype("int64")
    matrix.index.name = "gene_id"

    assigned = pd.DataFrame(summaries).sort_index(axis=1)
    assigned.loc["N_assigned"] = matrix.sum()
    assigned.index.name = "category"
    return matrix, assigned


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", required=True,
                        help="ReadsPerGene.out.tab files, any number per library")
    parser.add_argument("--strandedness", required=True,
                        choices=sorted(STRAND_COLUMNS))
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--assignment", required=True)
    args = parser.parse_args()

    matrix, assigned = build(args.counts, args.strandedness)
    matrix.to_csv(args.matrix, sep="\t")
    assigned.to_csv(args.assignment, sep="\t")


if __name__ == "__main__":
    main()
