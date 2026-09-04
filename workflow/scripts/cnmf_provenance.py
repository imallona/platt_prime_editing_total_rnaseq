"""Which matrix cNMF's top gene table is ranked on, and how the columns line up.

The workflow reads `top_genes.k_15.dt_0_35.tsv` and names each program by its
top genes, but the file records neither what it was ranked on nor which column
is which program. cNMF writes two candidates beside it: `spectra_scores`, the
z-scored spectra, and `loadings`, the raw ones. They give different lists, since
ranking on the raw loadings ranks on absolute expression and returns the
housekeeping genes.

Program numbers are matched by position, the usage table numbering from 0 and
the top gene table from 1. This checks that mapping in order rather than in
count, which is what ADR 0016 said it could not do.

Usage rows are checked to sum to one, so a raw usage matrix substituted for the
normalised one is caught rather than silently rescaling every mean.
"""

import argparse

import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"


def clean_symbol(symbol):
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def ranked_genes(matrix, program, depth):
    """The `depth` highest scoring genes of one program, best first."""
    return [clean_symbol(gene) for gene in
            matrix.loc[program].sort_values(ascending=False).index[:depth]]


def compare(top_genes, matrix, depth):
    """Per program: the order matches, and how many of the top genes are shared."""
    rows = []
    for position, column in enumerate(top_genes.columns):
        program = matrix.index[position]
        observed = [clean_symbol(gene) for gene in top_genes[column][:depth]]
        expected = ranked_genes(matrix, program, depth)
        rows.append({"program": program, "column": column,
                     "same_order": expected == observed,
                     "shared": len(set(expected) & set(observed))})
    return pd.DataFrame(rows)


COLUMNS = ["program", "column", "depth", "same_order_spectra_scores",
           "shared_spectra_scores", "same_order_loadings", "shared_loadings"]


def verdict(top_genes, scores, loadings, depth):
    table = compare(top_genes, scores, depth).rename(
        columns={"same_order": "same_order_spectra_scores",
                 "shared": "shared_spectra_scores"})
    against_loadings = compare(top_genes, loadings, depth)
    table["same_order_loadings"] = against_loadings["same_order"].values
    table["shared_loadings"] = against_loadings["shared"].values
    table["depth"] = depth
    return table[COLUMNS]


def usage_row_sums(path):
    """How far each cell's program usage is from summing to one."""
    usage = pd.read_table(path, index_col=0)
    return (usage.sum(axis=1) - 1).abs()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top-genes", required=True)
    parser.add_argument("--spectra-scores", required=True)
    parser.add_argument("--loadings", required=True)
    parser.add_argument("--usage", default="")
    parser.add_argument("--output", required=True)
    parser.add_argument("--depth", type=int, default=30)
    parser.add_argument("--usage-tolerance", type=float, default=1e-6)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    top_genes = pd.read_table(args.top_genes, index_col=0)
    scores = pd.read_table(args.spectra_scores, index_col=0)
    loadings = pd.read_table(args.loadings, index_col=0)

    if not (len(top_genes.columns) == len(scores.index) == len(loadings.index)):
        raise SystemExit(
            f"{len(top_genes.columns)} top gene columns against "
            f"{len(scores.index)} scored and {len(loadings.index)} loaded "
            "programs")
    if args.depth > len(top_genes):
        raise SystemExit(f"{args.top_genes} holds {len(top_genes)} genes per "
                         f"program, fewer than the depth {args.depth}")

    table = verdict(top_genes, scores, loadings, args.depth)
    table.to_csv(args.output, sep="\t", index=False)

    if not table["same_order_spectra_scores"].all():
        raise SystemExit(
            "the top genes are not the spectra scores in order for "
            f"{int((~table['same_order_spectra_scores']).sum())} programs. "
            "Either the columns are in another order or the file was ranked on "
            "something else; ADR 0016 rests on this.")
    print(f"top genes are the spectra scores in order for all "
          f"{len(table)} programs, at depth {args.depth}")
    print(f"the raw loadings share {table['shared_loadings'].max()} of the top "
          f"{args.depth} at most, so the two rankings are not interchangeable")

    if args.usage:
        drift = usage_row_sums(args.usage)
        if drift.max() > args.usage_tolerance:
            raise SystemExit(
                f"{int((drift > args.usage_tolerance).sum())} usage rows do "
                f"not sum to 1, the worst by {drift.max():.3g}. The normalised "
                "matrix is the one the per variant means are taken over.")
        print(f"{len(drift)} usage rows sum to 1 within "
              f"{args.usage_tolerance:g}")


if __name__ == "__main__":
    main()
