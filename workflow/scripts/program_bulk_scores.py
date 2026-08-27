"""Score each cNMF program in every bulk RNA-seq library.

The screen's programs are defined on single cells. This asks whether the same
gene sets move in the total RNA-seq of the matched edits, which is a different
measurement of the same edit rather than a second look at the same cells.

A program's score in one library is the mean z-score of its top genes, where
the z-score is taken per gene across libraries on log2 counts per million. Per
gene rather than per library, so a gene that is highly expressed everywhere does
not dominate the mean, and the score of a library is its position relative to the
other libraries rather than an absolute level.

Program genes are symbols and the counts are Ensembl ids, so the annotation's
own symbol table does the join. A symbol that maps to several ids has its counts
summed; a symbol absent from the annotation is dropped and counted in the log.

With --null-sets the same score is computed for random gene sets drawn to match
each program on size and on expression level, which is the bar a program has to
clear before its bulk score means anything. The draw does not preserve the
co-expression of a real program, so it is a floor and not a matched control.
"""

import argparse

import numpy as np
import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"


def clean_symbol(symbol):
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def program_genes(top_genes, depth):
    """Program name to its top `depth` symbols, matched by column position."""
    out = {}
    for index, column in enumerate(top_genes.columns):
        genes = [clean_symbol(g) for g in top_genes[column].head(depth)]
        out[f"program_{index}"] = sorted({g for g in genes if g and g != "nan"})
    return out


def counts_by_symbol(counts, symbols):
    """Counts per symbol, summing the ids that share one.

    STAR writes its own summary rows, which start with N_ and are not genes.
    """
    counts = counts[~counts.index.str.startswith("N_")]
    mapped = counts.join(symbols, how="inner")
    return mapped.groupby("gene_name").sum()


def log_cpm(counts):
    """log2 counts per million, with a pseudocount of one."""
    library_size = counts.sum(axis=0)
    return np.log2(counts.divide(library_size, axis=1) * 1e6 + 1)


def z_scores(values):
    """Per gene across libraries. A gene with no variance is dropped."""
    spread = values.std(axis=1, ddof=1)
    kept = values[spread > 0]
    return kept.sub(kept.mean(axis=1), axis=0).div(spread[spread > 0], axis=0)


def expression_bins(values, n_bins=10):
    """Each gene's expression decile, so a null set is drawn at the same level.

    Program genes are the top of a cNMF spectrum and are expressed well above
    the median, so an unmatched draw would compare them against near-silent
    genes whose z-scores are mostly noise.
    """
    mean_expression = values.mean(axis=1)
    return pd.qcut(mean_expression.rank(method="first"), n_bins, labels=False)


def matched_null_sets(present, bins, rng, draws):
    """`draws` gene sets of the same size and expression profile as `present`.

    A bin without enough genes left borrows from the nearest bins, so a set
    keeps its size instead of shrinking into an unusable null.
    """
    wanted = bins.loc[present].value_counts()
    by_bin = {b: bins.index[bins == b].to_numpy() for b in bins.unique()}
    out = []
    for _ in range(draws):
        taken = set(present)
        picked = []
        for b, size in wanted.items():
            pool = []
            for other in sorted(by_bin, key=lambda x: (abs(x - b), x)):
                pool.extend(g for g in by_bin[other] if g not in taken)
                if len(pool) >= size:
                    break
            chosen = rng.choice(pool, size=min(size, len(pool)), replace=False)
            taken.update(chosen)
            picked.extend(chosen)
        out.append(picked)
    return out


def score_null_sets(expression, genes_per_program, draws, seed):
    """The same score for the matched random sets, one row per draw and library."""
    bins = expression_bins(expression)
    rng = np.random.default_rng(seed)
    rows = []
    for program, genes in genes_per_program.items():
        present = [g for g in genes if g in expression.index]
        if not present:
            continue
        for draw, gene_set in enumerate(matched_null_sets(present, bins, rng,
                                                          draws)):
            means = expression.loc[gene_set].mean(axis=0)
            for sample_id, score in means.items():
                rows.append({"sample_id": sample_id, "program": program,
                             "draw": draw, "score": score})
    return pd.DataFrame(rows, columns=["sample_id", "program", "draw", "score"])


def score_libraries(expression, genes_per_program):
    """One score per library and program, with the genes behind it."""
    rows = []
    for program, genes in genes_per_program.items():
        present = [g for g in genes if g in expression.index]
        if not present:
            continue
        means = expression.loc[present].mean(axis=0)
        for sample_id, score in means.items():
            rows.append({"sample_id": sample_id, "program": program,
                         "score": score, "genes_used": len(present),
                         "genes_wanted": len(genes)})
    return pd.DataFrame(rows, columns=["sample_id", "program", "score",
                                       "genes_used", "genes_wanted"])


def with_conditions(scores, samples):
    condition = dict(zip(samples["sample_id"], samples["condition_id"],
                         strict=True))
    scores = scores.copy()
    scores["condition_id"] = scores["sample_id"].map(condition)
    return scores.dropna(subset=["condition_id"])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--symbols", required=True)
    parser.add_argument("--top-genes", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--output", required=True)
    # The same depth the program names are read at, so the score and the name
    # rest on one gene list.
    parser.add_argument("--depth", type=int, default=30)
    parser.add_argument("--null-sets", type=int, default=0,
                        help="matched random gene sets per program")
    parser.add_argument("--null-output")
    parser.add_argument("--seed", type=int, default=1)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    counts = pd.read_table(args.counts, index_col=0)
    symbols = pd.read_table(args.symbols, index_col=0)
    top_genes = pd.read_table(args.top_genes, index_col=0)
    samples = pd.read_table(args.samples)

    genes = program_genes(top_genes, args.depth)
    expression = z_scores(log_cpm(counts_by_symbol(counts, symbols)))
    scores = with_conditions(score_libraries(expression, genes), samples)
    scores.to_csv(args.output, sep="\t", index=False)

    if args.null_sets and args.null_output:
        null = with_conditions(
            score_null_sets(expression, genes, args.null_sets, args.seed),
            samples)
        null.to_csv(args.null_output, sep="\t", index=False)
        print(f"{args.null_sets} matched null sets per program")

    per_program = scores.groupby("program")[["genes_used", "genes_wanted"]] \
        .first()
    dropped = (per_program["genes_wanted"] - per_program["genes_used"]).sum()
    print(f"{scores['sample_id'].nunique()} libraries, "
          f"{scores['program'].nunique()} programs, "
          f"{dropped} program genes absent from the annotation")


if __name__ == "__main__":
    main()
