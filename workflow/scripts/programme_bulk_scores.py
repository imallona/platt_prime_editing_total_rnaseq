"""Score each cNMF programme in every bulk RNA-seq library.

The screen's programmes are defined on single cells. This asks whether the same
gene sets move in the total RNA-seq of the matched edits, which is a different
measurement of the same edit rather than a second look at the same cells.

A programme's score in one library is the mean z-score of its top genes, where
the z-score is taken per gene across libraries on log2 counts per million. Per
gene rather than per library, so a gene that is highly expressed everywhere does
not dominate the mean, and the score of a library is its position relative to the
other libraries rather than an absolute level.

Programme genes are symbols and the counts are Ensembl ids, so the annotation's
own symbol table does the join. A symbol that maps to several ids has its counts
summed; a symbol absent from the annotation is dropped and counted in the log.
"""

import argparse

import numpy as np
import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"


def clean_symbol(symbol):
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def programme_genes(top_genes, depth):
    """Programme name to its top `depth` symbols, matched by column position."""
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


def score_libraries(counts, symbols, genes_per_programme):
    """One score per library and programme, with the genes behind it."""
    expression = z_scores(log_cpm(counts_by_symbol(counts, symbols)))
    rows = []
    for programme, genes in genes_per_programme.items():
        present = [g for g in genes if g in expression.index]
        if not present:
            continue
        means = expression.loc[present].mean(axis=0)
        for sample_id, score in means.items():
            rows.append({"sample_id": sample_id, "programme": programme,
                         "score": score, "genes_used": len(present),
                         "genes_wanted": len(genes)})
    return pd.DataFrame(rows, columns=["sample_id", "programme", "score",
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
    # The same depth the programme names are read at, so the score and the name
    # rest on one gene list.
    parser.add_argument("--depth", type=int, default=30)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    counts = pd.read_table(args.counts, index_col=0)
    symbols = pd.read_table(args.symbols, index_col=0)
    top_genes = pd.read_table(args.top_genes, index_col=0)
    samples = pd.read_table(args.samples)

    genes = programme_genes(top_genes, args.depth)
    scores = with_conditions(score_libraries(counts, symbols, genes), samples)
    scores.to_csv(args.output, sep="\t", index=False)

    per_programme = scores.groupby("programme")[["genes_used", "genes_wanted"]] \
        .first()
    dropped = (per_programme["genes_wanted"] - per_programme["genes_used"]).sum()
    print(f"{scores['sample_id'].nunique()} libraries, "
          f"{scores['programme'].nunique()} programmes, "
          f"{dropped} programme genes absent from the annotation")


if __name__ == "__main__":
    main()
