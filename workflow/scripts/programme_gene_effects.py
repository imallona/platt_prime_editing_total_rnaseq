"""Bulk differential expression and cryptic acceptor counts, per programme gene.

The programme scores say whether a gene set moves as a set. This is the gene
level under them: for every gene that defines a programme, its log2 fold change
in each edit against the intergenic controls, and how many cryptic 3 prime
acceptor events were called in that gene for the same edit.

The two columns answer different questions. A programme whose genes move in the
bulk is one the total RNA-seq carries. A programme whose genes also carry the
splicing phenotype is one where the same genes are doing both, which is a
stronger statement than the two effects merely correlating across edits.

One row per programme, gene and edit. A gene that defines two programmes appears
under each.
"""

import argparse
import os.path as op
import re

import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"
CONTRAST_SUFFIX = re.compile(r"_vs_.*$")


def clean_symbol(symbol):
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def programme_genes(top_genes, depth):
    """Programme name to its top `depth` symbols, matched by column position."""
    out = {}
    for index, column in enumerate(top_genes.columns):
        genes = [clean_symbol(g) for g in top_genes[column].head(depth)]
        out[f"program_{index}"] = [g for g in genes if g and g != "nan"]
    return out


def condition_of(contrast):
    return CONTRAST_SUFFIX.sub("", str(contrast))


def read_differential_expression(paths):
    """gene, condition, logFC and FDR, from one edgeR table per contrast.

    The condition is taken from the file name, which is how every other rule in
    the workflow names a contrast.
    """
    frames = []
    for path in paths:
        contrast = op.basename(path)
        contrast = contrast[len("edger_dge_results_"):-len(".tsv")]
        table = pd.read_table(path, usecols=["gene_name", "logFC", "FDR"])
        table["condition_id"] = condition_of(contrast)
        table["contrast"] = contrast
        frames.append(table)
    if not frames:
        return pd.DataFrame(columns=["gene_name", "logFC", "FDR",
                                     "condition_id", "contrast"])
    return pd.concat(frames, ignore_index=True)


def cryptic_counts(sites, role="cryptic"):
    """Cryptic acceptor events per gene and edit."""
    selected = sites[sites["role"] == role].copy()
    selected["condition_id"] = selected["contrast"].map(condition_of)
    return (selected.groupby(["condition_id", "gene_symbol"])["event_id"]
            .nunique().reset_index(name="cryptic_events"))


COLUMNS = ["programme", "gene", "condition_id", "logFC", "FDR",
           "cryptic_events"]


def gene_effects(genes_per_programme, expression, cryptic):
    """One row per programme, gene and edit."""
    membership = pd.DataFrame(
        [{"programme": programme, "gene": gene}
         for programme, genes in genes_per_programme.items()
         for gene in genes])
    if membership.empty:
        return pd.DataFrame(columns=COLUMNS)

    joined = membership.merge(expression, left_on="gene",
                              right_on="gene_name", how="inner")
    joined = joined.merge(
        cryptic, left_on=["condition_id", "gene"],
        right_on=["condition_id", "gene_symbol"], how="left")
    joined["cryptic_events"] = joined["cryptic_events"].fillna(0).astype(int)
    return joined[COLUMNS].sort_values(["programme", "gene", "condition_id"])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top-genes", required=True)
    parser.add_argument("--differential", nargs="+", required=True,
                        help="one edgeR result table per contrast")
    parser.add_argument("--sites", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--depth", type=int, default=30)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    genes = programme_genes(pd.read_table(args.top_genes, index_col=0),
                            args.depth)
    expression = read_differential_expression(args.differential)
    cryptic = cryptic_counts(pd.read_table(args.sites))
    effects = gene_effects(genes, expression, cryptic)
    effects.to_csv(args.output, sep="\t", index=False)

    wanted = sum(len(g) for g in genes.values())
    print(f"{effects['gene'].nunique()} genes of {wanted} programme slots, "
          f"{effects['condition_id'].nunique()} edits, "
          f"{int((effects['cryptic_events'] > 0).sum())} gene and edit pairs "
          "with a cryptic acceptor")


if __name__ == "__main__":
    main()
