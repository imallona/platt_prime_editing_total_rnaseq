"""Name each cNMF programme after the cell state its top genes belong to.

A programme is `program_7` in every table the factorisation writes, which does
not name the state it carries. The name comes from marker sets in
`config/cnmf_programme_markers.tsv`: the set whose genes appear highest in a
programme's top gene list wins, and a programme that matches nothing keeps its
number alone.

Derived rather than written down, so a refactorisation at a different k names
itself instead of carrying a mapping that has quietly gone stale.

The top gene table has one column per programme, in the order the usage table
names them, and the usage columns are `program_0` upward. The two are matched by
position and the count is checked, since a silent off-by-one would put the right
label on the wrong programme.
"""

import argparse

import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"


def read_markers(path):
    """Label to gene set, from the marker table."""
    table = pd.read_table(path, comment="#")
    return {row["label"]: frozenset(g.strip() for g in row["genes"].split(","))
            for _, row in table.iterrows()}


def clean_symbol(symbol):
    """The screen's tables carry a few symbols from an older annotation."""
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def programme_genes(top_genes, depth):
    """Programme name to its top `depth` genes, in rank order.

    Programmes are named by position, matching the usage table's program_0
    upward, because the top gene table numbers its columns from 1.
    """
    out = {}
    for index, column in enumerate(top_genes.columns):
        genes = [clean_symbol(g) for g in top_genes[column].head(depth)]
        out[f"program_{index}"] = [g for g in genes if g and g != "nan"]
    return out


def score_label(genes, markers):
    """Rank-weighted overlap between one programme's genes and one marker set.

    A hit at rank 1 counts 1 and a hit at the bottom of the list counts close to
    0, so a programme whose first genes are cell cycle beats one that carries a
    few cell cycle genes far down.
    """
    depth = len(genes)
    return sum((depth - rank) / depth
               for rank, gene in enumerate(genes) if gene in markers)


def label_programmes(top_genes, markers, depth, min_hits):
    """One row per programme: its label, the score behind it, its top genes."""
    rows = []
    for programme, genes in programme_genes(top_genes, depth).items():
        scores = {label: score_label(genes, marker_set)
                  for label, marker_set in markers.items()}
        best = max(scores, key=scores.get) if scores else None
        hits = sum(1 for gene in genes if best and gene in markers[best])
        named = best if hits >= min_hits else None
        rows.append({
            "programme": programme,
            "label": named or "unnamed",
            "display": f"{programme} ({named})" if named else programme,
            "score": round(scores.get(best, 0.0), 3) if best else 0.0,
            "hits": hits,
            "top_genes": ", ".join(genes[:8]),
        })
    return pd.DataFrame(rows, columns=["programme", "label", "display", "score",
                                       "hits", "top_genes"])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top-genes", required=True)
    parser.add_argument("--markers", required=True)
    parser.add_argument("--usage", help="checked for the same programme count")
    parser.add_argument("--output", required=True)
    # Deeper than this and the marker sets start matching on genes that are in
    # every programme.
    parser.add_argument("--depth", type=int, default=30)
    # One marker gene in a top gene list is a coincidence at these set sizes.
    parser.add_argument("--min-hits", type=int, default=2)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    top_genes = pd.read_table(args.top_genes, index_col=0)
    labels = label_programmes(top_genes, read_markers(args.markers), args.depth,
                              args.min_hits)

    if args.usage:
        columns = [c for c in pd.read_table(args.usage, nrows=1).columns
                   if c.startswith("program_")]
        if len(columns) != len(labels):
            raise SystemExit(
                f"{len(labels)} programmes in {args.top_genes} against "
                f"{len(columns)} in {args.usage}. The two are matched by "
                "position, so a difference would label the wrong programme.")

    labels.to_csv(args.output, sep="\t", index=False)
    named = (labels["label"] != "unnamed").sum()
    print(f"{named} of {len(labels)} programmes named")
    for _, row in labels.iterrows():
        print(f"{row['programme']}\t{row['label']}\t{row['top_genes']}")


if __name__ == "__main__":
    main()
