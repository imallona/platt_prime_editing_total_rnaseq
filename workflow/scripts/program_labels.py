import argparse

import pandas as pd

DEPRECATED_PREFIX = "DEPRECATED_"


def read_markers(path):
    table = pd.read_table(path, comment="#")
    return {row["label"]: frozenset(g.strip() for g in row["genes"].split(","))
            for _, row in table.iterrows()}


def clean_symbol(symbol):
    text = str(symbol)
    return text[len(DEPRECATED_PREFIX):] if text.startswith(DEPRECATED_PREFIX) \
        else text


def program_genes(top_genes, depth):
    out = {}
    for index, column in enumerate(top_genes.columns):
        genes = [clean_symbol(g) for g in top_genes[column].head(depth)]
        out[f"program_{index}"] = [g for g in genes if g and g != "nan"]
    return out


def score_label(genes, markers):
    depth = len(genes)
    return sum((depth - rank) / depth
               for rank, gene in enumerate(genes) if gene in markers)


def label_programs(top_genes, markers, depth, min_hits):
    rows = []
    for program, genes in program_genes(top_genes, depth).items():
        scores = {label: score_label(genes, marker_set)
                  for label, marker_set in markers.items()}
        best = max(scores, key=scores.get) if scores else None
        hits = sum(1 for gene in genes if best and gene in markers[best])
        named = best if hits >= min_hits else None
        rows.append({
            "program": program,
            "label": named or "unnamed",
            "display": f"{program} ({named})" if named else program,
            "score": round(scores.get(best, 0.0), 3) if best else 0.0,
            "hits": hits,
            "top_genes": ", ".join(genes[:8]),
        })
    return pd.DataFrame(rows, columns=["program", "label", "display", "score",
                                       "hits", "top_genes"])


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--top-genes", required=True)
    parser.add_argument("--markers", required=True)
    parser.add_argument("--usage")
    parser.add_argument("--output", required=True)
    parser.add_argument("--depth", type=int, default=30)
    parser.add_argument("--min-hits", type=int, default=2)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    top_genes = pd.read_table(args.top_genes, index_col=0)
    labels = label_programs(top_genes, read_markers(args.markers), args.depth,
                              args.min_hits)

    if args.usage:
        columns = [c for c in pd.read_table(args.usage, nrows=1).columns
                   if c.startswith("program_")]
        if len(columns) != len(labels):
            raise SystemExit(
                f"{len(labels)} programs in {args.top_genes} against "
                f"{len(columns)} in {args.usage}. The two are matched by "
                "position, so a difference would label the wrong program.")

    labels.to_csv(args.output, sep="\t", index=False)
    named = (labels["label"] != "unnamed").sum()
    print(f"{named} of {len(labels)} programs named")
    for _, row in labels.iterrows():
        print(f"{row['program']}\t{row['label']}\t{row['top_genes']}")


if __name__ == "__main__":
    main()
