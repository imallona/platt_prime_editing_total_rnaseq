import argparse
import os.path as op
import re

import numpy as np
import pandas as pd

CONTRAST_SUFFIX = re.compile(r"_vs_.*$")
PREFIX = "edger_dge_results_"


def condition_of(path):
    name = op.basename(path)
    return CONTRAST_SUFFIX.sub("", name[len(PREFIX):-len(".tsv")])


def read_bulk(paths):
    fold, fdr = {}, {}
    for path in paths:
        table = pd.read_table(path, usecols=["gene_name", "logFC", "logCPM",
                                             "FDR"])
        table = (table.sort_values("logCPM", ascending=False)
                 .drop_duplicates("gene_name").set_index("gene_name"))
        condition = condition_of(path)
        fold[condition] = table["logFC"]
        fdr[condition] = table["FDR"]
    return pd.DataFrame(fold), pd.DataFrame(fdr)


def read_screen(lfc_path, padj_path):
    lfc = pd.read_table(lfc_path, index_col=0)
    padj = pd.read_table(padj_path, index_col=0)
    shared = lfc.index.intersection(padj.index)
    columns = lfc.columns.intersection(padj.columns)
    return lfc.loc[shared, columns], padj.loc[shared, columns]


def read_pairs(path):
    table = pd.read_csv(path, sep="\t", comment="#")
    return dict(zip(table["condition_id"], table["screen_variant"],
                    strict=True))


def spearman_matrix(screen, bulk):
    ranked = lambda frame: (lambda r: (r - r.mean()) / r.std(ddof=0))(
        frame.rank())
    left, right = ranked(screen), ranked(bulk)
    return pd.DataFrame(left.T.values @ right.values / len(screen),
                        index=screen.columns, columns=bulk.columns)


def pair_table(matrix, gene_set, n_genes):
    long = matrix.stack().rename("rho").reset_index()
    long.columns = ["screen_edit", "bulk_edit", "rho"]
    long["pair"] = np.where(long["screen_edit"] == long["bulk_edit"],
                            "matched", "mismatched")
    long["gene_set"] = gene_set
    long["genes"] = n_genes
    return long[["gene_set", "screen_edit", "bulk_edit", "pair", "rho",
                 "genes"]]


def sign_agreement(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits, cut):
    rows = []
    for edit in edits:
        called = (screen_padj[edit] < cut) & (bulk_fdr[edit] < cut)
        both = called[called].index
        same = np.sign(screen_lfc.loc[both, edit]) == \
            np.sign(bulk_lfc.loc[both, edit])
        rows.append({"condition_id": edit, "genes_called_both": len(both),
                     "same_sign": int(same.sum()),
                     "fraction_same_sign": same.mean() if len(both) else np.nan})
    return pd.DataFrame(rows)


def sign_agreement_pairs(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits, cut):
    rows = []
    for screen_edit in edits:
        for bulk_edit in edits:
            called = (screen_padj[screen_edit] < cut) & (bulk_fdr[bulk_edit] < cut)
            both = called[called].index
            same = np.sign(screen_lfc.loc[both, screen_edit]) == \
                np.sign(bulk_lfc.loc[both, bulk_edit])
            rows.append({"screen_edit": screen_edit, "bulk_edit": bulk_edit,
                         "pair": "matched" if screen_edit == bulk_edit else "mismatched",
                         "genes_called_both": len(both), "same_sign": int(same.sum()),
                         "fraction_same_sign": same.mean() if len(both) else np.nan})
    return pd.DataFrame(rows)


def called_genes(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits, cut):
    frames = []
    for edit in edits:
        called = (screen_padj[edit] < cut) & (bulk_fdr[edit] < cut)
        both = called[called].index
        frames.append(pd.DataFrame({
            "condition_id": edit, "gene": both,
            "screen_lfc": screen_lfc.loc[both, edit].values,
            "screen_padj": screen_padj.loc[both, edit].values,
            "bulk_lfc": bulk_lfc.loc[both, edit].values,
            "bulk_fdr": bulk_fdr.loc[both, edit].values}))
    return pd.concat(frames, ignore_index=True)


def responsive_table(screen_lfc, bulk_lfc, responsive):
    bulk = bulk_lfc.loc[responsive].stack().rename("bulk_lfc")
    screen = screen_lfc.loc[responsive].stack().rename("screen_lfc")
    table = pd.concat([bulk, screen], axis=1).reset_index()
    table.columns = ["gene", "condition_id", "bulk_lfc", "screen_lfc"]
    return table.sort_values(["condition_id", "gene"], ignore_index=True)


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--screen-lfc", required=True)
    parser.add_argument("--screen-padj", required=True)
    parser.add_argument("--differential", required=True, nargs="+")
    parser.add_argument("--names", required=True)
    parser.add_argument("--controls", nargs="*", default=[])
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--signs-output", required=True)
    parser.add_argument("--sign-pairs-output", required=True)
    parser.add_argument("--genes-output", required=True)
    parser.add_argument("--responsive-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    bulk_lfc, bulk_fdr = read_bulk(args.differential)
    screen_lfc, screen_padj = read_screen(args.screen_lfc, args.screen_padj)
    variant_of = read_pairs(args.names)

    edits = [c for c in bulk_lfc.columns
             if c not in args.controls and c in variant_of
             and variant_of[c] in screen_lfc.columns]
    if not edits:
        raise SystemExit(
            f"no edit is in both {args.screen_lfc} and the bulk tables. "
            f"Check {args.names} against their column names.")

    genes = bulk_lfc.index.intersection(screen_lfc.index)
    bulk_lfc = bulk_lfc.loc[genes, edits]
    bulk_fdr = bulk_fdr.loc[genes, edits]
    screen_lfc = screen_lfc.loc[genes, [variant_of[e] for e in edits]]
    screen_padj = screen_padj.loc[genes, [variant_of[e] for e in edits]]
    screen_lfc.columns = edits
    screen_padj.columns = edits

    responsive = genes[bulk_fdr.lt(args.fdr).any(axis=1).values
                       & screen_padj.lt(args.fdr).any(axis=1).values]

    pairs = pd.concat([
        pair_table(spearman_matrix(screen_lfc, bulk_lfc), "all", len(genes)),
        pair_table(spearman_matrix(screen_lfc.loc[responsive],
                                   bulk_lfc.loc[responsive]),
                   "responsive", len(responsive)),
    ], ignore_index=True)
    pairs.to_csv(args.pairs_output, sep="\t", index=False)

    signs = sign_agreement(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits,
                           args.fdr)
    signs.to_csv(args.signs_output, sep="\t", index=False)
    sign_agreement_pairs(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits,
                         args.fdr).to_csv(args.sign_pairs_output, sep="\t", index=False)

    called_genes(screen_lfc, screen_padj, bulk_lfc, bulk_fdr, edits,
                 args.fdr).to_csv(args.genes_output, sep="\t", index=False)

    responsive_table(screen_lfc, bulk_lfc, responsive).to_csv(
        args.responsive_output, sep="\t", index=False)

    matched = pairs[(pairs["gene_set"] == "responsive")
                    & (pairs["pair"] == "matched")]
    best = sum(
        pairs[(pairs["gene_set"] == "responsive")
              & (pairs["screen_edit"] == edit)]
        .sort_values("rho", ascending=False)["bulk_edit"].iloc[0] == edit
        for edit in edits)
    print(f"{len(edits)} edits, {len(genes)} shared genes, "
          f"{len(responsive)} responsive")
    print(f"matched pair rho, responsive set: median "
          f"{matched['rho'].median():.3f}")
    print(f"the matched bulk edit is the closest of {len(edits)} for "
          f"{best} edits")


if __name__ == "__main__":
    main()
