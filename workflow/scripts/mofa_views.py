"""MOFA2 over the edited libraries: expression and one view per splicing class.

Samples are the libraries of --edits. Every other library, the controls and any
edit left out of --edits, takes no part in the fit and is projected onto its
weights afterwards. Views: logCPM of the genes DE in at least --min-edits of the
fitted edits, and PSI of the events called in at least --min-edits of them, split
by rMATS class (a class under --min-view-features joins `other splicing`). The
edited gene is excluded. Each feature is centred on the fitted libraries and each
view scaled to unit variance over them, here rather than inside mofapy2, so the
projected libraries can be put through the same transform. Factors are refit
over --seeds, leaving each edit out, and at --strict-edits. ADR 0042, ADR 0043,
ADR 0047.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.metrics import silhouette_score

TOP = 50


def as_flag(values):
    return values.astype(str).str.lower().isin(["true", "1"])


def edit_counts(calls, key, edits):
    """Number of the given edits each feature is called in."""
    return calls[calls["edit"].isin(edits)].groupby(key)["edit"].nunique()


def read_calls(de_calls_path, events_path, edits):
    """Gene and event counts over the given edits. A contrast is named after
    its edit, so the control against control contrast matches none of them."""
    events = pd.read_table(events_path)
    events["edit"] = events["contrast"].str.replace(r"_vs_.*$", "", regex=True)
    return (edit_counts(pd.read_table(de_calls_path), "gene_id", edits),
            edit_counts(events, "key", edits))


def read_views(logcpm_path, psi_path, samples_path, gene_counts, event_counts, min_edits,
               min_view_features, exclude_gene):
    """Raw views over every library, features called in at least min_edits edits."""
    samples = pd.read_table(samples_path)
    samples = samples[samples["qc_flag"].isna() | (samples["qc_flag"] == "")]
    condition = samples.set_index("sample_id")["condition_id"]

    logcpm = pd.read_table(logcpm_path)
    de_genes = gene_counts[gene_counts >= min_edits].index
    logcpm = logcpm[logcpm["gene_id"].isin(de_genes) & (logcpm["gene_name"] != exclude_gene)]
    info = logcpm[["gene_id", "gene_name", "regulator"]].set_index("gene_id")
    expression = (logcpm.drop(columns=["gene_name", "regulator", "n_edits"])
                  .set_index("gene_id").T)

    psi_long = pd.read_table(psi_path)
    called = event_counts[event_counts >= min_edits].index
    psi_long = psi_long[psi_long["key"].isin(called) & (psi_long["gene_name"] != exclude_gene)]
    psi = psi_long.pivot_table(index="sample_id", columns="key", values="psi")
    event_class = psi_long.drop_duplicates("key").set_index("key")["event"]
    event_gene = psi_long.drop_duplicates("key").set_index("key")["gene_name"]

    libraries = sorted(set(expression.index) & set(psi.index) & set(condition.index))
    views = {"expression": expression.loc[libraries]}
    other = []
    for cls in sorted(event_class.unique()):
        keys = [k for k in psi.columns if event_class[k] == cls]
        if len(keys) >= min_view_features:
            views[f"splicing {cls}"] = psi.loc[libraries, keys]
        else:
            other.extend(keys)
    if other:
        views["other splicing"] = psi.loc[libraries, other]
    names = {view: info["gene_name"] if view == "expression" else event_gene for view in views}
    regulators = set(info.index[as_flag(info["regulator"])])
    return views, names, regulators, condition.loc[libraries], libraries


def standardise(views, fitted):
    """Centre each feature on the fitted libraries, scale each view to unit
    variance over them, and apply the same transform to every library."""
    out = {}
    for view, m in views.items():
        reference = m.loc[fitted]
        keep = reference.std() > 0
        centred = m.loc[:, keep] - reference.loc[:, keep].mean()
        out[view] = centred / np.nanstd(centred.loc[fitted].to_numpy(dtype=float))
    return out


def fit(views, libraries, factors, seed, iterations):
    from mofapy2.run.entry_point import entry_point
    ent = entry_point()
    ent.set_data_options(scale_views=False, center_groups=False)
    ent.set_data_matrix(
        data=[[views[v].loc[libraries].to_numpy(dtype=float)] for v in views],
        views_names=list(views), groups_names=["libraries"],
        samples_names=[list(libraries)],
        features_names=[[f"{v}|{c}" for c in views[v].columns] for v in views])
    ent.set_model_options(factors=factors, spikeslab_weights=True, ard_factors=True,
                          ard_weights=True)
    ent.set_train_options(iter=iterations, convergence_mode="medium", dropR2=0.01,
                          startELBO=1, freqELBO=1, gpu_mode=False, seed=seed, verbose=False)
    ent.build()
    ent.run()
    z = np.asarray(ent.model.nodes["Z"].getExpectation())
    w = [np.asarray(e) for e in ent.model.nodes["W"].getExpectation()]
    return z, w


def project(views, libraries, w):
    """Least squares scores of libraries outside the fit, over their observed features."""
    loadings = np.vstack(w)
    scores = []
    for library in libraries:
        y = np.concatenate([views[v].loc[library].to_numpy(dtype=float) for v in views])
        observed = ~np.isnan(y)
        scores.append(np.linalg.lstsq(loadings[observed], y[observed], rcond=None)[0])
    return np.array(scores).reshape(len(libraries), loadings.shape[1])


def variance_explained(views, libraries, z, w):
    """R2 per view and factor over the fitted libraries, NaN ignored."""
    rows = []
    for m, view in enumerate(views):
        y = views[view].loc[libraries].to_numpy(dtype=float)
        observed = ~np.isnan(y)
        total = np.nansum(y ** 2)
        for k in range(z.shape[1]):
            fitted = np.outer(z[:, k], w[m][:, k])
            residual = np.where(observed, y - fitted, 0)
            rows.append({"view": view, "factor": k + 1,
                         "r2": max(0.0, 1 - np.sum(residual ** 2) / total)})
    return pd.DataFrame(rows)


def best_match(reference, other):
    """For each reference factor, max |r| with any factor of the other fit."""
    if other.shape[1] == 0:
        return np.zeros(reference.shape[1])
    r = np.corrcoef(reference.T, other.T)[: reference.shape[1], reference.shape[1]:]
    return np.nanmax(np.abs(r), axis=1)


def edit_groups(scores, max_groups=6):
    """Ward clustering of edits on their mean factor scores, k by silhouette."""
    values = (scores - scores.mean()) / scores.std().replace(0, 1)
    tree = linkage(values.to_numpy(), method="ward")
    best = (None, -1.0, 1)
    for k in range(2, min(max_groups, len(values) - 1) + 1):
        labels = fcluster(tree, k, criterion="maxclust")
        if len(set(labels)) < 2:
            continue
        s = silhouette_score(values.to_numpy(), labels)
        if s > best[1]:
            best = (labels, s, k)
    labels = best[0] if best[0] is not None else np.ones(len(values), dtype=int)
    return pd.DataFrame({"edit": values.index, "group": labels, "silhouette": best[1],
                         "groups": best[2]})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--logcpm", required=True)
    parser.add_argument("--library-psi", required=True)
    parser.add_argument("--pls-events", required=True, help="pls_events.tsv, for the direct flag")
    parser.add_argument("--significant-events", required=True)
    parser.add_argument("--de-calls", required=True, help="gene_id and edit of every DE call")
    parser.add_argument("--min-edits", type=int, default=2)
    parser.add_argument("--strict-edits", type=int, default=3)
    parser.add_argument("--exclude-gene", default="SF3B1")
    parser.add_argument("--samples", required=True)
    parser.add_argument("--allele-fraction", required=True)
    parser.add_argument("--edits", nargs="+", required=True, help="the fitted edits")
    parser.add_argument("--factors", type=int, default=10)
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--min-view-features", type=int, default=20)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    edits = set(args.edits)
    gene_counts, event_counts = read_calls(args.de_calls, args.significant_events, edits)
    raw, names, regulators, condition, libraries = read_views(
        args.logcpm, args.library_psi, args.samples, gene_counts, event_counts, args.min_edits,
        args.min_view_features, args.exclude_gene)
    edited = [s for s in libraries if condition[s] in edits]
    projected = [s for s in libraries if condition[s] not in edits]
    views = standardise(raw, edited)
    pd.DataFrame({"view": list(views), "features": [v.shape[1] for v in views.values()],
                  "libraries": len(edited)}).to_csv(out / "views.tsv", sep="\t", index=False)
    print({v: views[v].shape for v in views}, f"{len(edited)} fitted, {len(projected)} projected")

    z, w = fit(views, edited, args.factors, 1, args.iterations)
    k = z.shape[1]
    factor_names = [f"F{i + 1}" for i in range(k)]
    scores = pd.concat([pd.DataFrame(z, index=edited, columns=factor_names),
                        pd.DataFrame(project(views, projected, w), index=projected,
                                     columns=factor_names)])
    scores.insert(0, "fitted", scores.index.isin(edited))
    scores.insert(0, "condition", condition.loc[scores.index].values)
    scores.rename_axis("sample_id").to_csv(out / "factor_scores.tsv", sep="\t")
    variance = variance_explained(views, edited, z, w)
    variance["factor"] = "F" + variance["factor"].astype(str)
    variance.to_csv(out / "variance_explained.tsv", sep="\t", index=False)

    direct = pd.read_table(args.pls_events).set_index("key")["direct"]
    weights = []
    for m, view in enumerate(views):
        frame = pd.DataFrame(w[m], columns=factor_names)
        frame.insert(0, "feature", views[view].columns)
        frame.insert(1, "label", names[view].reindex(views[view].columns).values)
        frame.insert(0, "view", view)
        frame["direct"] = (direct.reindex(views[view].columns).fillna(False).values
                           if view.startswith(("splicing", "other")) else False)
        weights.append(frame)
    weights = pd.concat(weights, ignore_index=True)
    weights.to_csv(out / "weights.tsv", sep="\t", index=False)

    # Which side a factor's top features sit on: share of direct SF3B1 events
    # among its top splicing weights, regulators among its top gene weights.
    splicing = weights[weights["view"].str.contains("splicing")]
    genes = weights[weights["view"] == "expression"]
    lead = []
    for f in factor_names:
        top_events = splicing.reindex(splicing[f].abs().sort_values(ascending=False).index).head(TOP)
        top_genes = genes.reindex(genes[f].abs().sort_values(ascending=False).index).head(TOP)
        lead.append({"factor": f, "direct_share_top_events": float(top_events["direct"].mean()),
                     "regulator_share_top_genes": float(top_genes["feature"].isin(regulators).mean())})
    pd.DataFrame(lead).to_csv(out / "factor_lead.tsv", sep="\t", index=False)

    # Technical and dose covariates against every factor, over the fitted libraries.
    samples = pd.read_table(args.samples).set_index("sample_id")
    allele = pd.read_table(args.allele_fraction)
    allele = allele[as_flag(allele["own_site"])]
    dose = allele.set_index("sample_id")["alt_fraction"].reindex(edited)
    covariates = pd.DataFrame({
        "topped_up": samples.loc[edited, "pools"].astype(str).str.contains(",").astype(float),
        "allele_fraction": dose.values}, index=edited)
    covariate_r = pd.DataFrame(
        {c: [scores.loc[edited, f].corr(covariates[c]) for f in factor_names]
         for c in covariates}, index=factor_names)
    covariate_r.rename_axis("factor").to_csv(out / "factor_covariates.tsv", sep="\t")

    # Stability over seeds, without each edit, and at the stricter selection.
    stability = {"factor": factor_names}
    for seed in range(2, args.seeds + 1):
        other, _ = fit(views, edited, args.factors, seed, args.iterations)
        stability[f"seed_{seed}"] = best_match(z, other)
    pd.DataFrame(stability).to_csv(out / "stability_seeds.tsv", sep="\t", index=False)
    loo = {"factor": factor_names}
    for edit in sorted(edits):
        kept = [s for s in edited if condition[s] != edit]
        other, _ = fit(standardise(raw, kept), kept, args.factors, 1, args.iterations)
        loo[edit] = best_match(z[[edited.index(s) for s in kept]], other)
    pd.DataFrame(loo).to_csv(out / "stability_leave_one_edit_out.tsv", sep="\t", index=False)
    strict, _, _, _, _ = read_views(args.logcpm, args.library_psi, args.samples, gene_counts,
                                    event_counts, args.strict_edits, args.min_view_features,
                                    args.exclude_gene)
    other, _ = fit(standardise(strict, edited), edited, args.factors, 1, args.iterations)
    pd.DataFrame({"factor": factor_names, "strict_selection": best_match(z, other)}).to_csv(
        out / "sensitivity.tsv", sep="\t", index=False)

    # Edit groups on the factors that explain at least 2% of some view.
    shown = variance.groupby("factor")["r2"].max()
    shown = [f for f in factor_names if shown[f] >= 0.02]
    edit_scores = scores.loc[edited].groupby("condition")[factor_names].mean()
    edit_scores.rename_axis("edit").to_csv(out / "edit_scores.tsv", sep="\t")
    edit_groups(edit_scores[shown]).to_csv(out / "edit_groups.tsv", sep="\t", index=False)
    print(f"{k} factors; groups written")


if __name__ == "__main__":
    main()
