"""MOFA2 over the libraries: expression, regulators, and one view per splicing class.

Samples are the libraries. Views: logCPM of the recurrent DE genes that are not
splicing regulators, logCPM of the regulators, and PSI of the recurrent events
split by rMATS class (a class under --min-view-features joins `other splicing`).
Every feature is centred on the control libraries. Factors are refit over
--seeds and leaving each edit out; edits are grouped on their mean factor
scores. ADR 0042.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.metrics import silhouette_score

TOP = 50


def read_views(logcpm_path, psi_path, events_path, samples_path, edits, min_view_features):
    samples = pd.read_table(samples_path)
    samples = samples[samples["qc_flag"].isna() | (samples["qc_flag"] == "")]
    condition = samples.set_index("sample_id")["condition_id"]

    logcpm = pd.read_table(logcpm_path)
    info = logcpm[["gene_id", "gene_name", "regulator"]].set_index("gene_id")
    expression = logcpm.drop(columns=["gene_name", "regulator"]).set_index("gene_id").T

    psi_long = pd.read_table(psi_path)
    psi = psi_long.pivot_table(index="sample_id", columns="key", values="psi")
    event_class = psi_long.drop_duplicates("key").set_index("key")["event"]
    event_gene = psi_long.drop_duplicates("key").set_index("key")["gene_name"]

    libraries = sorted(set(expression.index) & set(psi.index) & set(condition.index))
    expression = expression.loc[libraries]
    psi = psi.loc[libraries]
    controls = [s for s in libraries if condition[s] not in edits]
    if not controls:
        raise SystemExit("no control libraries")

    def centred(m):
        m = m - m.loc[controls].mean()
        return m.loc[:, m.std() > 0]

    regulator = info["regulator"].astype(str).str.lower().isin(["true", "1"])
    views = {
        "expression": centred(expression.loc[:, ~regulator.reindex(expression.columns).values]),
        "regulators": centred(expression.loc[:, regulator.reindex(expression.columns).values]),
    }
    other = []
    for cls in sorted(event_class.unique()):
        keys = [k for k in psi.columns if event_class[k] == cls]
        if len(keys) >= min_view_features:
            views[f"splicing {cls}"] = centred(psi[keys])
        else:
            other.extend(keys)
    if other:
        views["other splicing"] = centred(psi[other])
    names = {"expression": info["gene_name"], "regulators": info["gene_name"]}
    for view in views:
        if view not in names:
            names[view] = event_gene
    return views, names, condition.loc[libraries], libraries


def fit(views, libraries, factors, seed, iterations):
    from mofapy2.run.entry_point import entry_point
    ent = entry_point()
    ent.set_data_options(scale_views=True)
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


def variance_explained(views, libraries, z, w):
    """R2 per view and factor, over the centred and view-scaled data, NaN ignored."""
    rows = []
    for m, view in enumerate(views):
        y = views[view].loc[libraries].to_numpy(dtype=float)
        y = y / np.nanstd(y)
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
    parser.add_argument("--samples", required=True)
    parser.add_argument("--allele-fraction", required=True)
    parser.add_argument("--edits", nargs="+", required=True)
    parser.add_argument("--factors", type=int, default=10)
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--min-view-features", type=int, default=20)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    edits = set(args.edits)
    views, names, condition, libraries = read_views(
        args.logcpm, args.library_psi, args.pls_events, args.samples, edits,
        args.min_view_features)
    pd.DataFrame({"view": list(views), "features": [v.shape[1] for v in views.values()],
                  "libraries": len(libraries)}).to_csv(out / "views.tsv", sep="\t", index=False)
    print({v: views[v].shape for v in views})

    z, w = fit(views, libraries, args.factors, 1, args.iterations)
    k = z.shape[1]
    factor_names = [f"F{i + 1}" for i in range(k)]
    scores = pd.DataFrame(z, index=libraries, columns=factor_names)
    scores.insert(0, "condition", condition.loc[libraries].values)
    scores.rename_axis("sample_id").to_csv(out / "factor_scores.tsv", sep="\t")
    variance = variance_explained(views, libraries, z, w)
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
    genes = weights[weights["view"].isin(["expression", "regulators"])]
    lead = []
    for f in factor_names:
        top_events = splicing.reindex(splicing[f].abs().sort_values(ascending=False).index).head(TOP)
        top_genes = genes.reindex(genes[f].abs().sort_values(ascending=False).index).head(TOP)
        lead.append({"factor": f, "direct_share_top_events": float(top_events["direct"].mean()),
                     "regulator_share_top_genes": float((top_genes["view"] == "regulators").mean())})
    pd.DataFrame(lead).to_csv(out / "factor_lead.tsv", sep="\t", index=False)

    # Technical and dose covariates against every factor.
    samples = pd.read_table(args.samples).set_index("sample_id")
    allele = pd.read_table(args.allele_fraction)
    allele = allele[allele["own_site"].astype(str).isin(["True", "true"])]
    dose = allele.set_index("sample_id")["alt_fraction"].reindex(libraries).fillna(0)
    covariates = pd.DataFrame({
        "topped_up": samples.loc[libraries, "pools"].astype(str).str.contains(",").astype(float),
        "allele_fraction": dose.values}, index=libraries)
    covariate_r = pd.DataFrame(
        {c: [np.corrcoef(scores[f], covariates[c])[0, 1] for f in factor_names]
         for c in covariates}, index=factor_names)
    covariate_r.rename_axis("factor").to_csv(out / "factor_covariates.tsv", sep="\t")

    # Stability over seeds and without each edit.
    stability = {"factor": factor_names}
    for seed in range(2, args.seeds + 1):
        other, _ = fit(views, libraries, args.factors, seed, args.iterations)
        stability[f"seed_{seed}"] = best_match(z, other)
    pd.DataFrame(stability).to_csv(out / "stability_seeds.tsv", sep="\t", index=False)
    loo = {"factor": factor_names}
    for edit in sorted(edits):
        kept = [s for s in libraries if condition[s] != edit]
        other, _ = fit({v: views[v].loc[kept] for v in views}, kept, args.factors, 1,
                       args.iterations)
        index = [libraries.index(s) for s in kept]
        loo[edit] = best_match(z[index], other)
    pd.DataFrame(loo).to_csv(out / "stability_leave_one_edit_out.tsv", sep="\t", index=False)

    # Edit groups on the factors that explain at least 2% of some view.
    shown = variance.groupby("factor")["r2"].max()
    shown = [f for f in factor_names if shown[f] >= 0.02]
    edit_scores = scores[scores["condition"].isin(edits)].groupby("condition")[factor_names].mean()
    edit_scores.rename_axis("edit").to_csv(out / "edit_scores.tsv", sep="\t")
    edit_groups(edit_scores[shown]).to_csv(out / "edit_groups.tsv", sep="\t", index=False)
    print(f"{k} factors; groups written")


if __name__ == "__main__":
    main()
