"""Are the variants of the screen clustered, or spread along a continuum.

Silhouette picks the best k among k >= 2 and cannot say "one cluster", so
every test here is read against a null without cluster structure:

- dispersion: the share of per-cell program usage variance that lies between
  variants, against cells shuffled between variants with their counts kept;
  the same shuffle gives each variant's distance from the controls a null
- silhouette: the usual sweep over k, with the same null
- gap statistic: k = 1 allowed, against a uniform box over the principal
  components (Tibshirani et al. 2001) and against a Gaussian with the data's
  covariance
- SigClust at every split of the average linkage tree: the split's cluster
  index against 2-means on Gaussian data with the node's covariance (Liu et
  al. 2008), descending only below rejected nodes with the alpha of a node
  scaled by its size (Meinshausen 2008; Kimes et al. 2017)
- bootstrap: cells resampled within variant, the tree recut at k, Jaccard of
  each cluster with its best match (Hennig 2007), beside the same procedure on
  a null data set

Three data sets: mean usage per variant over the cells of one day, the same
over the cells mixscape called perturbed, and the regression coefficients of
the lab's analysis, which carry a standard error that stands in for cells.
Profiles are centred log ratios of usage against the intergenic controls, rows
standardised, so Euclidean distance follows 1 - Pearson across programs.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cut_tree, linkage, to_tree
from scipy.spatial.distance import squareform
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

CONTROL_PREFIX = "inter_"
PERTURBED_LEVEL = "KO"
PSEUDO_USAGE = 1e-4
TRUTHY = frozenset(("true", "1", "yes", "t"))


def truthy(column):
    if column.dtype == bool:
        return column
    return column.astype(str).str.strip().str.lower().isin(TRUTHY)


def read_usage(path, day):
    """Cells of one day by program, indexed by barcode without the day."""
    usage = pd.read_table(path)
    barcode = usage.columns[0]
    usage = usage[usage[barcode].str.endswith(f"-{day}")].copy()
    usage[barcode] = usage[barcode].str.rsplit("-", n=1).str[0]
    return usage.set_index(barcode)


def read_variant_by_cell(assignments_path, pegrna_path):
    """Barcode to variant name over the cells with exactly one tested guide."""
    names = pd.read_csv(pegrna_path, sep=";")
    variant_by_guide = dict(zip(names["target_name"], names["aa_name"], strict=True))
    assignments = pd.read_table(assignments_path, low_memory=False)
    single = assignments[(assignments["moi"].astype(int) == 1)
                         & truthy(assignments["tested"])]
    variant = single["assignment"].map(variant_by_guide)
    return pd.Series(variant.values, index=single["cell"].values).dropna()


def read_perturbed(path, day, level=PERTURBED_LEVEL):
    """Barcodes mixscape called perturbed on one day."""
    annotations = pd.read_table(path)
    called = annotations[(annotations["day"].astype(str) == day)
                         & (annotations["mixscape_class_global"] == level)]
    return set(called["barcode"].str.rsplit("-", n=1).str[0])


def tidy_variant(name):
    return name.replace("*", "ter")


def group_means(values, codes, n_groups):
    counts = np.bincount(codes, minlength=n_groups).astype(float)
    sums = np.column_stack([np.bincount(codes, weights=values[:, j], minlength=n_groups)
                            for j in range(values.shape[1])])
    return sums / counts[:, None]


def clr_against_controls(means, is_control):
    """Centred log ratio of mean usage, minus the mean over the control rows."""
    log_usage = np.log2(means + PSEUDO_USAGE)
    clr = log_usage - log_usage.mean(axis=1, keepdims=True)
    return clr - clr[is_control].mean(axis=0)


def standardise_rows(profiles):
    centred = profiles - profiles.mean(axis=1, keepdims=True)
    scale = centred.std(axis=1, ddof=1, keepdims=True)
    scale[scale == 0] = 1
    return centred / scale


def pearson_distance(profiles):
    return 1 - np.corrcoef(profiles)


def average_tree(profiles):
    distance = pearson_distance(profiles)
    np.fill_diagonal(distance, 0)
    distance = np.clip((distance + distance.T) / 2, 0, None)
    return linkage(squareform(distance, checks=False), method="average"), distance


def cut(tree, k):
    """Exactly k clusters; fcluster's maxclust can return fewer on ties."""
    return cut_tree(tree, n_clusters=k)[:, 0] + 1


class CellSet:
    """Per-cell usage with a variant per cell, for the resampling nulls."""

    def __init__(self, usage, variant_by_cell, min_cells):
        shared = usage.index.intersection(variant_by_cell.index)
        labels = variant_by_cell.loc[shared]
        counts = labels.value_counts()
        keep = counts.index[(counts >= min_cells) | counts.index.str.startswith(CONTROL_PREFIX)]
        labels = labels[labels.isin(keep)]
        self.values = usage.loc[labels.index].to_numpy(dtype=float)
        self.variants = np.array(sorted(labels.unique()))
        self.codes = pd.Categorical(labels, categories=self.variants).codes.astype(int)
        self.is_control = np.char.startswith(self.variants.astype(str), CONTROL_PREFIX)
        self.programs = list(usage.columns)
        self.counts = np.bincount(self.codes, minlength=len(self.variants))

    @property
    def n_cells(self):
        return len(self.codes)

    def profiles(self, codes=None):
        """CLR profiles of the non-control variants, from any cell labelling."""
        codes = self.codes if codes is None else codes
        means = group_means(self.values, codes, len(self.variants))
        return clr_against_controls(means, self.is_control)[~self.is_control]

    def shuffled_codes(self, rng):
        return rng.permutation(self.codes)

    def bootstrap_codes(self, rng):
        """Cells resampled within each variant; the codes stay, the rows move."""
        rows = np.empty(self.n_cells, dtype=int)
        start = 0
        order = np.argsort(self.codes, kind="stable")
        sorted_codes = self.codes[order]
        for code in range(len(self.variants)):
            members = order[sorted_codes == code]
            rows[start:start + len(members)] = rng.choice(members, len(members), replace=True)
            start += len(members)
        return rows

    def dispersion(self, codes=None):
        """Share of usage variance between variants, over all cells."""
        codes = self.codes if codes is None else codes
        means = group_means(self.values, codes, len(self.variants))
        between = (self.counts[:, None] * (means - self.values.mean(axis=0)) ** 2).sum()
        total = ((self.values - self.values.mean(axis=0)) ** 2).sum()
        return between / total


def control_distance(profiles):
    """Euclidean distance of each CLR profile from the control level, zero."""
    return np.sqrt((profiles ** 2).sum(axis=1))


def dispersion_tests(cells, permutations, rng):
    """Between-variant dispersion and per-variant shifts against cell shuffles."""
    observed = cells.dispersion()
    observed_shift = control_distance(cells.profiles())
    null = np.empty(permutations)
    null_shift = np.empty((permutations, len(observed_shift)))
    for i in range(permutations):
        codes = cells.shuffled_codes(rng)
        null[i] = cells.dispersion(codes)
        null_shift[i] = control_distance(cells.profiles(codes))
    dispersion = {"observed": observed, "null_mean": null.mean(), "null_sd": null.std(ddof=1),
                  "p": (1 + (null >= observed).sum()) / (permutations + 1)}
    shifts = pd.DataFrame({
        "variant": [tidy_variant(v) for v in cells.variants[~cells.is_control]],
        "n_cells": cells.counts[~cells.is_control],
        "distance_to_control": observed_shift,
        "null_q95": np.quantile(null_shift, 0.95, axis=0),
        "p": (1 + (null_shift >= observed_shift).sum(axis=0)) / (permutations + 1)})
    return dispersion, shifts


def silhouette_sweep(profiles, null_profiles, max_k):
    """Mean silhouette per k on the observed and on each null profile set."""
    def sweep(x):
        tree, distance = average_tree(x)
        return [silhouette_score(distance, cut(tree, k), metric="precomputed")
                for k in range(2, max_k + 1)]
    observed = sweep(profiles)
    null = np.array([sweep(x) for x in null_profiles])
    return pd.DataFrame({"k": range(2, max_k + 1), "observed": observed,
                         "null_median": np.median(null, axis=0),
                         "null_q05": np.quantile(null, 0.05, axis=0),
                         "null_q95": np.quantile(null, 0.95, axis=0)})


def within_ss(x, labels):
    return sum(((x[labels == c] - x[labels == c].mean(axis=0)) ** 2).sum()
               for c in np.unique(labels))


def kmeans_labels(x, k, rng):
    if k == 1:
        return np.zeros(len(x), dtype=int)
    return KMeans(n_clusters=k, n_init=3, random_state=int(rng.integers(2**31))).fit(x).labels_


def gap_statistic(x, max_k, references, rng):
    """Gap curve with two references, each with the one standard error rule."""
    x = standardise_rows(x)
    centred = x - x.mean(axis=0)
    _, _, rotation = np.linalg.svd(centred, full_matrices=False)
    rotated = centred @ rotation.T
    low, high = rotated.min(axis=0), rotated.max(axis=0)
    covariance = np.cov(x, rowvar=False)

    def draw(reference):
        if reference == "uniform box":
            return rng.uniform(low, high, size=rotated.shape) @ rotation
        return rng.multivariate_normal(np.zeros(x.shape[1]), covariance, size=len(x))

    log_w = np.array([np.log(within_ss(x, kmeans_labels(x, k, rng)))
                      for k in range(1, max_k + 1)])
    rows = []
    for reference in ("uniform box", "gaussian"):
        log_w_ref = np.array([[np.log(within_ss(sample, kmeans_labels(sample, k, rng)))
                               for k in range(1, max_k + 1)]
                              for sample in (draw(reference) for _ in range(references))])
        gap = log_w_ref.mean(axis=0) - log_w
        se = log_w_ref.std(axis=0, ddof=1) * np.sqrt(1 + 1 / references)
        chosen = next((k for k in range(1, max_k) if gap[k - 1] >= gap[k] - se[k]), max_k)
        for k in range(1, max_k + 1):
            rows.append({"reference": reference, "k": k, "gap": gap[k - 1], "se": se[k - 1],
                         "log_w": log_w[k - 1], "chosen": k == chosen})
    return pd.DataFrame(rows)


def background_variance(x):
    """Noise variance from the median absolute deviation of all entries."""
    centred = x - np.median(x)
    return (np.median(np.abs(centred)) / 0.6745) ** 2


def cluster_index(x, labels):
    total = ((x - x.mean(axis=0)) ** 2).sum()
    return within_ss(x, labels) / total if total > 0 else np.nan


def sigclust_splits(profiles, names, tree, simulations, alpha, min_node, rng):
    """SigClust at every split of the tree with at least min_node members.

    Two corrections are reported. `rejected_sequential` descends only below
    rejected nodes with alpha scaled by node size, which controls the family
    wise error but stops at the root when average linkage first peels off an
    outlier. `bh` is over every tested node, so a real group below an
    unrejected peel still shows.
    """
    x = standardise_rows(profiles)
    root = to_tree(tree)
    noise = background_variance(x)
    rows = []

    def test(node, depth, parent_rejected):
        if node.is_leaf() or node.get_count() < min_node:
            return
        members = np.array(node.pre_order())
        left = np.array(node.get_left().pre_order())
        sub = x[members]
        labels = np.isin(members, left).astype(int)
        observed = cluster_index(sub, labels)
        eigenvalues = np.linalg.eigvalsh(np.cov(sub, rowvar=False))
        eigenvalues = np.maximum(eigenvalues, noise)
        null = np.empty(simulations)
        for i in range(simulations):
            sample = rng.standard_normal(sub.shape) * np.sqrt(eigenvalues)
            null[i] = cluster_index(sample, kmeans_labels(sample, 2, rng))
        p = (1 + (null <= observed).sum()) / (simulations + 1)
        alpha_node = alpha * len(members) / root.get_count()
        rejected = parent_rejected and p <= alpha_node
        rows.append({"node": node.get_id(), "depth": depth, "n": len(members),
                     "n_left": len(left), "n_right": len(members) - len(left),
                     "left": ", ".join(names[i] for i in sorted(left)),
                     "right": ", ".join(names[i] for i in sorted(set(members) - set(left))),
                     "cluster_index": observed, "p": p, "alpha_node": alpha_node,
                     "rejected_sequential": rejected})
        test(node.get_left(), depth + 1, rejected)
        test(node.get_right(), depth + 1, rejected)

    test(root, 0, True)
    splits = pd.DataFrame(rows)
    if len(splits):
        splits["bh"] = benjamini_hochberg(splits["p"].to_numpy())
    return splits


def benjamini_hochberg(p):
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1)
    return out


def jaccard_bootstrap(reference_labels, resampled_profiles, k):
    """Mean best Jaccard per reference cluster over recuts of resampled data."""
    clusters = np.unique(reference_labels)
    best = np.zeros((len(resampled_profiles), len(clusters)))
    together = np.zeros((len(reference_labels), len(reference_labels)))
    for b, profiles in enumerate(resampled_profiles):
        tree, _ = average_tree(profiles)
        labels = cut(tree, k)
        together += labels[:, None] == labels[None, :]
        for j, c in enumerate(clusters):
            reference = reference_labels == c
            best[b, j] = max((reference & (labels == d)).sum() / (reference | (labels == d)).sum()
                             for d in np.unique(labels))
    return best.mean(axis=0), together / len(resampled_profiles)


def gaussian_like(profiles, rng):
    """Gaussian rows with the covariance of the profiles, no cluster structure."""
    x = standardise_rows(profiles)
    sample = rng.multivariate_normal(x.mean(axis=0), np.cov(x, rowvar=False), size=len(x))
    return standardise_rows(sample)


class DataSet:
    """One profile matrix with a way to resample it and a null twin."""

    def __init__(self, name, profiles, variants, programs, source,
                 resample, null_resample, null_profiles):
        self.name = name
        self.profiles = profiles
        self.variants = variants
        self.programs = programs
        self.source = source
        self.resample = resample
        self.null_resample = null_resample
        self.null_profiles = null_profiles


def cell_data_set(name, cells, source, rng, draws):
    """Profiles from cells; the null twin is one shuffle of cells between variants."""
    null_codes = cells.shuffled_codes(rng)

    def resample():
        return group_profiles(cells, cells.bootstrap_codes(rng), cells.codes)

    def null_resample():
        return group_profiles(cells, cells.bootstrap_codes(rng), null_codes)

    variants = [tidy_variant(v) for v in cells.variants[~cells.is_control]]
    return DataSet(name, cells.profiles(), variants, cells.programs, source,
                   resample, null_resample,
                   [cells.profiles(cells.shuffled_codes(rng)) for _ in range(draws)])


def group_profiles(cells, rows, codes):
    """CLR profiles from a row resample of the cells under a labelling."""
    means = group_means(cells.values[rows], codes[rows], len(cells.variants))
    return clr_against_controls(means, cells.is_control)[~cells.is_control]


def beta_data_set(betas, source, rng, draws, alpha=0.05):
    """The lab's gated variant-by-day coefficients, standard errors as noise."""
    betas = betas.copy()
    betas["key"] = betas["perturbation"].map(tidy_variant) + "|" + betas["day"]
    gated = betas.groupby("key")["pvalue_adj_bh"].min() < alpha
    betas = betas[betas["key"].isin(gated.index[gated])]
    beta = betas.pivot(index="key", columns="program", values="beta")
    se = betas.pivot(index="key", columns="program", values="stderr").loc[beta.index, beta.columns]
    profiles, errors = beta.to_numpy(), se.to_numpy()
    null_base = gaussian_like(profiles, rng)

    def resample():
        return profiles + rng.standard_normal(profiles.shape) * errors

    def null_resample():
        return null_base + rng.standard_normal(profiles.shape) * errors

    return DataSet("betas_gated", profiles, list(beta.index), list(beta.columns), source,
                   resample, null_resample, [gaussian_like(profiles, rng) for _ in range(draws)])


def analyse(data, args, rng, lab_labels=None):
    """Every test on one data set, as a dict of tables."""
    tree, _ = average_tree(data.profiles)
    names = np.array(data.variants)
    max_k = min(args.max_k, len(names) - 1)
    out = {}
    out["silhouette"] = silhouette_sweep(data.profiles, data.null_profiles, max_k)
    out["gap"] = gap_statistic(data.profiles, max_k, args.gap_references, rng)
    out["splits"] = sigclust_splits(data.profiles, names, tree, args.sigclust_simulations,
                                    args.alpha, args.min_node, rng)
    best_k = int(out["silhouette"].loc[out["silhouette"]["observed"].idxmax(), "k"])
    ks = sorted(k for k in {2, 3, best_k, *args.bootstrap_k} if k < len(names))
    observed = [data.resample() for _ in range(args.bootstraps)]
    null = [data.null_resample() for _ in range(args.bootstraps)]
    null_tree, _ = average_tree(data.null_profiles[0])
    bootstrap_rows, coassignment_rows, cluster_rows = [], [], []
    for k in ks:
        labels = cut(tree, k)
        jaccard, together = jaccard_bootstrap(labels, observed, k)
        null_jaccard, _ = jaccard_bootstrap(cut(null_tree, k), null, k)
        for c, j in zip(np.unique(labels), jaccard, strict=True):
            bootstrap_rows.append({"k": k, "data": "observed", "cluster": c,
                                   "size": (labels == c).sum(),
                                   "members": ", ".join(names[labels == c]), "mean_jaccard": j})
        for c, j in zip(np.unique(cut(null_tree, k)), null_jaccard, strict=True):
            bootstrap_rows.append({"k": k, "data": "null", "cluster": c,
                                   "size": (cut(null_tree, k) == c).sum(), "members": "",
                                   "mean_jaccard": j})
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                coassignment_rows.append({"k": k, "variant_a": names[i], "variant_b": names[j],
                                          "frequency": together[i, j]})
            cluster_rows.append({"k": k, "variant": names[i], "cluster": labels[i],
                                 "lab_cluster": (lab_labels or {}).get(names[i], np.nan)})
    out["bootstrap"] = pd.DataFrame(bootstrap_rows)
    out["coassignment"] = pd.DataFrame(coassignment_rows)
    out["clusters"] = pd.DataFrame(cluster_rows)
    out["profiles"] = (pd.DataFrame(data.profiles, index=names, columns=data.programs)
                       .rename_axis("variant").reset_index()
                       .melt(id_vars="variant", var_name="program", value_name="value"))
    return out


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--usage", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--pegrna-names", required=True)
    parser.add_argument("--day", default="d6")
    parser.add_argument("--annotations", help="mixscape calls; adds the perturbed-cell set")
    parser.add_argument("--betas", help="the lab's per day per perturbation regression table")
    parser.add_argument("--lab-clusters", help="the lab's cluster assignments of the betas")
    parser.add_argument("--lab-cluster-column", default="maxclust_k8")
    parser.add_argument("--min-cells", type=int, default=100)
    parser.add_argument("--min-perturbed-cells", type=int, default=30)
    parser.add_argument("--max-k", type=int, default=10)
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--null-draws", type=int, default=200,
                        help="null profile sets behind the silhouette band")
    parser.add_argument("--bootstraps", type=int, default=200)
    parser.add_argument("--bootstrap-k", type=int, nargs="*", default=[8])
    parser.add_argument("--gap-references", type=int, default=100)
    parser.add_argument("--sigclust-simulations", type=int, default=1000)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--min-node", type=int, default=5)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    usage = read_usage(args.usage, args.day)
    variant_by_cell = read_variant_by_cell(args.assignments, args.pegrna_names)
    sets, sources, dispersion_rows, shift_tables = [], {}, [], []

    cells = CellSet(usage, variant_by_cell, args.min_cells)
    data = cell_data_set(f"{args.day}_all_cells", cells, args.usage, rng, args.null_draws)
    sets.append(data)
    dispersion, shifts = dispersion_tests(cells, args.permutations, rng)
    dispersion_rows.append({"set": data.name, "n_cells": cells.n_cells,
                            "n_variants": len(data.variants), **dispersion})
    shift_tables.append(shifts.assign(set=data.name))

    if args.annotations:
        perturbed = read_perturbed(args.annotations, args.day)
        keep = variant_by_cell.index.isin(perturbed) | variant_by_cell.str.startswith(CONTROL_PREFIX)
        perturbed_cells = CellSet(usage, variant_by_cell[keep], args.min_perturbed_cells)
        if (~perturbed_cells.is_control).sum() >= 3:
            data = cell_data_set(f"{args.day}_perturbed_cells", perturbed_cells,
                                 args.annotations, rng, args.null_draws)
            sets.append(data)
            dispersion, shifts = dispersion_tests(perturbed_cells, args.permutations, rng)
            dispersion_rows.append({"set": data.name, "n_cells": perturbed_cells.n_cells,
                                    "n_variants": len(data.variants), **dispersion})
            shift_tables.append(shifts.assign(set=data.name))

    lab_labels = None
    if args.betas:
        betas = pd.read_table(args.betas)
        sets.append(beta_data_set(betas, args.betas, rng, args.null_draws))
        if args.lab_clusters:
            lab = pd.read_table(args.lab_clusters)
            lab_labels = dict(zip(lab["key"].map(tidy_variant), lab[args.lab_cluster_column],
                                  strict=True))

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables = {}
    for data in sets:
        result = analyse(data, args, rng, lab_labels if data.name == "betas_gated" else None)
        sources[data.name] = data.source
        for name, table in result.items():
            tables.setdefault(name, []).append(table.assign(set=data.name))
    for name, parts in tables.items():
        table = pd.concat(parts, ignore_index=True)
        table.insert(0, "set", table.pop("set"))
        table.to_csv(out_dir / f"{name}.tsv", sep="\t", index=False)
    pd.DataFrame(dispersion_rows).to_csv(out_dir / "dispersion.tsv", sep="\t", index=False)
    pd.concat(shift_tables, ignore_index=True).to_csv(out_dir / "variant_shift.tsv",
                                                      sep="\t", index=False)
    pd.DataFrame({"set": list(sources), "source": list(sources.values()),
                  "n_variants": [len(d.variants) for d in sets]}).to_csv(
        out_dir / "sets.tsv", sep="\t", index=False)
    for data in sets:
        print(f"{data.name}: {len(data.variants)} profiles from {data.source}")


if __name__ == "__main__":
    main()
