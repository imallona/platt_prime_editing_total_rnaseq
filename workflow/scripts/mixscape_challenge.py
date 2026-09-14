"""Mixscape on control cells relabelled as a perturbation, and on the variants
under several call settings.

The null relabels a random subset of the intergenic control cells and runs the
screen's mixscape calls on the control cells alone, so every KO call among the
relabelled cells is a false call. The settings table reruns the calls on the
real variants at each threshold pair, beside the calls stored in the object.
ADR 0037.
"""

import argparse
import inspect
from pathlib import Path

import numpy as np
import pandas as pd

CONTROL = "NTC"
FAKE = "NTC_fake"
KEPT_TYPES = ("targeting", "NTC")
CLASS_COLUMN = "mixscape_class_global"


def parse_settings(text):
    """"lab=5:0.3;relaxed=2:0.1" to [("lab", 5, 0.3), ("relaxed", 2, 0.1)]."""
    settings = []
    for item in filter(None, (part.strip() for part in text.split(";"))):
        name, _, values = item.partition("=")
        min_de_genes, _, logfc_threshold = values.partition(":")
        if not (name and min_de_genes and logfc_threshold):
            raise ValueError(f"{item!r} is not name=min_de_genes:logfc_threshold")
        settings.append((name, int(min_de_genes), float(logfc_threshold)))
    names = [name for name, _, _ in settings]
    if not settings or len(set(names)) != len(names):
        raise ValueError(f"settings need distinct names: {text!r}")
    return settings


def parse_fake_sizes(text):
    """"half,400" to ["half", 400]."""
    return ["half" if item == "half" else int(item)
            for item in filter(None, (part.strip() for part in str(text).split(",")))]


def fake_count(size, n_control):
    count = n_control // 2 if size == "half" else int(size)
    if not 0 < count < n_control:
        raise ValueError(f"fake size {size} leaves no control among {n_control} cells")
    return count


def relabel_fake(labels, size, seed, control=CONTROL, fake=FAKE):
    """Labels with a random subset of the control cells renamed; nothing else moves."""
    labels = pd.Series(labels).astype(str).reset_index(drop=True)
    controls = np.flatnonzero(labels.to_numpy() == control)
    chosen = np.random.default_rng(seed).choice(
        controls, size=fake_count(size, len(controls)), replace=False)
    relabelled = labels.copy()
    relabelled.iloc[chosen] = fake
    return relabelled


def class_counts(perturbation, classes, exclude=(CONTROL,)):
    """KO and NP cells per perturbation, and KO over KO plus NP."""
    table = pd.DataFrame({"perturbation": pd.Series(perturbation).astype(str).to_numpy(),
                          "cls": pd.Series(classes).astype(str).to_numpy()})
    table = table[~table["perturbation"].isin(exclude)]
    counts = (table.assign(ko=table["cls"].eq("KO"), np=table["cls"].eq("NP"))
              .groupby("perturbation")
              .agg(n_cells=("cls", "size"), ko=("ko", "sum"), np=("np", "sum"))
              .reset_index())
    called = counts["ko"] + counts["np"]
    counts["ko_fraction"] = (counts["ko"] / called).where(called > 0)
    return counts


def keyword_arguments(function, values):
    """The arguments this pertpy version accepts, the perturbation key under
    whichever name it uses, as the screen's notebook resolved them."""
    parameters = inspect.signature(function).parameters
    key = "pert_key" if "pert_key" in parameters else "labels"
    kwargs = {key: "perturbation"}
    kwargs.update({name: value for name, value in values.items() if name in parameters})
    dropped = sorted(set(values) - set(parameters))
    if dropped:
        print(f"{function.__name__} does not take {dropped}")
    return kwargs


def log_signature(function):
    print(f"{function.__name__}{inspect.signature(function)}")


def signature(tool, adata, n_pcs, batch_size):
    kwargs = keyword_arguments(tool.perturbation_signature, {
        "control": CONTROL, "use_rep": "X_pca", "n_pcs": n_pcs, "batch_size": batch_size})
    tool.perturbation_signature(adata, **kwargs)


def call(tool, adata, min_de_genes, logfc_threshold, iter_num):
    kwargs = keyword_arguments(tool.mixscape, {
        "control": CONTROL, "layer": "X_pert", "min_de_genes": min_de_genes,
        "logfc_threshold": logfc_threshold, "iter_num": iter_num})
    tool.mixscape(adata, **kwargs)
    return adata.obs[CLASS_COLUMN].astype(str).to_numpy()


def load_day(path, day, day_column):
    import anndata as ad

    backed = ad.read_h5ad(path, backed="r")
    obs = backed.obs
    missing = [c for c in ("perturbation", "perturbation_type", day_column)
               if c not in obs.columns]
    if missing:
        raise SystemExit(f"{path} has no {missing}. Present: {sorted(obs.columns)[:40]}")
    keep = (obs[day_column].astype(str).eq(day)
            & obs["perturbation_type"].astype(str).isin(KEPT_TYPES)).to_numpy()
    adata = backed[keep].to_memory()
    backed.file.close()
    adata.obs["perturbation"] = pd.Categorical(adata.obs["perturbation"].astype(str))
    return adata


def null_calls(tool_factory, controls, settings, fake_sizes, replicates, seed,
               n_pcs, batch_size, iter_num):
    rows = []
    for replicate in range(replicates):
        for size_index, size in enumerate(fake_sizes):
            work = controls.copy()
            work.obs["perturbation"] = pd.Categorical(relabel_fake(
                work.obs["perturbation"], size, seed + 1000 * replicate + size_index).to_numpy())
            tool = tool_factory()
            signature(tool, work, n_pcs, batch_size)
            n_fake = int((work.obs["perturbation"] == FAKE).sum())
            for name, min_de_genes, logfc_threshold in settings:
                classes = call(tool, work, min_de_genes, logfc_threshold, iter_num)
                counts = class_counts(work.obs["perturbation"], classes)
                fake = counts[counts["perturbation"] == FAKE].iloc[0]
                rows.append({"replicate": replicate + 1, "fake_size": str(size),
                             "setting": name, "min_de_genes": min_de_genes,
                             "logfc_threshold": logfc_threshold,
                             "n_control": work.n_obs - n_fake, "n_fake": n_fake,
                             "ko": int(fake["ko"]), "np": int(fake["np"]),
                             "ko_fraction": fake["ko_fraction"]})
                print(f"null replicate {replicate + 1} size {size} {name}: "
                      f"{int(fake['ko'])} of {n_fake} called KO")
    return pd.DataFrame(rows)


def settings_calls(tool_factory, adata, settings, n_pcs, batch_size, iter_num):
    tables = []
    if CLASS_COLUMN in adata.obs.columns:
        stored = class_counts(adata.obs["perturbation"], adata.obs[CLASS_COLUMN])
        tables.append(stored.assign(setting="object", min_de_genes=np.nan,
                                    logfc_threshold=np.nan))
    tool = tool_factory()
    signature(tool, adata, n_pcs, batch_size)
    for name, min_de_genes, logfc_threshold in settings:
        classes = call(tool, adata, min_de_genes, logfc_threshold, iter_num)
        tables.append(class_counts(adata.obs["perturbation"], classes).assign(
            setting=name, min_de_genes=min_de_genes, logfc_threshold=logfc_threshold))
        print(f"settings {name}: done")
    columns = ["setting", "min_de_genes", "logfc_threshold", "perturbation",
               "n_cells", "ko", "np", "ko_fraction"]
    return pd.concat(tables, ignore_index=True)[columns]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--day", required=True)
    parser.add_argument("--day-column", default="day")
    parser.add_argument("--replicates", type=int, default=5)
    parser.add_argument("--fake-sizes", default="half,400")
    parser.add_argument("--settings", default="lab=5:0.3;pertpy_default=5:0.25;relaxed=2:0.1")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--n-pcs", type=int, default=50)
    parser.add_argument("--batch-size", type=int, default=2000)
    parser.add_argument("--iter-num", type=int, default=10)
    parser.add_argument("--null-output", required=True)
    parser.add_argument("--settings-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    settings = parse_settings(args.settings)
    fake_sizes = parse_fake_sizes(args.fake_sizes)

    import pertpy as pt
    import scanpy as sc

    print(f"pertpy {pt.__version__}, scanpy {sc.__version__}")
    log_signature(pt.tl.Mixscape.perturbation_signature)
    log_signature(pt.tl.Mixscape.mixscape)

    adata = load_day(args.h5ad, args.day, args.day_column)
    print(f"{args.day}: {adata.n_obs} cells, "
          f"{int((adata.obs['perturbation'] == CONTROL).sum())} {CONTROL}")
    # Computed on this day's analysis set, as the notebook did when the object
    # carried none; a stored one could come from another cell set.
    if "X_pca" in adata.obsm:
        print("discarding the stored X_pca")
    sc.tl.pca(adata, n_comps=args.n_pcs)

    controls = adata[adata.obs["perturbation"] == CONTROL].copy()
    null = null_calls(pt.tl.Mixscape, controls, settings, fake_sizes, args.replicates,
                      args.seed, args.n_pcs, args.batch_size, args.iter_num)
    real = settings_calls(pt.tl.Mixscape, adata, settings, args.n_pcs,
                          args.batch_size, args.iter_num)

    for path, table in ((args.null_output, null), (args.settings_output, real)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(path, sep="\t", index=False)


if __name__ == "__main__":
    main()
