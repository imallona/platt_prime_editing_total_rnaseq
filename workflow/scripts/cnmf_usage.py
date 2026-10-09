"""Mean cNMF program usage per variant, with the per-cell spread beside it.

The spread is written out so the report can compare the differences between
variants against the standard error of a mean of that many cells.

Two cell subsets are written when the inputs allow: every moi 1 cell carrying a
guide, and the subset mixscape called perturbed. The first includes cells that
were not edited. The second is selected on having a perturbation signature.

Several days are pooled when --day and --assignments name more than one; the
guide capture is per day, so each day needs its own assignment table.
"""

import argparse
from pathlib import Path

import pandas as pd

ALL_CELLS = "all_moi1"
PERTURBED = "mixscape_perturbed"
# The value mixscape_class_global takes for a cell it called perturbed. The
# other levels in that column are the not-perturbed and the control calls.
PERTURBED_LEVEL = "KO"


def read_usage(path, day):
    """Cell by program usage for one day, indexed by barcode without the day.

    cNMF appends the day to each barcode when the factorisation spans days.
    """
    usage = pd.read_table(path)
    barcode = usage.columns[0]
    usage = usage[usage[barcode].str.endswith(f"-{day}")].copy()
    usage[barcode] = usage[barcode].str.rsplit("-", n=1).str[0]
    return usage.set_index(barcode)


TRUTHY = frozenset(("true", "1", "yes", "t"))


def truthy(column):
    """Read a column as boolean whether it arrived as text or as bool.

    pandas parses a column of `true` and `false` into booleans, so comparing it
    to the string "true" matches nothing and the filter returns no rows.
    """
    if column.dtype == bool:
        return column
    return column.astype(str).str.strip().str.lower().isin(TRUTHY)


def read_guides(path, variant_by_guide):
    """Barcode to variant, for the cells carrying exactly one tested guide."""
    assignments = pd.read_table(path)
    single = assignments[(assignments["moi"].astype(int) == 1)
                         & truthy(assignments["tested"])]
    variant = single["assignment"].map(variant_by_guide)
    return pd.Series(variant.values, index=single["cell"].values).dropna()


def read_days(usage_path, days, assignment_paths, variant_by_guide):
    """Usage and variant of the cells of the named days, indexed by barcode-day.

    A barcode can recur across days, so the day stays in the index.
    """
    if len(days) != len(assignment_paths):
        raise ValueError("--day and --assignments need one value per day")
    usages, memberships = [], []
    for day, assignments in zip(days, assignment_paths, strict=True):
        usage = read_usage(usage_path, day)
        membership = read_guides(assignments, variant_by_guide)
        usage.index = usage.index + f"-{day}"
        membership.index = membership.index + f"-{day}"
        usages.append(usage)
        memberships.append(membership)
    return pd.concat(usages), pd.concat(memberships)


def read_variant_names(path):
    """Guide id to amino acid name, from the semicolon separated pegRNA table."""
    names = pd.read_csv(path, sep=";")
    return dict(zip(names["target_name"], names["aa_name"], strict=True))


def summarise(usage, membership, subset):
    """Mean usage per variant and program, with the cell count behind it."""
    shared = usage.index.intersection(membership.index)
    if len(shared) == 0:
        return pd.DataFrame(columns=["subset", "variant", "program",
                                     "mean_usage", "n_cells"])
    values = usage.loc[shared]
    labels = membership.loc[shared]
    means = values.groupby(labels.values).mean()
    counts = labels.value_counts().rename("n_cells")
    out = (means.stack().rename("mean_usage").reset_index()
           .rename(columns={"level_0": "variant", "level_1": "program"}))
    out["n_cells"] = out["variant"].map(counts)
    out.insert(0, "subset", subset)
    return out


def per_cell_spread(usage, membership, subset):
    """Standard deviation of each program over the cells in one subset.

    Pooled over variants, since it is the within-variant spread that sets the
    standard error the between-variant differences are compared against.
    """
    shared = usage.index.intersection(membership.index)
    values = usage.loc[shared]
    return pd.DataFrame({
        "subset": subset,
        "program": values.columns,
        "sd_per_cell": values.std(axis=0, ddof=1).values,
        "mean_per_cell": values.mean(axis=0).values,
        "n_cells_total": len(shared),
    })


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--usage", required=True)
    parser.add_argument("--assignments", required=True, nargs="+",
                        help="one guide assignment table per --day, same order")
    parser.add_argument("--pegrna-names", required=True)
    parser.add_argument("--annotations",
                        help="sc_cell_annotations.py output; without it only "
                             f"the {ALL_CELLS} subset is written")
    parser.add_argument("--day", required=True, nargs="+")
    parser.add_argument("--usage-output", required=True)
    parser.add_argument("--spread-output", required=True)
    parser.add_argument("--perturbed-level", default=PERTURBED_LEVEL)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    variant_by_guide = read_variant_names(args.pegrna_names)
    usage, membership = read_days(args.usage, args.day, args.assignments, variant_by_guide)

    subsets = [(ALL_CELLS, membership)]
    if args.annotations:
        annotations = pd.read_table(args.annotations)
        annotations = annotations[annotations["day"].astype(str).isin(args.day)]
        called = annotations[annotations["mixscape_class_global"] == args.perturbed_level]
        perturbed = (called["barcode"].str.rsplit("-", n=1).str[0] + "-"
                     + called["day"].astype(str))
        subsets.append((PERTURBED, membership[membership.index.isin(perturbed)]))

    usage_rows = [summarise(usage, m, name) for name, m in subsets]
    spread_rows = [per_cell_spread(usage, m, name) for name, m in subsets]

    Path(args.usage_output).parent.mkdir(parents=True, exist_ok=True)
    pd.concat(usage_rows, ignore_index=True).to_csv(
        args.usage_output, sep="\t", index=False)
    pd.concat(spread_rows, ignore_index=True).to_csv(
        args.spread_output, sep="\t", index=False)
    for name, m in subsets:
        print(f"{name}: {len(usage.index.intersection(m.index))} cells over "
              f"{m.loc[m.index.intersection(usage.index)].nunique()} variants")


if __name__ == "__main__":
    main()
