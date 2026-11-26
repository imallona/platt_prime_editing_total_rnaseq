"""Upstream against downstream acceptor gain, per cohort and per mutation.

One row per source and mutation group: how many of the acceptors gained in the
mutant sit upstream of the one they compete with, with a Wilson interval. The
four sources cannot share an effect size. Direction survives between them,
since which side of the competing acceptor the gained one sits on is geometry
rather than a threshold a caller chose. ADR 0032.

Sources:

Alsafadi S, Houy A, Battistella A, et al. Cancer-associated SF3B1 mutations
affect alternative splicing by promoting alternative branchpoint usage. Nat
Commun 7:10615 (2016). E-MTAB-4097, 74 uveal melanomas, R625 and K666.

Tang AD, Soulette CM, van Baren MJ, et al. Full-length transcript
characterization of SF3B1 mutation in chronic lymphocytic leukemia reveals
downregulation of retained introns. Nat Commun 11:1438 (2020). K700E.

Seiler M, Peng S, Agrawal AA, et al. Somatic mutational landscape of splicing
factor genes and their functional consequences across 33 cancer types. Cell Rep
23:282-296 (2018). E902K in bladder carcinoma, and the other four splicing
factors of the same table as the background.

Only the pan-cancer set carries a background from its own pipeline. The others
are read as proportions with intervals.
"""

import argparse
import math
from itertools import combinations

import pandas as pd

PROFILE_COLUMNS = ["source", "group", "kind", "cohort", "n_upstream", "n_total",
                   "fraction_upstream", "ci_low", "ci_high"]
TEST_COLUMNS = ["contrast", "a", "a_upstream", "a_total", "b", "b_upstream",
                "b_total", "odds_ratio", "p_value"]
BACKGROUND = "other splicing factors"


def wilson(successes, total, z=1.96):
    """Wilson score interval, which holds at counts as small as three."""
    if total == 0:
        return float("nan"), float("nan")
    p = successes / total
    denominator = 1 + z ** 2 / total
    centre = (p + z ** 2 / (2 * total)) / denominator
    spread = z * math.sqrt(p * (1 - p) / total + z ** 2 / (4 * total ** 2))
    return max(0.0, centre - spread / denominator), \
        min(1.0, centre + spread / denominator)


def fisher(a_success, a_total, b_success, b_total):
    """Two-sided Fisher exact p and the odds ratio, without scipy.

    The p sums every table at most as probable as the observed one.
    """
    a_fail, b_fail = a_total - a_success, b_total - b_success
    row, column = a_success + b_success, a_total
    total = a_total + b_total
    if min(a_total, b_total) == 0:
        return float("nan"), float("nan")

    def probability(k):
        return (math.comb(row, k) * math.comb(total - row, column - k)
                / math.comb(total, column))

    low = max(0, column - (total - row))
    high = min(row, column)
    observed = probability(a_success)
    p = sum(probability(k) for k in range(low, high + 1)
            if probability(k) <= observed * (1 + 1e-9))
    if 0 in (a_success, b_fail):
        odds = float("inf") if a_success else 0.0
    elif 0 in (a_fail, b_success):
        odds = 0.0 if a_fail == 0 else float("inf")
    else:
        odds = (a_success * b_fail) / (a_fail * b_success)
    return odds, min(1.0, p)


def counted(source, group, kind, cohort, upstream, total):
    low, high = wilson(upstream, total)
    return {"source": source, "group": group, "kind": kind, "cohort": cohort,
            "n_upstream": int(upstream), "n_total": int(total),
            "fraction_upstream": upstream / total if total else float("nan"),
            "ci_low": low, "ci_high": high}


def edit_rows(direction, conditions, heat_4_7):
    """This project's edits, from the called events inside the shift window."""
    residue = conditions.set_index("condition_id")["protein_change"].to_dict()
    for row in direction.itertuples():
        condition = row.contrast.split("_vs_")[0]
        position = "".join(c for c in residue.get(condition, "") if c.isdigit())
        if not position:
            continue
        window = row.window_upstream + row.window_downstream
        if window == 0:
            continue
        inside = heat_4_7[0] <= int(position) <= heat_4_7[1]
        yield counted("prime editing", residue[condition],
                      "HEAT 4-7 edit" if inside else "other edit",
                      "HAP1", row.window_upstream, window)


def uveal_rows(pairs, usage, sdrf, min_delta):
    """Uveal melanoma by residue group, from the per tumour acceptor usage.

    A pair counts when the minor acceptor gains at least `min_delta` in the
    mutant tumours over the wild type ones.
    """
    genotype = sdrf_genotypes(sdrf)
    usage = usage[usage["sample"].isin(genotype)].copy()
    usage["group"] = usage["sample"].map(genotype)
    means = usage.pivot_table(index="pair_id", columns="group",
                              values="psi_minor", aggfunc="mean")
    if "wild type" not in means:
        raise SystemExit("no wild type tumours in the uveal usage table")
    geometry = pairs.set_index("pair_id")["minor_upstream"]
    for group in sorted(set(means.columns) - {"wild type"}):
        delta = (means[group] - means["wild type"]).dropna()
        gained = delta[delta >= min_delta].index
        upstream = geometry.reindex(gained).fillna(False)
        yield counted("uveal melanoma", group, "cohort", "UVM",
                      int(upstream.sum()), len(upstream))


def sdrf_genotypes(sdrf):
    """Sample prefix to residue group, from the E-MTAB-4097 sample table."""
    genotype = {}
    for row in sdrf.itertuples(index=False):
        values = list(row)
        sample = next((str(v).split(".")[0] for v in values
                       if isinstance(v, str) and v.endswith(".junctions.bed")), None)
        call = str(values[4])
        if sample is None:
            continue
        genotype[sample] = "wild type" if "wild type" in call else call[:4]
    return genotype


def cll_rows(events, dpsi_column):
    """CLL, where a positive dPSI is the upstream acceptor gaining. The sign is
    read, not the size."""
    values = pd.to_numeric(events[dpsi_column], errors="coerce").dropna()
    yield counted("CLL", "K700E", "cohort", "CLL",
                  int((values > 0).sum()), len(values))


def pancan_rows(pairs, gene):
    """The pan-cancer call set, and its own pipeline's other comparisons."""
    called = pairs[pairs["a3ss_called"]]
    for _, rows in called[called["factor"] == gene].groupby("comparison"):
        yield counted("pan-cancer", rows["group"].iloc[0], "cohort",
                      rows["cohort"].iloc[0],
                      int((rows["direction"] == "upstream").sum()), len(rows))
    background = called[called["factor"] != gene]
    yield counted("pan-cancer", BACKGROUND, "background",
                  ",".join(sorted(background["factor"].unique())),
                  int((background["direction"] == "upstream").sum()),
                  len(background))


def pooled(profile, kind):
    rows = profile[profile["kind"] == kind]
    return int(rows["n_upstream"].sum()), int(rows["n_total"].sum())


def tests(profile):
    """The contrasts the design names, each as a two by two Fisher test."""
    rows = []

    def add(name, a, a_counts, b, b_counts):
        odds, p = fisher(a_counts[0], a_counts[1], b_counts[0], b_counts[1])
        rows.append({"contrast": name, "a": a, "a_upstream": a_counts[0],
                     "a_total": a_counts[1], "b": b, "b_upstream": b_counts[0],
                     "b_total": b_counts[1], "odds_ratio": odds, "p_value": p})

    def counts_of(row):
        return int(row["n_upstream"]), int(row["n_total"])

    cohorts = [row for _, row in profile.iterrows() if row["kind"] == "cohort"]
    background = next((row for _, row in profile.iterrows()
                       if row["kind"] == "background"), None)
    groups = [("HEAT 4-7 edits", pooled(profile, "HEAT 4-7 edit")),
              ("other edits", pooled(profile, "other edit"))]

    if background is not None:
        for row in cohorts:
            add(f"{row['group']} against the pan-cancer background",
                row["group"], counts_of(row), BACKGROUND, counts_of(background))
        for name, counts in groups:
            if counts[1]:
                add(f"{name} against the pan-cancer background", name, counts,
                    BACKGROUND, counts_of(background))
    for (first, a), (second, b) in combinations(groups, 2):
        if a[1] and b[1]:
            add(f"{first} against {second}", first, a, second, b)
    for name, counts in groups:
        for row in cohorts:
            if counts[1]:
                add(f"{name} against {row['group']}", name, counts,
                    row["group"], counts_of(row))
    for first, second in combinations(cohorts, 2):
        add(f"{first['group']} against {second['group']}",
            first["group"], counts_of(first), second["group"], counts_of(second))
    return pd.DataFrame(rows, columns=TEST_COLUMNS)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direction", required=True,
                        help="acceptor_direction_summary.tsv of this project")
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--uveal-pairs", required=True)
    parser.add_argument("--uveal-usage", required=True)
    parser.add_argument("--uveal-sdrf", required=True)
    parser.add_argument("--cll-events", required=True)
    parser.add_argument("--pancan-pairs", required=True)
    parser.add_argument("--gene", default="SF3B1")
    parser.add_argument("--dpsi-column", default="short_read_dpsi")
    parser.add_argument("--min-delta-psi", type=float, default=0.1,
                        help="uveal minor acceptor gain that counts")
    parser.add_argument("--heat-4-7", type=int, nargs=2, required=True)
    parser.add_argument("--profile-output", required=True)
    parser.add_argument("--tests-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rows = list(edit_rows(pd.read_table(args.direction),
                          pd.read_table(args.conditions), args.heat_4_7))
    rows += list(uveal_rows(pd.read_table(args.uveal_pairs),
                            pd.read_table(args.uveal_usage),
                            pd.read_table(args.uveal_sdrf, dtype=str),
                            args.min_delta_psi))
    rows += list(cll_rows(pd.read_table(args.cll_events), args.dpsi_column))
    rows += list(pancan_rows(pd.read_table(args.pancan_pairs), args.gene))
    profile = pd.DataFrame(rows, columns=PROFILE_COLUMNS)
    if profile["n_total"].sum() == 0:
        raise SystemExit("every source came back empty")
    profile.to_csv(args.profile_output, sep="\t", index=False,
                   float_format="%.4f")
    tests(profile).to_csv(args.tests_output, sep="\t", index=False,
                          float_format="%.4g")
    for row in profile.itertuples():
        print(f"{row.source:14s} {row.group:22s} {row.n_upstream:5d} / "
              f"{row.n_total:5d} upstream  "
              f"({100 * row.fraction_upstream:4.0f} percent, "
              f"{100 * row.ci_low:.0f} to {100 * row.ci_high:.0f})")


if __name__ == "__main__":
    main()
