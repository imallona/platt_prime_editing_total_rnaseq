"""The polypyrimidine tract under the acceptors an edit disturbs.

Zhang et al. 2025 (NAR, gkaf759) report that SF3B1 K700E and R625H push the
polypyrimidine tract away from the mutated face of the HEAT solenoid. If that
is what happens in this experiment, the A3SS events an edit calls should sit on
weaker tracts than the events the same contrast tests and does not call. This
script measures the tract and tests that, per edit.

The site scored is the acceptor dominant in the control libraries, not the one
the edit moves onto, so the same rule applies to a called event and to a
background event and the comparison is not defined by the call. The background
comes from the same contrast, and a second background is matched on coverage,
since a weak tract and a low read count are both properties of a poorly used
splice site.

The test is Mann-Whitney with a permutation p value, which needs no
distributional assumption and no new dependency. Nothing here rests on the
structure: it is a prediction the structure makes about this data, and it can
fail.
"""

import argparse

import numpy as np
import pandas as pd

import cryptic_acceptors as ca
import rmats_tables as rt

PYRIMIDINES = set("CT")
ACCEPTOR_DINUCLEOTIDE = "AG"
# Under this rate of AG at the anchor the window is on the wrong base and every
# feature is measured off the tract.
MIN_AG_RATE = 0.9
# Above this share of sites missing sequence, the fasta does not match the BED.
MAX_MISSING = 0.05

SITE_COLUMNS = ["contrast", "event_id", "event_key", "window", "chrom", "strand",
                "anchor", "form", "partner_offset", "control_psi", "delta_psi",
                "informative", "called"]

FEATURE_COLUMNS = ["pyrimidine_fraction_near", "pyrimidine_fraction_far",
                   "longest_pyrimidine_run", "purine_interruptions",
                   "ag_free_nt"]

SUMMARY_COLUMNS = ["contrast", "feature", "background", "n_called",
                   "n_background", "median_called", "median_background",
                   "median_difference", "rank_biserial", "p_permutation", "q"]


def mean_psi(values):
    """Mean of one rMATS PSI column, which is a comma separated list."""
    def parse(text):
        parts = [p for p in str(text).split(",") if p not in ("", "NA", "nan")]
        return float(np.mean([float(p) for p in parts])) if parts else np.nan
    return values.map(parse)


def dominant_form(table):
    """Which acceptor the control libraries use, per event.

    Inclusion in an A3SS event is the long form, whose acceptor lies further
    upstream in transcript order. Group 2 is the control, so its PSI says which
    acceptor is the normal one for that intron.
    """
    control = mean_psi(table["IncLevel2"])
    return np.where(control >= 0.5, ca.GAINED_LONG, ca.GAINED_SHORT), control


def site_rows(table, contrast, called_keys, upstream, downstream):
    """One row per event, anchored on the acceptor the controls use."""
    form, control = dominant_form(table)
    long_anchor = ca.acceptor_anchor(table, ca.GAINED_LONG)
    short_anchor = ca.acceptor_anchor(table, ca.GAINED_SHORT)
    anchor = np.where(form == ca.GAINED_LONG, long_anchor, short_anchor)
    keys = rt.event_key(table)
    rows = pd.DataFrame({
        "contrast": contrast,
        "event_id": table["ID"].astype(str).to_numpy(),
        "event_key": keys.to_numpy(),
        "chrom": table["chr"].to_numpy(),
        "strand": table["strand"].to_numpy(),
        "anchor": anchor.astype(int),
        "form": form,
        # Only the long form's acceptor lies upstream of the short one, so a
        # partner to leave out of the AG scan exists only for a short anchor.
        "partner_offset": np.where(form == ca.GAINED_SHORT,
                                   ca.acceptor_shift(table).to_numpy(), np.nan),
        "control_psi": control.to_numpy(),
        "delta_psi": table["IncLevelDifference"].to_numpy(),
        "informative": table["informative"].to_numpy(),
        "called": keys.isin(called_keys).to_numpy(),
    })
    starts, ends = ca.window_bounds(rows["anchor"], rows["strand"],
                                    upstream, downstream)
    rows["start"], rows["end"] = starts, ends
    rows = rows[rows["start"] >= 0].reset_index(drop=True)
    # One name per genomic window, not per row: every contrast tests the same
    # events, so the sequence is fetched once and joined back on.
    rows["window"] = (rows["chrom"] + ":" + rows["start"].astype(str) + "-"
                      + rows["end"].astype(str) + rows["strand"])
    return rows


def bed(rows):
    """The BED bedtools getfasta reads, one row per distinct window."""
    unique = rows.drop_duplicates("window")
    return pd.DataFrame({"chrom": unique["chrom"], "start": unique["start"],
                         "end": unique["end"], "name": unique["window"],
                         "score": 0, "strand": unique["strand"]})


def longest_run(sequence, alphabet):
    """Longest uninterrupted stretch of `alphabet` in `sequence`."""
    best = run = 0
    for base in sequence:
        run = run + 1 if base in alphabet else 0
        best = max(best, run)
    return best


def ag_free_nt(intron, skip=None):
    """Bases between the acceptor AG and the nearest other AG upstream of it.

    The scanning model of 3' splice site choice reads from the branch point to
    the first AG, so an AG close upstream is a competing site. The window
    length is returned when there is none, which is a floor, not a measurement.

    `skip` is the distance at which the event's own second acceptor sits, when
    that one is the upstream form. Without it this feature would mostly count
    the alternative acceptor that defines the event, and every A3SS event has
    one by construction.
    """
    upstream = intron[:-2]
    for index in range(len(upstream) - 2, -1, -1):
        if upstream[index:index + 2] != ACCEPTOR_DINUCLEOTIDE:
            continue
        distance = len(upstream) - index - 2
        if skip is not None and distance == skip - 2:
            continue
        return distance
    return len(upstream)


def features(sequence, upstream, near, far, margin, skip=None):
    """Tract features of one acceptor window.

    `sequence` runs 5' to 3' on the transcribed strand with the first exonic
    base at index `upstream`, so the acceptor AG is the last two intronic
    bases. `margin` leaves those and the bases beside them out of the tract,
    which is measured from `near` and `far` bases upstream of the anchor.
    """
    intron = sequence[:upstream]
    windows = {"pyrimidine_fraction_near": intron[upstream - near:upstream - margin],
               "pyrimidine_fraction_far": intron[upstream - far:upstream - margin]}
    out = {}
    for name, window in windows.items():
        out[name] = (sum(base in PYRIMIDINES for base in window) / len(window)
                     if window else np.nan)
    far_window = windows["pyrimidine_fraction_far"]
    out["longest_pyrimidine_run"] = longest_run(far_window, PYRIMIDINES)
    out["purine_interruptions"] = sum(base not in PYRIMIDINES for base in far_window)
    out["ag_free_nt"] = ag_free_nt(intron, skip)
    return out


def read_fasta(path):
    """Sequence per BED name, uppercased. getfasta -nameOnly writes name(strand)."""
    sequences, name, parts = {}, None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts).upper()
                name = line[1:].split("::")[0].split("(")[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        sequences[name] = "".join(parts).upper()
    return sequences


def annotate(sites, sequences, upstream, downstream, near, far, margin):
    """Sites with their sequence and tract features, after the AG check."""
    table = sites.copy()
    table["sequence"] = table["window"].map(sequences)
    missing = table["sequence"].isna().mean() if len(table) else 0.0
    if missing > MAX_MISSING:
        raise SystemExit(f"{missing:.0%} of the sites have no sequence; the "
                         "fasta does not match the bed")
    table = table[table["sequence"].notna()]
    table = table[table["sequence"].str.len() == upstream + downstream]
    if table.empty:
        raise SystemExit("no window came back at the requested length")
    table["acceptor"] = table["sequence"].str[upstream - 2:upstream]
    rate = (table["acceptor"] == ACCEPTOR_DINUCLEOTIDE).mean()
    if rate < MIN_AG_RATE:
        raise SystemExit(f"only {rate:.0%} of the scored acceptors end in AG, "
                         f"under {MIN_AG_RATE:.0%}; the anchor is off by a base "
                         "or the strand is wrong")
    skips = table["partner_offset"].to_numpy()
    computed = pd.DataFrame(
        [features(s, upstream, near, far, margin,
                  None if np.isnan(k) or k <= 0 or k > upstream else int(k))
         for s, k in zip(table["sequence"], skips, strict=True)],
        index=table.index)
    return pd.concat([table.drop(columns=["sequence"]), computed], axis=1), rate


def mann_whitney(called, background, draws, seed):
    """Rank-biserial effect size and a permutation p value.

    Positive rank-biserial means the called events carry the larger value. The
    permutation shuffles the labels over the pooled ranks, which is exact under
    the null of exchangeability and needs no tie correction.
    """
    called = np.asarray(called, dtype=float)
    background = np.asarray(background, dtype=float)
    called = called[~np.isnan(called)]
    background = background[~np.isnan(background)]
    if len(called) < 2 or len(background) < 2:
        return np.nan, np.nan
    pooled = np.concatenate([called, background])
    ranks = pd.Series(pooled).rank().to_numpy()
    n1, n2 = len(called), len(background)

    def statistic(order):
        return ranks[order[:n1]].sum()

    observed = statistic(np.arange(n1 + n2))
    rng = np.random.default_rng(seed)
    null = np.empty(draws)
    index = np.arange(n1 + n2)
    for draw in range(draws):
        rng.shuffle(index)
        null[draw] = statistic(index)
    centre = n1 * (n1 + n2 + 1) / 2
    p = (1 + np.sum(np.abs(null - centre) >= abs(observed - centre))) / (draws + 1)
    u = observed - n1 * (n1 + 1) / 2
    return float(2 * u / (n1 * n2) - 1), float(p)


def matched_background(table, bins, seed):
    """Background events drawn to match the called events on coverage.

    Coverage is binned on the log of the informative reads over the whole
    contrast, and each bin contributes as many background events as it has
    called ones, or all of them when it has fewer.
    """
    called = table[table["called"]]
    background = table[~table["called"]]
    if called.empty or background.empty:
        return background.iloc[0:0]
    edges = np.quantile(np.log10(table["informative"] + 1),
                        np.linspace(0, 1, bins + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    labels = np.digitize(np.log10(table["informative"] + 1), edges[1:-1])
    called_bins = pd.Series(labels[table["called"].to_numpy()]).value_counts()
    rng = np.random.default_rng(seed)
    keep = []
    background_labels = labels[~table["called"].to_numpy()]
    for label, wanted in called_bins.items():
        pool = background.index[background_labels == label]
        if len(pool) == 0:
            continue
        take = min(int(wanted), len(pool))
        keep.extend(rng.choice(pool, size=take, replace=False))
    return background.loc[sorted(keep)]


def summarise(table, draws, seed, bins):
    """One row per contrast, feature and background."""
    rows = []
    for contrast, group in table.groupby("contrast", sort=True):
        called = group[group["called"]]
        backgrounds = {"all": group[~group["called"]],
                       "coverage matched": matched_background(group, bins, seed)}
        for name, background in backgrounds.items():
            for feature in FEATURE_COLUMNS:
                effect, p = mann_whitney(called[feature], background[feature],
                                         draws, seed)
                rows.append({
                    "contrast": contrast, "feature": feature, "background": name,
                    "n_called": len(called), "n_background": len(background),
                    "median_called": called[feature].median(),
                    "median_background": background[feature].median(),
                    "median_difference": called[feature].median()
                    - background[feature].median(),
                    "rank_biserial": effect, "p_permutation": p})
    summary = pd.DataFrame(rows, columns=SUMMARY_COLUMNS[:-1])
    # Benjamini-Hochberg within one feature and one background, which is the
    # family of tests that answer one question across the edits.
    # A contrast with too few called events has no p value, and those rows are
    # left out of the correction rather than dragging it to NaN.
    summary["q"] = np.nan
    for _, part in summary.groupby(["feature", "background"], sort=False):
        tested = part[part["p_permutation"].notna()]
        if tested.empty:
            continue
        summary.loc[tested.index, "q"] = rt.benjamini_hochberg(tested["p_permutation"])
    return summary[SUMMARY_COLUMNS]


def sites_command(args):
    frames = []
    stats = rt.read_event_stats(args.event_stats)
    keys = rt.variable_events(stats, args.psi_floor, args.min_mean_reads) \
        if stats is not None else None
    for path in args.mats:
        table = rt.read_mats(path)
        contrast = rt.parse_path(path)["contrast"]
        kept = rt.interpretable(table, args.min_reads_per_replicate, keys)
        called = rt.called(table, args.fdr, args.min_delta_psi,
                           args.min_reads_per_replicate, keys)
        called_keys = set(rt.event_key(called))
        rows = site_rows(kept, contrast, called_keys, args.upstream, args.downstream)
        print(f"{contrast}: {len(rows)} scored sites, {int(rows['called'].sum())} called")
        frames.append(rows)
    sites = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    bed(sites).to_csv(args.bed, sep="\t", header=False, index=False)
    sites[SITE_COLUMNS].to_csv(args.sites, sep="\t", index=False)


def test_command(args):
    sites = pd.read_table(args.sites)
    table, rate = annotate(sites, read_fasta(args.fasta), args.upstream,
                           args.downstream, args.near, args.far, args.margin)
    print(f"{len(table)} windows, {rate:.1%} ending in AG")
    table.to_csv(args.features, sep="\t", index=False)
    summary = summarise(table, args.permutations, args.seed, args.bins)
    summary.to_csv(args.summary, sep="\t", index=False)
    shown = summary[(summary["feature"] == "pyrimidine_fraction_far")
                    & (summary["background"] == "all")]
    for row in shown.itertuples():
        print(f"{row.contrast:24s} tract far: called {row.median_called:.2f} "
              f"vs {row.median_background:.2f}, r {row.rank_biserial:+.2f}, "
              f"q {row.q:.3f}")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    sites = sub.add_parser("sites", help="score sites and write their windows")
    sites.add_argument("--mats", nargs="+", required=True)
    sites.add_argument("--event-stats")
    sites.add_argument("--sites", required=True)
    sites.add_argument("--bed", required=True)
    sites.add_argument("--fdr", type=float, required=True)
    sites.add_argument("--min-delta-psi", type=float, required=True)
    sites.add_argument("--min-reads-per-replicate", type=int, required=True)
    sites.add_argument("--psi-floor", type=float, default=0.0)
    sites.add_argument("--min-mean-reads", type=float, default=0.0)
    sites.add_argument("--upstream", type=int, required=True)
    sites.add_argument("--downstream", type=int, required=True)
    sites.set_defaults(run=sites_command)

    test = sub.add_parser("test", help="features and the test against background")
    test.add_argument("--sites", required=True)
    test.add_argument("--fasta", required=True)
    test.add_argument("--features", required=True)
    test.add_argument("--summary", required=True)
    test.add_argument("--upstream", type=int, required=True)
    test.add_argument("--downstream", type=int, required=True)
    test.add_argument("--near", type=int, required=True)
    test.add_argument("--far", type=int, required=True)
    test.add_argument("--margin", type=int, required=True)
    test.add_argument("--permutations", type=int, default=10000)
    test.add_argument("--seed", type=int, default=1)
    test.add_argument("--bins", type=int, default=10)
    test.set_defaults(run=test_command)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
