"""Whether the information in an acceptor logo is more than its window count buys.

A logo's height is the plug-in estimate of information content, and that
estimate is biased upward at small n: entropy computed from few observations is
too low, so information is too high. The bias is about (K-1)/(2 n ln 2) bits per
position, 0.18 bits at 12 windows and 0.015 at 140, which is the range this
project's edits span. An edit with few called events therefore looks more
selected than one with many, in the direction opposite to the biology.

Three quantities are reported per position.

`information_bits` is the plug-in estimate the logo draws.

`information_corrected_bits` subtracts the Miller-Madow bias, using the number
of bases actually seen at that position rather than four, since a base absent
from every window contributes nothing to the bias.

`null_q95_bits` is the 95th percentile of the plug-in estimate over draws of the
same n from that edit's own base composition, with no positional preference at
all. A position below it is not distinguishable from sampling noise. The null is
composition only, so a position above it favours a base beyond what the windows
are made of; it does not say the preference is specific to that edit.

Sample size is also rarefied, every edit subsampled to the smallest edit's window
count, so the totals can be compared across edits on equal terms. The distance
section of the same report rarefies for the same reason.
"""

import argparse

import numpy as np
import pandas as pd

from acceptor_profile_distances import (BASES, composition, position_counts,
                                        sequence_matrix)

# Four bases, so an unselected position carries log2(4) bits of entropy and no
# information.
MAX_BITS = np.log2(len(BASES))


def entropy_bits(counts):
    """Shannon entropy per position, in bits, from the observed frequencies."""
    totals = counts.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        frequencies = np.where(totals > 0, counts / np.where(totals > 0, totals, 1), 0.0)
        terms = np.where(frequencies > 0, frequencies * np.log2(frequencies), 0.0)
    return -terms.sum(axis=0)


def information_bits(counts):
    """Plug-in information content per position, in bits. This is the logo."""
    return MAX_BITS - entropy_bits(counts)


def miller_madow_bias(counts):
    """Bits by which the plug-in information overstates a position.

    (K - 1) / (2 n ln 2), with K the bases seen at that position. Using the
    observed support rather than four: a base that never occurs adds nothing to
    the bias, and assuming it does overcorrects the strongly selected positions
    where only one or two bases are ever seen.
    """
    totals = counts.sum(axis=0)
    support = (counts > 0).sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        bias = (support - 1) / (2 * totals * np.log(2))
    return np.where(totals > 0, bias, 0.0)


def null_information(background, n_windows, positions, draws, generator):
    """Plug-in information of `n_windows` bases drawn from `background`.

    One draw is a whole window set: `positions` independent multinomials, which
    is the null of no positional preference beyond the composition of the
    windows. Returns draws by positions.
    """
    background = np.asarray(background, dtype=float)
    background = background / background.sum()
    counts = generator.multinomial(n_windows, background,
                                   size=(draws, positions))
    return information_bits(counts.transpose(2, 0, 1))


def rarefied_information(matrix, depth, draws, generator):
    """Plug-in information per position with every edit cut to `depth` windows.

    Sampling without replacement, so a draw is a subset of the real windows. An
    edit already at `depth` returns its own value on every draw and its spread
    is zero.
    """
    if depth >= matrix.shape[0]:
        return np.tile(information_bits(position_counts(matrix)), (draws, 1))
    values = np.empty((draws, matrix.shape[1]))
    for index in range(draws):
        rows = generator.choice(matrix.shape[0], size=depth, replace=False)
        values[index] = information_bits(position_counts(matrix[rows]))
    return values


def benjamini_hochberg(p_values):
    """Adjusted p per position, within one edit."""
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    ranks = np.arange(1, len(p_values) + 1)
    scaled = p_values[order] * len(p_values) / ranks
    adjusted = np.minimum.accumulate(scaled[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return out


POSITION_COLUMNS = ["edit", "position", "n_windows", "n_bases",
                    "information_bits", "information_corrected_bits",
                    "expected_bias_bits", "null_mean_bits", "null_q95_bits",
                    "p_value", "q_value", "rarefied_bits", "rarefied_q025",
                    "rarefied_q975"]


def position_table(edit, matrix, offsets, depth, draws, generator):
    """One row per position of one edit, and the rarefied total per draw.

    The totals come back per draw rather than per position because the spread of
    a sum is not the sum of the spreads.
    """
    counts = position_counts(matrix)
    observed = information_bits(counts)
    bias = miller_madow_bias(counts)
    null = null_information(composition(counts), matrix.shape[0],
                            matrix.shape[1], draws, generator)
    # Add one to both sides so a p is never zero: with `draws` draws the
    # smallest resolvable value is 1/(draws + 1).
    p_values = (1 + (null >= observed).sum(axis=0)) / (draws + 1)
    rarefied = rarefied_information(matrix, depth, draws, generator)
    frame = pd.DataFrame({
        "edit": edit,
        "position": offsets,
        "n_windows": matrix.shape[0],
        "n_bases": counts.sum(axis=0).astype(int),
        "information_bits": observed,
        "information_corrected_bits": observed - bias,
        "expected_bias_bits": bias,
        "null_mean_bits": null.mean(axis=0),
        "null_q95_bits": np.quantile(null, 0.95, axis=0),
        "p_value": p_values,
        "q_value": benjamini_hochberg(p_values),
        "rarefied_bits": rarefied.mean(axis=0),
        "rarefied_q025": np.quantile(rarefied, 0.025, axis=0),
        "rarefied_q975": np.quantile(rarefied, 0.975, axis=0),
    }, columns=POSITION_COLUMNS)
    return frame, rarefied.sum(axis=1)


def pooled_total_null(matrices, edit, draws, generator):
    """Total information of `n` windows drawn from every other edit's windows.

    Leave one out, so the pool is a real out of sample comparison rather than
    one that already contains most of what is being tested. It answers the
    question a logo raises at 12 windows: is this more than any 12 acceptors of
    this project give.
    """
    others = [matrix for name, matrix in matrices.items() if name != edit]
    if not others:
        return np.array([])
    pool = np.concatenate(others, axis=0)
    n_windows = matrices[edit].shape[0]
    replace = n_windows > pool.shape[0]
    values = np.empty(draws)
    for index in range(draws):
        rows = generator.choice(pool.shape[0], size=n_windows, replace=replace)
        values[index] = information_bits(position_counts(pool[rows])).sum()
    return values


TOTAL_COLUMNS = ["edit", "n_windows", "depth", "total_bits",
                 "total_corrected_bits", "total_rarefied_bits",
                 "total_rarefied_sd", "pooled_total_mean", "pooled_total_q95",
                 "pooled_total_p", "pooled_total_q", "positions_over_null",
                 "positions_over_null_outside_ag"]

# The AG is the acceptor the windows were cut on, so those two positions are
# selected by construction and carry no information about an edit.
AG_POSITIONS = (-2, -1)


def total_table(positions, rarefied_totals, pooled_totals, depth, q_cut):
    """One row per edit: the window summed, and how much of it survives."""
    rows = []
    for edit, frame in positions.groupby("edit", sort=True):
        pooled = pooled_totals[edit]
        observed_total = float(frame["information_bits"].sum())
        called = frame["q_value"] <= q_cut
        outside_ag = called & ~frame["position"].isin(AG_POSITIONS)
        totals = rarefied_totals[edit]
        rows.append({
            "edit": edit,
            "n_windows": int(frame["n_windows"].iloc[0]),
            "depth": depth,
            "total_bits": observed_total,
            "total_corrected_bits":
                float(frame["information_corrected_bits"].sum()),
            "total_rarefied_bits": float(totals.mean()),
            "total_rarefied_sd":
                float(totals.std(ddof=1)) if len(totals) > 1 else 0.0,
            "pooled_total_mean": float(pooled.mean()) if len(pooled) else np.nan,
            "pooled_total_q95":
                float(np.quantile(pooled, 0.95)) if len(pooled) else np.nan,
            "pooled_total_p":
                float((1 + (pooled >= observed_total).sum()) / (len(pooled) + 1))
                if len(pooled) else np.nan,
            "positions_over_null": int(called.sum()),
            "positions_over_null_outside_ag": int(outside_ag.sum()),
        })
    table = pd.DataFrame(rows)
    # One test per edit, so the edits are the family.
    table["pooled_total_q"] = benjamini_hochberg(table["pooled_total_p"])
    return table[TOTAL_COLUMNS]


def edit_matrices(windows, role, min_events):
    """Sequence matrix per edit, for the edits that clear the event floor."""
    selected = windows[(windows["role"] == role) & windows["is_edit"]]
    out = {}
    for edit, rows in selected.groupby("condition_id"):
        if len(rows) >= min_events:
            out[edit] = sequence_matrix(rows["sequence"].tolist())
    return dict(sorted(out.items()))


def window_offsets(width, upstream):
    """Positions relative to the first exonic base. There is no position 0."""
    downstream = width - upstream
    return np.concatenate([np.arange(-upstream, 0),
                           np.arange(1, downstream + 1)])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", required=True)
    parser.add_argument("--positions-output", required=True)
    parser.add_argument("--totals-output", required=True)
    parser.add_argument("--role", default="cryptic")
    parser.add_argument("--min-events", type=int, default=10)
    parser.add_argument("--upstream", type=int, default=50)
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--q-value", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=20260903)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    windows = pd.read_table(args.windows)
    windows["condition_id"] = windows["contrast"].str.replace(r"_vs_.*$", "",
                                                              regex=True)
    windows["is_edit"] = windows["contrast"] != "chr10_vs_chr6a"

    matrices = edit_matrices(windows, args.role, args.min_events)
    if not matrices:
        raise SystemExit(f"no edit reaches {args.min_events} {args.role} "
                         "windows, so there is no logo to test")

    widths = {matrix.shape[1] for matrix in matrices.values()}
    if len(widths) != 1:
        raise SystemExit(f"windows of several lengths: {sorted(widths)}")
    offsets = window_offsets(widths.pop(), args.upstream)

    depth = min(matrix.shape[0] for matrix in matrices.values())
    generator = np.random.default_rng(args.seed)
    frames, rarefied_totals, pooled_totals = [], {}, {}
    for edit, matrix in matrices.items():
        frame, totals_per_draw = position_table(edit, matrix, offsets, depth,
                                                args.draws, generator)
        frames.append(frame)
        rarefied_totals[edit] = totals_per_draw
        pooled_totals[edit] = pooled_total_null(matrices, edit, args.draws,
                                                generator)
    positions = pd.concat(frames, ignore_index=True)
    totals = total_table(positions, rarefied_totals, pooled_totals, depth,
                         args.q_value)

    positions.to_csv(args.positions_output, sep="\t", index=False)
    totals.to_csv(args.totals_output, sep="\t", index=False)

    print(f"{len(matrices)} edits, {len(offsets)} positions, {args.draws} "
          f"draws, rarefied to {depth} windows, seed {args.seed}")
    for row in totals.itertuples():
        print(f"{row.edit}: n {row.n_windows}, {row.total_bits:.2f} bits, "
              f"{row.total_corrected_bits:.2f} corrected, "
              f"{row.total_rarefied_bits:.2f} rarefied, pooled null "
              f"{row.pooled_total_mean:.2f} q {row.pooled_total_q:.3f}, "
              f"{row.positions_over_null_outside_ag} positions over the null "
              "outside the AG")


if __name__ == "__main__":
    main()
