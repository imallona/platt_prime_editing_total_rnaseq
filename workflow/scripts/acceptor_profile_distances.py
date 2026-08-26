"""Distances between the acceptor sequence profiles of two edits.

Three things separate two position frequency matrices and only one is the
question: the positional signal, the overall base composition of the windows,
and the number of windows behind each matrix.

The distance is the Jensen-Shannon divergence between two profiles, averaged
over positions, in bits. It is symmetric, bounded by 1, and 0 for two identical
profiles.

Sample size is rarefied. Every edit is subsampled without replacement to a common
number of windows before the distance is computed, and the draw is repeated, so
an edit with 12 windows and one with 140 enter on the same terms. The spread over
draws is reported beside the mean.

Composition is reported twice rather than removed once. `js_bits` is the raw
positional profile. `js_bits_corrected` divides each position by that edit's own
base composition and renormalises, which is the log-odds view a motif model
takes, and it is smaller than the raw distance exactly when composition is what
separates two edits. Neither is the right one on its own: a polypyrimidine tract
is a compositional feature, so dividing composition out removes some of the
signal along with the artefact.

The noise floor is the distance between two independent resamples of one edit at
the same depth. A distance is read against it.
"""

import argparse

import numpy as np
import pandas as pd

BASES = ("A", "C", "G", "T")
# The divergence is in bits, so the logarithm is base 2.
LOG_BASE = 2.0
# Pseudocounts, in units of one observation, split between the bases in
# proportion to the background. Proportional rather than uniform: a base that is
# rare in the windows keeps a small prior, and the ratio to the background stays
# near 1 for it instead of exploding.
PRIOR = 1.0
# The background itself is smoothed against the uniform, which only matters for
# a base absent from every window of an edit.
BACKGROUND_PRIOR = 1.0


def sequence_matrix(sequences):
    """Windows as an integer array, one row per window, one column per position.

    Any base outside ACGT becomes -1 and is dropped from the counts.
    """
    codes = {base: index for index, base in enumerate(BASES)}
    rows = [[codes.get(base, -1) for base in sequence] for sequence in sequences]
    return np.array(rows, dtype=np.int8)


def position_counts(matrix):
    """Base counts per position, bases as rows and positions as columns."""
    counts = np.zeros((len(BASES), matrix.shape[1]), dtype=float)
    for index in range(len(BASES)):
        counts[index] = (matrix == index).sum(axis=0)
    return counts


def composition(counts):
    """Base composition over every position, smoothed against the uniform."""
    totals = counts.sum(axis=1) + BACKGROUND_PRIOR / len(BASES)
    return totals / totals.sum()


def profile(matrix):
    """Positional base probabilities, with a background-proportional prior."""
    counts = position_counts(matrix)
    background = composition(counts)
    smoothed = counts + PRIOR * background[:, None]
    return smoothed / smoothed.sum(axis=0, keepdims=True)


def corrected_profile(matrix):
    """The same profile with that edit's own base composition divided out.

    Flat where a position carries nothing beyond the composition of the windows.
    """
    counts = position_counts(matrix)
    background = composition(counts)
    smoothed = counts + PRIOR * background[:, None]
    ratio = smoothed / background[:, None]
    return ratio / ratio.sum(axis=0, keepdims=True)


def gc_content(matrix):
    """Fraction of G or C over every position of every window of one edit."""
    counts = position_counts(matrix)
    totals = counts.sum(axis=1)
    return float((totals[1] + totals[2]) / totals.sum())


def jensen_shannon(left, right):
    """Mean Jensen-Shannon divergence per position, in bits.

    Both arguments are bases by positions and each column sums to 1.
    """
    middle = 0.5 * (left + right)
    divergence = 0.5 * (_relative_entropy(left, middle)
                        + _relative_entropy(right, middle))
    return float(divergence.mean())


def _relative_entropy(profile_matrix, reference):
    """Per-position Kullback-Leibler divergence, in bits."""
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = profile_matrix * (np.log(profile_matrix / reference)
                                  / np.log(LOG_BASE))
    return np.nansum(terms, axis=0)


def _subsample(matrix, depth, generator):
    if depth >= matrix.shape[0]:
        return matrix
    rows = generator.choice(matrix.shape[0], size=depth, replace=False)
    return matrix[rows]


def rarefied_distance(left, right, depth, draws, generator, shape=profile):
    """Distance between two edits, each subsampled to `depth` windows.

    Returns the mean and the standard deviation over draws.
    """
    values = np.empty(draws)
    for index in range(draws):
        values[index] = jensen_shannon(
            shape(_subsample(left, depth, generator)),
            shape(_subsample(right, depth, generator)))
    return float(values.mean()), float(values.std(ddof=1)) if draws > 1 else 0.0


def noise_floor(matrix, depth, draws, generator, shape=profile):
    """Distance between two independent resamples of one edit.

    With replacement, since two disjoint subsets of `depth` windows do not exist
    for the edit that sets the depth.
    """
    values = np.empty(draws)
    for index in range(draws):
        rows_a = generator.choice(matrix.shape[0], size=depth, replace=True)
        rows_b = generator.choice(matrix.shape[0], size=depth, replace=True)
        values[index] = jensen_shannon(shape(matrix[rows_a]),
                                       shape(matrix[rows_b]))
    return float(values.mean()), float(values.std(ddof=1)) if draws > 1 else 0.0


def edit_matrices(windows, role, min_events):
    """Sequence matrix per edit, for the edits that clear the event floor."""
    selected = windows[(windows["role"] == role) & windows["is_edit"]]
    out = {}
    for edit, rows in selected.groupby("condition_id"):
        if len(rows) >= min_events:
            out[edit] = sequence_matrix(rows["sequence"].tolist())
    return dict(sorted(out.items()))


DISTANCE_COLUMNS = ["edit_a", "edit_b", "n_a", "n_b", "js_bits", "js_sd",
                    "js_bits_corrected", "js_bits_all_windows", "gc_difference"]


def distance_table(matrices, depth, draws, seed):
    """Every pair once, raw and composition corrected, with the GC gap beside."""
    generator = np.random.default_rng(seed)
    edits = list(matrices)
    full = {edit: profile(matrix) for edit, matrix in matrices.items()}
    gc = {edit: gc_content(matrix) for edit, matrix in matrices.items()}
    rows = []
    for index, left in enumerate(edits):
        for right in edits[index + 1:]:
            mean, sd = rarefied_distance(matrices[left], matrices[right], depth,
                                         draws, generator)
            corrected, _ = rarefied_distance(matrices[left], matrices[right],
                                             depth, draws, generator,
                                             shape=corrected_profile)
            rows.append({
                "edit_a": left,
                "edit_b": right,
                "n_a": matrices[left].shape[0],
                "n_b": matrices[right].shape[0],
                "js_bits": mean,
                "js_sd": sd,
                "js_bits_corrected": corrected,
                "js_bits_all_windows": jensen_shannon(full[left], full[right]),
                "gc_difference": abs(gc[left] - gc[right]),
            })
    return pd.DataFrame(rows, columns=DISTANCE_COLUMNS)


NOISE_COLUMNS = ["edit", "n_windows", "depth", "gc_content", "js_self_bits",
                 "js_self_sd"]


def noise_table(matrices, depth, draws, seed):
    generator = np.random.default_rng(seed)
    rows = []
    for edit, matrix in matrices.items():
        mean, sd = noise_floor(matrix, depth, draws, generator)
        rows.append({"edit": edit, "n_windows": matrix.shape[0], "depth": depth,
                     "gc_content": gc_content(matrix), "js_self_bits": mean,
                     "js_self_sd": sd})
    return pd.DataFrame(rows, columns=NOISE_COLUMNS)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", required=True)
    parser.add_argument("--distances", required=True)
    parser.add_argument("--noise", required=True)
    parser.add_argument("--role", default="cryptic")
    parser.add_argument("--min-events", type=int, default=10)
    parser.add_argument("--draws", type=int, default=200)
    # Recorded so the tree is the same on a rerun.
    parser.add_argument("--seed", type=int, default=20260826)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    windows = pd.read_table(args.windows)
    windows["condition_id"] = windows["contrast"].str.replace(r"_vs_.*$", "",
                                                              regex=True)
    windows["is_edit"] = windows["contrast"] != "chr10_vs_chr6a"

    matrices = edit_matrices(windows, args.role, args.min_events)
    if len(matrices) < 2:
        raise SystemExit(
            f"only {len(matrices)} edits reach {args.min_events} {args.role} "
            "windows, so there is no pair to compare")

    depth = min(matrix.shape[0] for matrix in matrices.values())
    distances = distance_table(matrices, depth, args.draws, args.seed)
    noise = noise_table(matrices, depth, args.draws, args.seed)
    distances.to_csv(args.distances, sep="\t", index=False)
    noise.to_csv(args.noise, sep="\t", index=False)
    print(f"{len(matrices)} edits, rarefied to {depth} windows, "
          f"{args.draws} draws, seed {args.seed}")
    print(f"noise floor {noise['js_self_bits'].mean():.4f} bits, "
          f"pairs {distances['js_bits'].min():.4f} to "
          f"{distances['js_bits'].max():.4f} bits")


if __name__ == "__main__":
    main()
