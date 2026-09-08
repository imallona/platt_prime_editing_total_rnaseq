"""Recovery of an edit's pattern planted in wild type tumours. ADR 0035.

A random set of wild type tumours of one cohort receives a fraction of the
edit's mean deviation pattern on top of their real deviations, and the
statistics of sample_embedding.py are asked to tell them from the rest.
Strength 1 is the full HAP1 effect; strength 0 plants nothing and has to give
an AUC near 0.5. The planted tumours leave the baseline the standard
deviations come from. The pattern is added in deviation space, which can
carry a PSI past its bounds at strengths above those swept here.

One row per cohort, planted edit, scored edit, statistic, strength, group
size and replicate, with the AUC and the Mann-Whitney p.
"""

import argparse
import csv

import numpy as np
import pandas as pd

import sample_embedding as se

COLUMNS = ["cohort", "planted", "edit", "statistic", "strength", "size",
           "replicate", "n_events", "auc", "p_mann_whitney"]


def read_matrix(path):
    wide = pd.read_table(path)
    wide.index = wide["class"] + "|" + wide["key"]
    return wide.drop(columns=["class", "key"])


def directions(matrix, signatures, edits, min_events):
    """The signature signs of every edit, keyed like the matrix rows."""
    out = {}
    for edit in edits:
        rows = signatures[signatures["edit"] == edit]
        keys = [f"{c}|{k}" for c, k in zip(rows["class"], rows["key"], strict=True)]
        keys = [k for k in keys if k in matrix.index]
        if len(keys) >= min_events:
            signs = np.sign(rows.set_index(rows["class"] + "|" + rows["key"])
                            .loc[keys, "delta_psi"].to_numpy(dtype=float))
            out[(edit, se.SIGNATURE)] = (keys, signs)
    return out


def plant(deviation, wild_type, pattern, size, strength, rng):
    """The cohort's deviations with the pattern added to `size` random wild
    type tumours, and the chosen ids."""
    chosen = list(rng.choice(wild_type, size=size, replace=False))
    planted = deviation.copy()
    planted[chosen] = planted[chosen].add(strength * pattern, axis=0)
    return planted, chosen


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deviations", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--signatures", required=True)
    parser.add_argument("--cohorts", nargs="+", required=True)
    parser.add_argument("--planted-edits", nargs="+", required=True)
    parser.add_argument("--classes", default="joint",
                        help="joint, or one class to restrict the events to")
    parser.add_argument("--strengths", default="0,0.1,0.25,0.5")
    parser.add_argument("--sizes", default="3,5,10")
    parser.add_argument("--replicates", type=int, default=20)
    parser.add_argument("--sd-floor", type=float, default=0.02)
    parser.add_argument("--min-signature-events", type=int, default=5)
    parser.add_argument("--min-wild-type", type=int, default=50)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    samples = pd.read_table(args.samples).fillna("")
    signatures = pd.read_table(args.signatures)
    matrix = read_matrix(args.deviations)
    if args.classes != se.JOINT:
        matrix = matrix[matrix.index.str.startswith(args.classes + "|")]
    strengths = [float(x) for x in args.strengths.split(",")]
    sizes = [int(x) for x in args.sizes.split(",")]

    edits = sorted(samples.loc[samples["status"] == se.EDIT, "change"].unique())
    if any(e not in edits for e in args.planted_edits):
        raise SystemExit(f"planted edits must be among {edits}")
    ours = samples[samples["source"] == se.OURS]
    edit_libraries = {edit: rows["sample_id"].tolist()
                      for edit, rows in ours[ours["status"] == se.EDIT].groupby("change")}
    control_libraries = ours.loc[ours["status"] == se.CONTROL, "sample_id"].tolist()
    patterns = {edit: matrix[[c for c in libs if c in matrix.columns]].mean(axis=1)
                for edit, libs in edit_libraries.items()}
    signed = directions(matrix, signatures, edits, args.min_signature_events)
    # The edits' libraries are standardized by the control spread, as in the
    # main run. The centroids are stacked so one call per statistic scores
    # every edit; an event no library of the edit carries counts as zero.
    control_spread = matrix[control_libraries].std(axis=1, ddof=1).clip(lower=args.sd_floor)
    centroids = pd.DataFrame({
        edit: matrix[[c for c in libs if c in matrix.columns]].div(control_spread, axis=0)
        .mean(axis=1) for edit, libs in edit_libraries.items()})
    centroid_edits = [e for e in edits if centroids[e].notna().sum() >= args.min_signature_events]
    stacked = centroids[centroid_edits].fillna(0.0).to_numpy().T
    signature_positions = {edit: (matrix.index.get_indexer(keys), signs)
                           for (edit, _), (keys, signs) in signed.items()}

    rows = []
    for cohort in args.cohorts:
        members = samples[samples["cohort"] == cohort]
        wild = [s for s in members.loc[members["status"] == se.WILD_TYPE, "sample_id"]
                if s in matrix.columns]
        if len(wild) < args.min_wild_type:
            print(f"{cohort}: {len(wild)} wild type tumours, skipped")
            continue
        block = matrix[wild]
        for planted_edit in args.planted_edits:
            pattern = patterns[planted_edit].fillna(0.0)
            for strength in strengths:
                for size in sizes:
                    for replicate in range(args.replicates):
                        planted, chosen = plant(block, wild, pattern, size, strength, rng)
                        rest = [s for s in wild if s not in chosen]
                        spread = planted[rest].std(axis=1, ddof=1).clip(lower=args.sd_floor)
                        scaled = planted.div(spread, axis=0)
                        is_planted = np.array([s in chosen for s in scaled.columns])
                        scored = []
                        for edit, (positions, signs) in signature_positions.items():
                            values, counts = se.directed_scores(
                                scaled.iloc[positions], signs, se.SIGNATURE,
                                args.min_signature_events)
                            scored.append((edit, se.SIGNATURE, len(positions),
                                           values[0], counts))
                        for statistic in (se.COSINE, se.SPEARMAN):
                            values, counts = se.directed_scores(
                                scaled, stacked, statistic, args.min_signature_events)
                            for row, edit in enumerate(centroid_edits):
                                scored.append((edit, statistic, len(scaled),
                                               values[row], counts))
                        for edit, statistic, n_events, values, counts in scored:
                            usable = counts >= args.min_signature_events
                            scores = values[usable]
                            labels = is_planted[usable]
                            if labels.sum() == 0 or (~labels).sum() == 0:
                                continue
                            rows.append({
                                "cohort": cohort, "planted": planted_edit,
                                "edit": edit, "statistic": statistic,
                                "strength": strength, "size": size,
                                "replicate": replicate, "n_events": n_events,
                                "auc": round(se.auc_from_ranks(se.ranks(scores), labels), 4),
                                "p_mann_whitney": se.mann_whitney_p(scores, labels)})
        print(f"{cohort}: done")
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} rows")


if __name__ == "__main__":
    main()
