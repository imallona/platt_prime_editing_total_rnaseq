"""Event class fingerprint of an SF3B1 mutation, per source.

Two tables. The composition is the share of called events in each class, one row
per source and mutation. The specificity is the alternative acceptor class against
the mean of the others, which is the axis the SF3B1 literature predicts and the
only one that survives between callers. ADR 0033.

A tumour mutation is one residue in one cohort. Carriers are spread thin, 19 at
R625, 17 at K700, 8 at K666 and 7 at E902 over ten cohorts with at most 14 in
any one, and cohorts are not pooled: a tumour type is its own baseline and its
own biology. An group of two patients is kept and carries the wide interval it
earns.

A class composition on its own is not comparable between sources. It tracks how
many events of each class the caller tests: exon skipping is 60 percent of every
composition here because it is 60 percent of the event universe. Alternative
donor events are 0.06 to 0.27 of the average class rate in rMATS and 0.69 to 1.00
in SpliceSeq, which is the caller and not the biology.

The rate is corrected differently on each side, to the same end. For tumours it
is divided by a label permutation null, which absorbs the noise each class
carries at that sample size. For this project's edits the false discovery control
has already done that, so significant over tested is the rate.

The profile is the four enrichments of one mutation, logged, centred on their own
mean so a mutation is a shape rather than a level, and centred again on the caller
so rMATS calling few donor events does not stand for biology. The level that
centring removes is kept as its own column: how much a mutation disturbs splicing
at all is separate from which classes it prefers, and a shape drawn from thirty
events is not a shape drawn from four thousand. A mutation is then
labelled by the nearest tumour group that carries enough patients to have a shape
of its own.

Sources without a tested denominator contribute a composition and no specificity.
Tang 2020 publishes its call set alone, capped at p below 0.1, and the uveal
melanoma junction files give competing acceptors but no other class.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

SPLICESEQ_CLASSES = {"AA": "A3SS", "AD": "A5SS", "ES": "SE", "RI": "RI"}
CLASSES = ["A3SS", "A5SS", "SE", "RI"]
COMPOSITION_COLUMNS = ["source", "mutation", "caller", "class", "n_called",
                       "n_tested", "share", "enrichment"]
SPECIFICITY_COLUMNS = ["source", "mutation", "caller", "group", "n_patients",
                       "specificity", "ci_low", "ci_high", "n_events"]
PROFILE_COLUMNS = ["source", "mutation", "caller", "class", "n_called",
                   "enrichment", "shape", "shape_shrunk"]
EMBEDDING_COLUMNS = ["source", "mutation", "caller", "pc1", "pc2", "variance_pc1",
                     "variance_pc2", "level", "n_events"]
LABEL_COLUMNS = ["mutation", "label", "distance", "runner_up", "margin"]


def psi_matrix(directory, tissue, splice_type):
    path = Path(directory) / f"{tissue}_{splice_type}.txt"
    table = pd.read_table(path, low_memory=False)
    samples = [c for c in table.columns if c.startswith("TCGA_")]
    if not samples:
        raise SystemExit(f"{path} has no TCGA sample columns")
    return table[samples].apply(pd.to_numeric, errors="coerce")


def moved_rate(values, sums, present, order, n_mutant, delta):
    """Share of events whose mutant mean differs from the rest by `delta`.

    The wild type mean comes from the column totals rather than a second pass,
    so a permutation costs one pass over the mutant columns alone.
    """
    taken = values[:, order[:n_mutant]]
    mutant_sum = np.nansum(taken, axis=1)
    mutant_n = np.sum(~np.isnan(taken), axis=1)
    rest_sum, rest_n = sums - mutant_sum, present - mutant_n
    with np.errstate(invalid="ignore"):
        difference = (mutant_sum / np.where(mutant_n > 0, mutant_n, np.nan)
                      - rest_sum / np.where(rest_n > 0, rest_n, np.nan))
    return float(np.nanmean(np.abs(difference) >= delta))


def columns_of(matrix, carriers, excluded, min_wild_type=10):
    """Mutant columns first, then wild type, with the events that can be read.

    Patients carrying a different SF3B1 mutation are in neither group. An event
    needs half the carriers, and every one of them where a cohort holds two,
    which is the case at K666 in all five of its cohorts.
    """
    mutant = [s for s in matrix.columns if s in carriers]
    wild_type = [s for s in matrix.columns
                 if s not in carriers and s not in excluded]
    if not mutant:
        return None
    needed = min(len(mutant), max(2, len(mutant) // 2))
    ordered = matrix[mutant + wild_type]
    readable = ((ordered[mutant].notna().sum(axis=1) >= needed)
                & (ordered[wild_type].notna().sum(axis=1) >= min_wild_type))
    if not readable.any():
        return None
    return ordered[readable].to_numpy(), len(mutant)


def group_rates(directory, tissue, carriers, excluded, delta, draws, rng):
    """Observed and permuted counts per class, for one residue in one cohort."""
    rates = {}
    for splice_type, name in SPLICESEQ_CLASSES.items():
        prepared = columns_of(psi_matrix(directory, tissue, splice_type), carriers, excluded)
        if prepared is None:
            continue
        values, n_mutant = prepared
        sums = np.nansum(values, axis=1)
        present = np.sum(~np.isnan(values), axis=1)
        columns = values.shape[1]
        observed = moved_rate(values, sums, present, np.arange(columns), n_mutant, delta)
        null = np.mean([moved_rate(values, sums, present, rng.permutation(columns),
                                   n_mutant, delta) for _ in range(draws)])
        rates[name] = {"values": values, "sums": sums, "present": present,
                       "n_mutant": n_mutant, "n_tested": values.shape[0],
                       "observed": observed, "null": null}
    return rates


def enrichment_of(rates):
    return {name: (r["observed"] / r["null"]) if r["null"] else np.nan
            for name, r in rates.items()}


def specificity(enrichment):
    """The acceptor class against the mean of the others."""
    others = [enrichment[c] for c in CLASSES[1:] if c in enrichment]
    if "A3SS" not in enrichment or not others or np.mean(others) == 0:
        return float("nan")
    return enrichment["A3SS"] / float(np.mean(others))


def tumour_bootstrap(rates, delta, replicates, rng):
    """Specificity over carriers resampled inside the group.

    The permuted null stays fixed; the interval is about the observed rate. One
    carrier has no interval, since every resample returns that patient.
    """
    if min(r["n_mutant"] for r in rates.values()) < 2:
        return float("nan"), float("nan")
    draws = []
    for _ in range(replicates):
        enrichment = {}
        for name, r in rates.items():
            columns = r["values"].shape[1]
            picked = np.concatenate([rng.integers(0, r["n_mutant"], r["n_mutant"]),
                                     np.arange(r["n_mutant"], columns)])
            rate = moved_rate(r["values"], r["sums"], r["present"], picked,
                              r["n_mutant"], delta)
            enrichment[name] = rate / r["null"] if r["null"] else np.nan
        draws.append(specificity(enrichment))
    draws = np.array(draws, dtype=float)
    draws = draws[np.isfinite(draws)]
    if not draws.size:
        return float("nan"), float("nan")
    return tuple(np.percentile(draws, [2.5, 97.5]))


def edit_bootstrap(called, tested, replicates, rng):
    """Specificity over events resampled from each class's binomial rate."""
    tested = np.asarray(tested, dtype=np.int64)
    draws = []
    for _ in range(replicates):
        rate = rng.binomial(tested, called / tested) / tested
        draws.append(specificity(dict(zip(CLASSES, rate, strict=True))))
    draws = np.array(draws, dtype=float)
    draws = draws[np.isfinite(draws)]
    if not draws.size:
        return float("nan"), float("nan")
    return tuple(np.percentile(draws, [2.5, 97.5]))


def protein_change(row):
    """R625H from Protein_position 625 and Amino_acids R/H."""
    parts = str(row["amino_acids"]).split("/")
    if len(parts) != 2:
        return None
    return f"{parts[0]}{row['position']}{parts[1]}"


def groups_of(calls, residues, tissues, minimum):
    """Every amino acid change at those residues, per tumour type.

    A cohort with one carrier is kept by default. The interval says what it is
    worth.
    """
    calls = calls[calls["position"].astype(str).isin(residues)].copy()
    calls["change"] = calls.apply(protein_change, axis=1)
    out = []
    for tissue in tissues:
        in_tissue = calls[calls["cohort"] == tissue]
        for change, rows in in_tissue.groupby("change"):
            carriers = set(rows["barcode"])
            if len(carriers) < minimum:
                continue
            out.append((change, tissue, carriers, set(in_tissue["barcode"]) - carriers))
    return out


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spliceseq-dir", required=True)
    parser.add_argument("--tissues", required=True,
                        help="tumour types with a PSI matrix, comma separated")
    parser.add_argument("--residues", required=True,
                        help="SF3B1 residues to pool, comma separated")
    parser.add_argument("--min-carriers-per-cohort", type=int, default=1)
    parser.add_argument("--mutations", required=True, help="pan-cancer SF3B1 calls")
    parser.add_argument("--rmats-summary", required=True)
    parser.add_argument("--cll-events", required=True)
    parser.add_argument("--read-set", default="all_reads")
    parser.add_argument("--min-events", type=int, default=20,
                        help="an edit with fewer called events is left out")
    parser.add_argument("--delta-psi", type=float, default=0.10)
    parser.add_argument("--draws", type=int, default=300)
    parser.add_argument("--bootstrap", type=int, default=300)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--min-reference-patients", type=int, default=5,
                        help="a tumour group below this does not label anything")
    parser.add_argument("--composition-output", required=True)
    parser.add_argument("--specificity-output", required=True)
    parser.add_argument("--profile-output", required=True)
    parser.add_argument("--label-output", required=True)
    parser.add_argument("--embedding-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    composition, scores = [], []

    calls = pd.read_table(args.mutations)
    calls = calls[calls["single_mutator"]]
    calls["barcode"] = calls["patient"].str.replace("-", "_", regex=False)
    tissues = [t.strip() for t in args.tissues.split(",")]
    residues = [r.strip() for r in args.residues.split(",")]
    others = calls[~calls["position"].astype(str).isin(residues)]
    for change, tissue, carriers, excluded in groups_of(
            calls, residues, tissues, args.min_carriers_per_cohort):
        excluded = excluded | set(others.loc[others["cohort"] == tissue, "barcode"])
        rates = group_rates(args.spliceseq_dir, tissue, carriers, excluded,
                          args.delta_psi, args.draws, rng)
        if not rates:
            sampled = psi_matrix(args.spliceseq_dir, tissue, "RI").columns
            reason = ("none of them has RNA-seq" if not carriers & set(sampled)
                      else "no event passes the coverage filter")
            print(f"{change} in {tissue}: {len(carriers)} carriers, {reason}")
            continue
        enrichment = enrichment_of(rates)
        called = {n: r["observed"] * r["n_tested"] for n, r in rates.items()}
        total = sum(called.values())
        mutation = f"{change}, {tissue}"
        for name in CLASSES:
            if name not in rates:
                continue
            composition.append({
                "source": "pan-cancer tumours", "mutation": mutation,
                "caller": "SpliceSeq", "class": name,
                "n_called": int(round(called[name])),
                "n_tested": rates[name]["n_tested"],
                "share": called[name] / total if total else np.nan,
                "enrichment": enrichment[name]})
        low, high = tumour_bootstrap(rates, args.delta_psi, args.bootstrap, rng)
        scores.append({"source": "pan-cancer tumours", "mutation": mutation,
                       "caller": "SpliceSeq", "group": tissue,
                       "n_patients": len(carriers),
                       "specificity": specificity(enrichment), "ci_low": low,
                       "ci_high": high, "n_events": int(round(total))})

    summary = pd.read_table(args.rmats_summary)
    summary = summary[(summary["read_set"] == args.read_set)
                      & summary["event"].isin(CLASSES)]
    for contrast, group in summary.groupby("contrast"):
        mutation = contrast.split("_vs_")[0]
        if not mutation[0].isalpha() or mutation.startswith("chr"):
            continue
        indexed = group.set_index("event")
        called = indexed["n_significant"].reindex(CLASSES).fillna(0).to_numpy(float)
        tested = indexed["n_tested"].reindex(CLASSES).fillna(0).to_numpy(float)
        if called.sum() < args.min_events or (tested <= 0).any():
            continue
        rate = called / tested
        enrichment = dict(zip(CLASSES, rate, strict=True))
        for name, n_called, n_tested in zip(CLASSES, called, tested, strict=True):
            composition.append({
                "source": "prime editing", "mutation": mutation, "caller": "rMATS",
                "class": name, "n_called": int(n_called), "n_tested": int(n_tested),
                "share": n_called / called.sum(), "enrichment": enrichment[name]})
        low, high = edit_bootstrap(called, tested, args.bootstrap, rng)
        scores.append({"source": "prime editing", "mutation": mutation, "caller": "rMATS",
                       "group": "edit", "n_patients": None, "specificity": specificity(enrichment),
                       "ci_low": low, "ci_high": high, "n_events": int(called.sum())})

    events = pd.read_table(args.cll_events)
    names = {"alternative 3' SS": "A3SS", "alternative 5' SS": "A5SS",
             "exon_skipping": "SE", "intron retention": "RI"}
    counts = events["event_type"].map(names).value_counts()
    for name in CLASSES:
        composition.append({
            "source": "CLL", "mutation": "K700E, CLL", "caller": "FLAIR",
            "class": name, "n_called": int(counts.get(name, 0)), "n_tested": None,
            "share": counts.get(name, 0) / counts.sum(), "enrichment": None})

    write(args.composition_output, composition, COMPOSITION_COLUMNS)
    write(args.specificity_output, scores, SPECIFICITY_COLUMNS)
    profile, labels, embedding = profiles(composition, args.min_reference_patients,
                                          scores)
    profile.to_csv(args.profile_output, sep="\t", index=False, float_format="%.4f")
    labels.to_csv(args.label_output, sep="\t", index=False, float_format="%.3f")
    embedding.to_csv(args.embedding_output, sep="\t", index=False,
                     float_format="%.4f")
    for row in sorted(scores, key=lambda r: -r["specificity"]):
        print(f"{row['mutation']:20s} {row['caller']:10s} "
              f"{row['specificity']:5.2f} ({row['ci_low']:.2f} to {row['ci_high']:.2f}) "
              f"over {row['n_events']} events")
    print(f"CLL contributes a composition only: "
          f"{', '.join(f'{k} {int(counts.get(k, 0))}' for k in CLASSES)}")
    for row in labels.itertuples():
        print(f"{row.mutation:9s} is nearest {row.label} at {row.distance:.2f}, "
              f"{row.margin:.2f} ahead of {row.runner_up}")


def profiles(composition, min_patients, specificity_rows):
    """Log enrichment per class, centred on the mutation and on the caller.

    Centring on the mutation drops the level, which is how strongly a mutation
    splices at all. Centring on the caller drops the classes it under-calls.
    """
    table = pd.DataFrame(composition)
    table = table[table["enrichment"].notna() & (table["enrichment"] > 0)]
    wide = table.pivot_table(index=["source", "caller", "mutation"],
                             columns="class", values="enrichment")
    wide = wide.reindex(columns=CLASSES).dropna()
    if wide.empty:
        return pd.DataFrame(columns=PROFILE_COLUMNS), pd.DataFrame(columns=LABEL_COLUMNS)
    logged = np.log(wide)
    level = logged.mean(axis=1)
    shape = logged.sub(level, axis=0)
    shape = shape - shape.groupby(level="caller").transform("mean")
    counts = called_counts(composition, wide.index)
    shrunk = shrink(shape, counts)

    patients = {row["mutation"]: row["n_patients"] or 0 for row in specificity_rows}
    references = [i for i in shrunk.index
                  if i[1] == "SpliceSeq" and patients.get(i[2], 0) >= min_patients]
    labels = []
    for index in shrunk.index:
        if index[1] == "SpliceSeq":
            continue
        ranked = sorted((float(np.linalg.norm(shrunk.loc[index] - shrunk.loc[r])), r[2])
                        for r in references)
        if len(ranked) < 2:
            continue
        labels.append({"mutation": index[2], "label": ranked[0][1],
                       "distance": ranked[0][0], "runner_up": ranked[1][1],
                       "margin": ranked[1][0] - ranked[0][0]})
    long = (shape.stack().rename("shape").reset_index()
            .merge(wide.stack().rename("enrichment").reset_index(),
                   on=["source", "caller", "mutation", "class"])
            .merge(shrunk.stack().rename("shape_shrunk").reset_index(),
                   on=["source", "caller", "mutation", "class"])
            .merge(counts.stack().rename("n_called").reset_index(),
                   on=["source", "caller", "mutation", "class"]))
    counted = {row["mutation"]: row["n_events"] for row in specificity_rows}
    return (long[PROFILE_COLUMNS], pd.DataFrame(labels, columns=LABEL_COLUMNS),
            embed(shrunk, level, counted))


def called_counts(composition, index):
    """Called events per mutation and class, ordered as the profiles are."""
    table = pd.DataFrame(composition)
    wide = table.pivot_table(index=["source", "caller", "mutation"],
                             columns="class", values="n_called")
    return wide.reindex(index=index, columns=CLASSES).fillna(0)


def shrink(shape, counts, floor=1.0):
    """Each shape pulled toward flat by the error its own counts carry."""
    error = 1.0 / np.maximum(counts.to_numpy(dtype=float), floor)
    spread = shape.groupby(level="caller").transform("var").to_numpy(dtype=float)
    return pd.DataFrame(shape.to_numpy() * spread / (spread + error),
                        index=shape.index, columns=shape.columns)


def embed(shape, level, counted):
    """The profiles on two axes, by singular value decomposition.

    Four classes centred on their own mean leave three degrees of freedom, so
    two axes hold most of what separates the mutations.
    """
    matrix = shape.to_numpy()
    centred = matrix - matrix.mean(axis=0)
    u, singular, _ = np.linalg.svd(centred, full_matrices=False)
    scores = u[:, :2] * singular[:2]
    share = singular ** 2 / (singular ** 2).sum()
    out = shape.index.to_frame(index=False)
    out["pc1"], out["pc2"] = scores[:, 0], scores[:, 1]
    out["variance_pc1"], out["variance_pc2"] = share[0], share[1]
    out["level"] = level.to_numpy()
    out["n_events"] = [counted.get(m, np.nan) for m in out["mutation"]]
    return out[EMBEDDING_COLUMNS]


def write(path, rows, columns):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
