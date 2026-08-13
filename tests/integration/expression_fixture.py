"""Synthetic inputs for rendering edger_dge.Rmd and integration.Rmd.

Counts are negative binomial around a per gene mean, with a fold change applied
to a handful of genes in the edited conditions, so the reports have something to
find. Nothing here is a model of the biology; it exists so the R code, the
palette lookups and the package versions are exercised.
"""

import random

import pandas as pd

EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]

# Coordinate columns per class, the ones the reports key events on.
EVENT_COORDINATES = {
    "SE": ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "MXE": ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base",
            "2ndExonEnd", "upstreamES", "upstreamEE", "downstreamES",
            "downstreamEE"],
    "RI": ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
}


def gene_names(n):
    return [f"GENE{i:05d}" for i in range(n)]


def write_gtf(path, genes):
    lines = []
    for i, name in enumerate(genes):
        start = 1000 + i * 5000
        attributes = (f'gene_id "ENSG{i:08d}"; gene_type "protein_coding"; '
                      f'gene_name "{name}";')
        lines.append(f"chr1\ttest\tgene\t{start}\t{start + 4000}\t.\t+\t.\t"
                     f"{attributes}")
        lines.append(f"chr1\ttest\texon\t{start}\t{start + 4000}\t.\t+\t.\t"
                     f"{attributes}")
    path.write_text("\n".join(lines) + "\n")


def write_counts(matrix_path, assignment_path, samples, n_genes=3000, seed=1):
    """A gene by library matrix, with 40 genes moved in the edited conditions."""
    rng = random.Random(seed)
    genes = gene_names(n_genes)
    ids = [f"ENSG{i:08d}" for i in range(n_genes)]

    # A wide range of means, so filterByExpr has something to drop.
    means = [rng.choice([0, 1, 5, 40, 300, 2000]) for _ in genes]
    moved = set(rng.sample(range(n_genes), 40))

    columns = {}
    for _, row in samples.iterrows():
        edited = row["group"] == "edited"
        values = []
        for i, mean in enumerate(means):
            scale = 3.0 if (edited and i in moved) else 1.0
            target = mean * scale
            # Negative binomial as a Poisson with a gamma rate, which is what
            # gives counts the overdispersion edgeR expects.
            rate = rng.gammavariate(4, target / 4) if target > 0 else 0
            values.append(int(rng.expovariate(1 / rate)) if rate > 0 else 0)
        columns[row["sample_id"]] = values

    matrix = pd.DataFrame(columns, index=pd.Index(ids, name="gene_id"))
    matrix.to_csv(matrix_path, sep="\t")

    assigned = pd.DataFrame(
        {s: [rng.randint(1_000_000, 3_000_000), rng.randint(500_000, 900_000),
             rng.randint(2_000_000, 4_000_000), rng.randint(100_000, 300_000),
             int(matrix[s].sum())]
         for s in matrix.columns},
        index=pd.Index(["N_unmapped", "N_multimapping", "N_noFeature",
                        "N_ambiguous", "N_assigned"], name="category"))
    assigned.to_csv(assignment_path, sep="\t")
    return genes


def write_mats(directory, contrast, event, genes, n_events=200, signal=False,
               seed=1):
    """One <event>.MATS.JC.txt, in the column layout the reports parse."""
    rng = random.Random(f"{contrast}{event}{seed}")
    directory.mkdir(parents=True, exist_ok=True)
    coordinates = EVENT_COORDINATES[event]

    header = (["ID", "GeneID", "geneSymbol", "chr", "strand"] + coordinates
              + ["ID", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2",
                 "SJC_SAMPLE_2", "IncFormLen", "SkipFormLen", "PValue", "FDR",
                 "IncLevel1", "IncLevel2", "IncLevelDifference"])

    rows = []
    for i in range(n_events):
        gene = genes[i % len(genes)]
        start = 1000 + i * 137
        # A tenth of the events clear both thresholds when signal is on.
        strong = signal and i % 10 == 0
        fdr = rng.uniform(0, 0.01) if strong else rng.uniform(0.2, 1.0)
        delta = rng.uniform(0.15, 0.6) if strong else rng.uniform(-0.05, 0.05)
        if strong and i % 20 == 0:
            delta = -delta
        rows.append(
            [i, f'"ENSG{i % len(genes):08d}"', f'"{gene}"', "chr1", "+"]
            + [start + 10 * k for k in range(len(coordinates))]
            + [i, 50, 20, 45, 25, 100, 100, fdr / 2, fdr,
               "0.5,0.5,0.5", "0.4,0.4,0.4", delta])

    path = directory / f"{event}.MATS.JC.txt"
    with path.open("w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(v) for v in row) + "\n")
    return path


def build(root, samples, conditions, contrasts, read_set="all_reads"):
    """Write a results tree the two reports can be pointed at."""
    expression = root / "expression"
    expression.mkdir(parents=True, exist_ok=True)

    genes = write_counts(expression / "gene_counts.tsv",
                         expression / "gene_assignment.tsv", samples)
    write_gtf(root / "annotation.gtf", genes)

    rows = [{"contrast": name, "role": role, "condition_id": condition}
            for name, (test, control) in sorted(contrasts.items())
            for role, members in zip(("test", "control"), (test, control),
                                     strict=True)
            for condition in members]
    manifest = pd.DataFrame(rows)
    manifest.to_csv(expression / "contrasts.tsv", sep="\t", index=False)

    rmats = root / "splicing" / "rmats"
    manifest.rename(columns={"condition_id": "sample_id"}).to_csv(
        rmats_path(rmats), sep="\t", index=False)

    edited = set(conditions.loc[conditions["group"] == "edited", "condition_id"])
    for name in sorted(contrasts):
        signal = name.split("_vs_")[0] in edited
        for event in EVENTS:
            write_mats(rmats / read_set / name, name, event, genes,
                       signal=signal)
    return genes


def rmats_path(rmats):
    rmats.mkdir(parents=True, exist_ok=True)
    return rmats / "contrasts.tsv"
