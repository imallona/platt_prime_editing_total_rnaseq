"""Reading the single cell screen outputs, which are produced elsewhere.

Nothing here runs cNMF or mixscape. The factorisation, the guide calls and the
mixscape classification come from the lab's analysis on the cluster. These rules
read the small tables out of it. The paths are config entries because the files
sit outside this workflow's results tree.
"""

SINGLE_CELL = config.get("single_cell", {})
SC_DIR = results("single_cell")

# The intergenic conditions, which the concordance leaves out: their contrast is
# control against control and has no edit behind it.
CONTROL_CONDITIONS = sorted(c for c in CONDITIONS
                            if CONDITION_TABLE.loc[c, "group"] == "control")

# Paths written with $USER, as config.euler.yaml does for everything else.
SC_PATH_KEYS = ("cnmf_usage", "cnmf_top_genes", "cnmf_spectra_scores",
                "cnmf_loadings", "guide_assignments", "pegrna_names", "h5ad",
                "fitness", "mixscape_summary", "screen_de_lfc",
                "screen_de_padj", "pertperm_stats", "program_betas",
                "lab_clusters")
SC_OPTIONAL = ("cnmf_spectra_scores", "cnmf_loadings", "h5ad", "fitness",
               "mixscape_summary", "screen_de_lfc", "screen_de_padj",
               "pertperm_stats", "program_betas", "lab_clusters")
SC_REQUIRED = tuple(k for k in SC_PATH_KEYS if k not in SC_OPTIONAL)

UMBRELLA = config.get("umbrella_metadata", {})
METADATA_DIR = op.join(RESOURCES, "umbrella_metadata")


def umbrella_file(name):
    """Where the fetch rule writes one of the pinned tables.

    The commit is part of the path because the Makefile runs snakemake with
    --rerun-triggers mtime, so a changed params value refetches nothing. A new
    pin is a new path, which does not exist and so is fetched, and the files
    from the old pin stay where they are and say which commit they came from.
    """
    entry = UMBRELLA.get("files", {}).get(name, {})
    commit = UMBRELLA.get("commit", "unpinned")[:8]
    return op.join(METADATA_DIR, commit, op.basename(entry.get("path", name)))


def umbrella_outputs():
    """One output per entry in umbrella_metadata.files, keyed by its name.

    Adding a table is a config entry rather than a rule edit.
    """
    return {name: umbrella_file(name) for name in UMBRELLA.get("files", {})}


def umbrella_arguments(output):
    """The --file arguments, one per configured table."""
    return " ".join(
        '--file "{}={}={}"'.format(entry["path"], entry["sha256"], output[name])
        for name, entry in sorted(UMBRELLA.get("files", {}).items()))


def sc_path(key):
    """One configured path, with environment variables expanded."""
    return op.expandvars(SINGLE_CELL.get(key) or "")


def single_cell_enabled():
    """True when the feature is on and every required input is readable.

    The screen outputs exist only on the cluster, so an absent one drops the
    rules from the DAG rather than raising MissingInputException at parse time.
    The two umbrella tables are not checked here because a rule produces them.
    slurm/04_reports_single_cell_and_literature.sh names each missing file
    before submitting, which is where the absence should be loud.
    """
    if not as_bool(SINGLE_CELL.get("enabled", False), "single_cell.enabled"):
        return False
    return all(sc_path(key) and op.exists(sc_path(key)) for key in SC_REQUIRED)


def screen_de_present():
    """True when both wide differential expression tables are readable.

    They sit outside this workflow like the rest of the screen's outputs, so an
    absent one drops the concordance rules rather than failing the parse.
    """
    return all(sc_path(key) and op.exists(sc_path(key))
               for key in ("screen_de_lfc", "screen_de_padj"))


def cnmf_matrices_present():
    """True when both matrices the top gene table could be ranked on are there.

    They sit beside the top gene table in the cNMF output and are read only to
    check its provenance, so an absent one drops that rule alone.
    """
    return all(sc_path(key) and op.exists(sc_path(key))
               for key in ("cnmf_spectra_scores", "cnmf_loadings"))


def optional_sc_input(key):
    """A configured screen table as an input list, empty when it is not on disk."""
    path = sc_path(key)
    return [path] if path and op.exists(path) else []


def h5ad_path():
    """The object, or an empty string when it is unset or unreadable.

    Without it only the all-cell subset is built, which the report says.
    """
    path = sc_path("h5ad")
    return path if path and op.exists(path) else ""


rule fetch_umbrella_metadata:
    """The tables Ab reported, from the umbrella repository at a pinned commit.

    The repository is private and only these files are wanted, so a commit plus
    a sha256 pins them without a lasting checkout. `umbrella_metadata.how` picks
    the route: git fetches the commit over ssh and needs no token. Every entry
    under `files` becomes an output, so a new table is a config entry.
    """
    output:
        **umbrella_outputs(),
    params:
        repo=lambda w: UMBRELLA["repo"],
        commit=lambda w: UMBRELLA["commit"],
        how=lambda w: UMBRELLA.get("how", "git"),
        ssh_url=lambda w: UMBRELLA.get("ssh_url", ""),
        files=lambda w, output: umbrella_arguments(output),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "fetch_umbrella_metadata.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/fetch_pinned_files.py \
            --repo {params.repo} \
            --commit {params.commit} \
            --how {params.how} \
            --ssh-url "{params.ssh_url}" \
            {params.files}
        """


rule single_cell_checksums:
    """The upstream files against the baseline recorded for them on 2026-08-25."""
    input:
        baseline=config["single_cell_checksums"],
        usage=sc_path("cnmf_usage"),
        top_genes=sc_path("cnmf_top_genes"),
        assignments=sc_path("guide_assignments"),
        pegrna=sc_path("pegrna_names"),
        screen_de=([sc_path("screen_de_lfc"), sc_path("screen_de_padj")]
                   if screen_de_present() else []),
    output:
        table=op.join(SC_DIR, "input_checksums.tsv"),
    params:
        h5ad=lambda w: (f"--file combined_moi1_h5ad={h5ad_path()}"
                        if h5ad_path() else ""),
        screen_de=lambda w, input: (
            f"--file screen_de_lfc_d6={input.screen_de[0]} "
            f"--file screen_de_padj_d6={input.screen_de[1]}"
            if input.screen_de else ""),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "input_checksums.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/check_checksums.py \
            --baseline {input.baseline} \
            --file cnmf_usage={input.usage} \
            --file cnmf_top_genes={input.top_genes} \
            --file guide_assignments_d6={input.assignments} \
            --file pegrna_names={input.pegrna} \
            {params.h5ad} \
            {params.screen_de} \
            --output {output.table}
        """


rule sc_cell_annotations:
    """Variant and mixscape call per cell, out of the 11 GB object."""
    input:
        h5ad=h5ad_path(),
    output:
        table=op.join(SC_DIR, "cell_annotations.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/anndata.yaml"
    log:
        op.join(LOGS, "single_cell", "cell_annotations.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sc_cell_annotations.py \
            --h5ad {input.h5ad} \
            --output {output.table}
        """


rule cnmf_usage:
    """Mean program usage per variant, and the per-cell spread behind it."""
    input:
        usage=sc_path("cnmf_usage"),
        assignments=sc_path("guide_assignments"),
        pegrna=sc_path("pegrna_names"),
        annotations=(op.join(SC_DIR, "cell_annotations.tsv")
                     if h5ad_path() else []),
    output:
        usage=op.join(SC_DIR, "cnmf_usage_by_variant.tsv"),
        spread=op.join(SC_DIR, "cnmf_per_cell_spread.tsv"),
    params:
        day=lambda w: SINGLE_CELL.get("day", "d6"),
        perturbed=lambda w: SINGLE_CELL.get("perturbed_level", "KO"),
        annotations=lambda w, input: (f"--annotations {input.annotations}"
                                      if input.annotations else ""),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "cnmf_usage.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/cnmf_usage.py \
            --usage {input.usage} \
            --assignments {input.assignments} \
            --pegrna-names {input.pegrna} \
            --day {params.day} \
            --perturbed-level {params.perturbed} \
            {params.annotations} \
            --usage-output {output.usage} \
            --spread-output {output.spread}
        """


# Guide capture is per day, so pooling the days of the factorisation needs one
# assignment table each.
ASSIGNMENTS_BY_DAY = {day: op.expandvars(path) for day, path in
                      (SINGLE_CELL.get("guide_assignments_by_day") or {}).items()}
USAGE_ALL_DAYS = op.join(SC_DIR, "cnmf_usage_by_variant_all_days.tsv")


def all_days_enabled():
    return (single_cell_enabled() and bool(ASSIGNMENTS_BY_DAY)
            and all(op.exists(path) for path in ASSIGNMENTS_BY_DAY.values()))


rule cnmf_usage_all_days:
    """Mean program usage per variant over the cells of every day of the cNMF fit."""
    input:
        usage=sc_path("cnmf_usage"),
        assignments=list(ASSIGNMENTS_BY_DAY.values()),
        pegrna=sc_path("pegrna_names"),
        annotations=(op.join(SC_DIR, "cell_annotations.tsv")
                     if h5ad_path() else []),
    output:
        usage=USAGE_ALL_DAYS,
        spread=op.join(SC_DIR, "cnmf_per_cell_spread_all_days.tsv"),
    params:
        days=" ".join(ASSIGNMENTS_BY_DAY),
        perturbed=lambda w: SINGLE_CELL.get("perturbed_level", "KO"),
        annotations=lambda w, input: (f"--annotations {input.annotations}"
                                      if input.annotations else ""),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "cnmf_usage_all_days.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/cnmf_usage.py \
            --usage {input.usage} \
            --assignments {input.assignments} \
            --pegrna-names {input.pegrna} \
            --day {params.days} \
            --perturbed-level {params.perturbed} \
            {params.annotations} \
            --usage-output {output.usage} \
            --spread-output {output.spread}
        """


rule cnmf_provenance:
    """What the top gene table is ranked on, and which column is which program.

    The workflow names programs from a file that records neither. The check
    fails the rule rather than writing a verdict, since every program name and
    every bulk score downstream rests on it. ADR 0016.
    """
    input:
        top_genes=sc_path("cnmf_top_genes"),
        scores=sc_path("cnmf_spectra_scores"),
        loadings=sc_path("cnmf_loadings"),
        usage=sc_path("cnmf_usage"),
    output:
        verdict=op.join(SC_DIR, "cnmf_provenance.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "cnmf_provenance.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/cnmf_provenance.py \
            --top-genes {input.top_genes} \
            --spectra-scores {input.scores} \
            --loadings {input.loadings} \
            --usage {input.usage} \
            --depth {params.depth} \
            --output {output.verdict}
        """


rule cnmf_program_labels:
    """Name each program after the cell state its top genes belong to.

    Derived from the marker sets rather than written down, so a refactorisation
    at a different k renames itself. ADR 0016.
    """
    input:
        top_genes=sc_path("cnmf_top_genes"),
        usage=sc_path("cnmf_usage"),
        markers=config["cnmf_program_markers"],
    output:
        labels=op.join(SC_DIR, "cnmf_program_labels.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
        min_hits=SINGLE_CELL.get("label_min_hits", 2),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "cnmf_program_labels.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/program_labels.py \
            --top-genes {input.top_genes} \
            --markers {input.markers} \
            --usage {input.usage} \
            --depth {params.depth} \
            --min-hits {params.min_hits} \
            --output {output.labels}
        """


rule program_bulk_scores:
    """The program gene sets scored in every bulk library.

    A different measurement of the same edits rather than a second look at the
    same cells, which is what makes the comparison worth making. ADR 0016.
    """
    input:
        counts=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        symbols=op.join(REFERENCE_DIR, "gene_symbols.tsv"),
        top_genes=sc_path("cnmf_top_genes"),
        samples=config["samples"],
    output:
        scores=op.join(SC_DIR, "program_bulk_scores.tsv"),
        null=op.join(SC_DIR, "program_bulk_null.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
        null_sets=SINGLE_CELL.get("null_sets", 200),
        seed=SINGLE_CELL.get("null_seed", 1),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "program_bulk_scores.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/program_bulk_scores.py \
            --counts {input.counts} \
            --symbols {input.symbols} \
            --top-genes {input.top_genes} \
            --samples {input.samples} \
            --depth {params.depth} \
            --null-sets {params.null_sets} \
            --seed {params.seed} \
            --null-output {output.null} \
            --output {output.scores}
        """


rule program_gene_effects:
    """The bulk fold change and the cryptic acceptor count of each program gene.

    The gene level under the program scores: whether a program moves in the
    bulk because its genes move, and whether those same genes carry the splicing
    phenotype. ADR 0016.
    """
    input:
        top_genes=sc_path("cnmf_top_genes"),
        differential=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(EXPRESSION_CONTRASTS)),
        sites=CRYPTIC_SITES,
    output:
        effects=op.join(SC_DIR, "program_gene_effects.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "program_gene_effects.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/program_gene_effects.py \
            --top-genes {input.top_genes} \
            --differential {input.differential} \
            --sites {input.sites} \
            --depth {params.depth} \
            --output {output.effects}
        """


rule gene_concordance:
    """The screen's per variant differential expression against the bulk's.

    Every screen edit against every bulk edit, so the mismatched pairs are the
    null the matched one has to beat. ADR 0021.
    """
    input:
        screen_lfc=sc_path("screen_de_lfc"),
        screen_padj=sc_path("screen_de_padj"),
        differential=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(EXPRESSION_CONTRASTS)),
        names=config["screen_variant_names"],
    output:
        pairs=op.join(SC_DIR, "gene_concordance_pairs.tsv"),
        signs=op.join(SC_DIR, "gene_concordance_signs.tsv"),
        sign_pairs=op.join(SC_DIR, "gene_concordance_sign_pairs.tsv"),
        genes=op.join(SC_DIR, "gene_concordance_genes.tsv"),
        responsive=op.join(SC_DIR, "gene_concordance_responsive_lfc.tsv"),
    params:
        fdr=SINGLE_CELL.get("concordance_fdr", 0.05),
        controls=lambda w: " ".join(sorted(CONTROL_CONDITIONS)),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "gene_concordance.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/gene_concordance.py \
            --screen-lfc {input.screen_lfc} \
            --screen-padj {input.screen_padj} \
            --differential {input.differential} \
            --names {input.names} \
            --controls {params.controls} \
            --fdr {params.fdr} \
            --pairs-output {output.pairs} \
            --signs-output {output.signs} \
            --sign-pairs-output {output.sign_pairs} \
            --genes-output {output.genes} \
            --responsive-output {output.responsive}
        """


rule gene_concordance_report:
    """Whether the two platforms agree about an edit, or only about editing."""
    input:
        pairs=op.join(SC_DIR, "gene_concordance_pairs.tsv"),
        signs=op.join(SC_DIR, "gene_concordance_signs.tsv"),
        genes=op.join(SC_DIR, "gene_concordance_genes.tsv"),
        responsive=op.join(SC_DIR, "gene_concordance_responsive_lfc.tsv"),
        checksums=op.join(SC_DIR, "input_checksums.tsv"),
        differential=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(EXPRESSION_CONTRASTS)),
        samples=config["samples"],
        allele_fraction=results("qc", "allele_fraction.tsv"),
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        correlations="workflow/report/correlations.R",
        rmd="workflow/report/gene_concordance.Rmd",
    output:
        html=results("reports", "gene_concordance.html"),
    params:
        day=lambda w: SINGLE_CELL.get("day", "d6"),
        fdr=SINGLE_CELL.get("concordance_fdr", 0.05),
        differential_prefix=op.join(EXPRESSION_DIR, "edger_dge_results"),
        commit=report_version("workflow/report/gene_concordance.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "single_cell", "gene_concordance_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                pairs = '{input.pairs}',
                signs = '{input.signs}',
                genes = '{input.genes}',
                responsive_lfc = '{input.responsive}',
                differential = '{params.differential_prefix}',
                samples = '{input.samples}',
                allele_fraction = '{input.allele_fraction}',
                checksums = '{input.checksums}',
                day = '{params.day}',
                fdr = {params.fdr},
                commit = '{params.commit}'))"
        """


rule cnmf_program_report:
    """Whether the programs separate variants, and whether that is fitness."""
    input:
        usage=op.join(SC_DIR, "cnmf_usage_by_variant.tsv"),
        spread=op.join(SC_DIR, "cnmf_per_cell_spread.tsv"),
        labels=op.join(SC_DIR, "cnmf_program_labels.tsv"),
        # Only when the matrices the check needs are configured; the report
        # renders a note in their absence rather than the DAG failing. The path
        # itself goes through params so the report always receives it.
        provenance_table=lambda w: [op.join(SC_DIR, "cnmf_provenance.tsv")]
                                   if cnmf_matrices_present() else [],
        bulk_scores=op.join(SC_DIR, "program_bulk_scores.tsv"),
        bulk_null=op.join(SC_DIR, "program_bulk_null.tsv"),
        gene_effects=op.join(SC_DIR, "program_gene_effects.tsv"),
        cryptic=CRYPTIC_SITES,
        screen_names=config["screen_variant_names"],
        fitness=umbrella_file("fitness"),
        mixscape=umbrella_file("mixscape_summary"),
        checksums=op.join(SC_DIR, "input_checksums.tsv"),
        conditions=config["conditions"],
        theme="workflow/report/theme.R",
        correlations="workflow/report/correlations.R",
        rmd="workflow/report/cnmf_programs.Rmd",
    output:
        html=results("reports", "cnmf_programs.html"),
    params:
        provenance=op.join(SC_DIR, "cnmf_provenance.tsv"),
        day=lambda w: SINGLE_CELL.get("day", "d6"),
        mixscape_day=lambda w: SINGLE_CELL.get("day", "d6").lstrip("d"),
        min_cells=lambda w: SINGLE_CELL.get("min_cells_per_variant", 100),
        source=lambda w: pinned_provenance(UMBRELLA, "fitness"),
        commit=report_version("workflow/report/cnmf_programs.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "single_cell", "cnmf_program_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                usage = '{input.usage}',
                spread = '{input.spread}',
                labels = '{input.labels}',
                provenance = '{params.provenance}',
                bulk_scores = '{input.bulk_scores}',
                bulk_null = '{input.bulk_null}',
                gene_effects = '{input.gene_effects}',
                cryptic = '{input.cryptic}',
                screen_names = '{input.screen_names}',
                fitness = '{input.fitness}',
                mixscape = '{input.mixscape}',
                checksums = '{input.checksums}',
                mixscape_day = {params.mixscape_day},
                conditions = '{input.conditions}',
                day = '{params.day}',
                min_cells = {params.min_cells},
                metadata_source = '{params.source}',
                commit = '{params.commit}'))"
        """


CLUSTERABILITY = SINGLE_CELL.get("clusterability", {})
CLUSTERABILITY_DIR = op.join(SC_DIR, "clusterability")
CLUSTERABILITY_TABLES = ("sets.tsv", "dispersion.tsv", "variant_shift.tsv",
                         "silhouette.tsv", "gap.tsv", "splits.tsv", "bootstrap.tsv",
                         "coassignment.tsv", "clusters.tsv", "profiles.tsv")


rule screen_clusterability:
    """Whether the screen's variants form groups at all, against shuffled cells.

    The lab's clustering picks the number of groups by silhouette, which cannot
    answer "one group". This rule writes the tests that can, for the questions
    of 2026-10-14 in questions.html.
    """
    input:
        usage=sc_path("cnmf_usage"),
        assignments=sc_path("guide_assignments"),
        pegrna=sc_path("pegrna_names"),
        annotations=(op.join(SC_DIR, "cell_annotations.tsv") if h5ad_path() else []),
        betas=lambda w: optional_sc_input("program_betas"),
        lab_clusters=lambda w: optional_sc_input("lab_clusters"),
        script="workflow/scripts/screen_clusterability.py",
    output:
        tables=expand(op.join(CLUSTERABILITY_DIR, "{table}"),
                      table=CLUSTERABILITY_TABLES),
    params:
        day=lambda w: SINGLE_CELL.get("day", "d6"),
        out_dir=CLUSTERABILITY_DIR,
        min_cells=lambda w: CLUSTERABILITY.get("min_cells", 100),
        permutations=lambda w: CLUSTERABILITY.get("permutations", 1000),
        bootstraps=lambda w: CLUSTERABILITY.get("bootstraps", 200),
        bootstrap_k=lambda w: " ".join(str(k) for k in
                                       CLUSTERABILITY.get("bootstrap_k", [8])),
        seed=lambda w: CLUSTERABILITY.get("seed", 1),
        annotations=lambda w, input: (f"--annotations {input.annotations}"
                                      if input.annotations else ""),
        betas=lambda w, input: f"--betas {input.betas}" if input.betas else "",
        lab_clusters=lambda w, input: (f"--lab-clusters {input.lab_clusters}"
                                       if input.lab_clusters else ""),
    threads: 4
    resources:
        mem_mb_per_cpu=8000,
        runtime=240,
    conda:
        "../envs/mofa.yaml"
    log:
        op.join(LOGS, "single_cell", "screen_clusterability.log"),
    shell:
        """
        exec > {log} 2>&1
        export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads}
        python -u workflow/scripts/screen_clusterability.py \
            --usage {input.usage} \
            --assignments {input.assignments} \
            --pegrna-names {input.pegrna} \
            --day {params.day} \
            {params.annotations} \
            {params.betas} \
            {params.lab_clusters} \
            --min-cells {params.min_cells} \
            --permutations {params.permutations} \
            --bootstraps {params.bootstraps} \
            --bootstrap-k {params.bootstrap_k} \
            --seed {params.seed} \
            --output-dir {params.out_dir}
        """


MIXSCAPE_CHALLENGE = SINGLE_CELL.get("mixscape_challenge", {})
MIXSCAPE_CHALLENGE_DIR = op.join(SC_DIR, "mixscape_challenge")


rule mixscape_challenge:
    """Mixscape on relabelled control cells, and on the variants per setting."""
    input:
        h5ad=h5ad_path(),
    output:
        null=op.join(MIXSCAPE_CHALLENGE_DIR, "null_calls.tsv"),
        settings=op.join(MIXSCAPE_CHALLENGE_DIR, "settings_calls.tsv"),
    params:
        day=lambda w: SINGLE_CELL.get("day", "d6"),
        replicates=MIXSCAPE_CHALLENGE.get("replicates", 5),
        fake_sizes=",".join(str(size) for size in
                            MIXSCAPE_CHALLENGE.get("fake_sizes", ["half", 400])),
        settings=MIXSCAPE_CHALLENGE.get(
            "settings", "lab=5:0.3;pertpy_default=5:0.25;relaxed=2:0.1"),
        seed=MIXSCAPE_CHALLENGE.get("seed", 1),
    threads: 4
    resources:
        mem_mb_per_cpu=16000,
        runtime=720,
    conda:
        "../envs/pertpy.yaml"
    log:
        op.join(LOGS, "single_cell", "mixscape_challenge.log"),
    shell:
        """
        exec > {log} 2>&1
        export OMP_NUM_THREADS={threads} NUMBA_NUM_THREADS={threads}
        # -u so the progress lines reach the log as they are printed.
        python -u workflow/scripts/mixscape_challenge.py \
            --h5ad {input.h5ad} \
            --day {params.day} \
            --replicates {params.replicates} \
            --fake-sizes '{params.fake_sizes}' \
            --settings '{params.settings}' \
            --seed {params.seed} \
            --null-output {output.null} \
            --settings-output {output.settings}
        """


def single_cell_targets():
    if not single_cell_enabled():
        return []
    targets = [results("reports", "cnmf_programs.html")]
    if screen_de_present():
        targets.append(results("reports", "gene_concordance.html"))
    if h5ad_path():
        targets.extend([op.join(MIXSCAPE_CHALLENGE_DIR, "null_calls.tsv"),
                        op.join(MIXSCAPE_CHALLENGE_DIR, "settings_calls.tsv")])
    targets.extend(expand(op.join(CLUSTERABILITY_DIR, "{table}"),
                          table=CLUSTERABILITY_TABLES))
    return targets


rule single_cell_all:
    input:
        single_cell_targets(),
