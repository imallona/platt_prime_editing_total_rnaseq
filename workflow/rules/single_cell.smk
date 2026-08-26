"""Reading the single cell screen outputs, which are produced elsewhere.

Nothing here runs cNMF or mixscape. The factorisation, the guide calls and the
mixscape classification come from the lab's analysis on the cluster. These rules
read the small tables out of it. The paths are config entries because the files
sit outside this workflow's results tree.
"""

SINGLE_CELL = config.get("single_cell", {})
SC_DIR = op.join(RESULTS, "single_cell")

# Paths written with $USER, as config.euler.yaml does for everything else.
SC_PATH_KEYS = ("cnmf_usage", "cnmf_top_genes", "guide_assignments",
                "pegrna_names", "h5ad", "fitness", "mixscape_summary")
SC_REQUIRED = tuple(k for k in SC_PATH_KEYS
                    if k not in ("h5ad", "fitness", "mixscape_summary"))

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
    output:
        table=op.join(SC_DIR, "input_checksums.tsv"),
    params:
        h5ad=lambda w: (f"--file combined_moi1_h5ad={h5ad_path()}"
                        if h5ad_path() else ""),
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
    """Mean programme usage per variant, and the per-cell spread behind it."""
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


rule cnmf_programme_labels:
    """Name each programme after the cell state its top genes belong to.

    Derived from the marker sets rather than written down, so a refactorisation
    at a different k renames itself. ADR 0016.
    """
    input:
        top_genes=sc_path("cnmf_top_genes"),
        usage=sc_path("cnmf_usage"),
        markers=config["cnmf_programme_markers"],
    output:
        labels=op.join(SC_DIR, "cnmf_programme_labels.tsv"),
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
        op.join(LOGS, "single_cell", "cnmf_programme_labels.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/programme_labels.py \
            --top-genes {input.top_genes} \
            --markers {input.markers} \
            --usage {input.usage} \
            --depth {params.depth} \
            --min-hits {params.min_hits} \
            --output {output.labels}
        """


rule programme_bulk_scores:
    """The programme gene sets scored in every bulk library.

    A different measurement of the same edits rather than a second look at the
    same cells, which is what makes the comparison worth making. ADR 0016.
    """
    input:
        counts=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        symbols=op.join(REFERENCE_DIR, "gene_symbols.tsv"),
        top_genes=sc_path("cnmf_top_genes"),
        samples=config["samples"],
    output:
        scores=op.join(SC_DIR, "programme_bulk_scores.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "programme_bulk_scores.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/programme_bulk_scores.py \
            --counts {input.counts} \
            --symbols {input.symbols} \
            --top-genes {input.top_genes} \
            --samples {input.samples} \
            --depth {params.depth} \
            --output {output.scores}
        """


rule programme_gene_effects:
    """The bulk fold change and the cryptic acceptor count of each programme gene.

    The gene level under the programme scores: whether a programme moves in the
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
        effects=op.join(SC_DIR, "programme_gene_effects.tsv"),
    params:
        depth=SINGLE_CELL.get("label_depth", 30),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "single_cell", "programme_gene_effects.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/programme_gene_effects.py \
            --top-genes {input.top_genes} \
            --differential {input.differential} \
            --sites {input.sites} \
            --depth {params.depth} \
            --output {output.effects}
        """


rule cnmf_programme_report:
    """Whether the programmes separate variants, and whether that is fitness."""
    input:
        usage=op.join(SC_DIR, "cnmf_usage_by_variant.tsv"),
        spread=op.join(SC_DIR, "cnmf_per_cell_spread.tsv"),
        labels=op.join(SC_DIR, "cnmf_programme_labels.tsv"),
        bulk_scores=op.join(SC_DIR, "programme_bulk_scores.tsv"),
        gene_effects=op.join(SC_DIR, "programme_gene_effects.tsv"),
        cryptic=CRYPTIC_SITES,
        screen_names=config["screen_variant_names"],
        fitness=umbrella_file("fitness"),
        mixscape=umbrella_file("mixscape_summary"),
        checksums=op.join(SC_DIR, "input_checksums.tsv"),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmd="workflow/report/cnmf_programs.Rmd",
    output:
        html=op.join(RESULTS, "reports", "cnmf_programs.html"),
    params:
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
        op.join(LOGS, "single_cell", "cnmf_programme_report.log"),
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
                bulk_scores = '{input.bulk_scores}',
                gene_effects = '{input.gene_effects}',
                cryptic = '{input.cryptic}',
                screen_names = '{input.screen_names}',
                fitness = '{input.fitness}',
                mixscape = '{input.mixscape}',
                checksums = '{input.checksums}',
                mixscape_day = {params.mixscape_day},
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                day = '{params.day}',
                min_cells = {params.min_cells},
                metadata_source = '{params.source}',
                commit = '{params.commit}'))"
        """


def single_cell_targets():
    if not single_cell_enabled():
        return []
    return [op.join(RESULTS, "reports", "cnmf_programs.html")]


rule single_cell_all:
    input:
        single_cell_targets(),
