"""Differential gene expression, from the STAR gene counts."""

EXPRESSION = config["expression"]
QUESTIONS_REFERENCE = EXPRESSION["reference_condition"]
QUESTIONS = EXPRESSION["questions"]
EXPRESSION_DIR = results("expression")
EXPRESSION_CONTRASTS = condition_contrasts(EXPRESSION["control_consequences"])


# One tiny file written from the condition table; a Slurm job for it would cost
# more than the write.
localrules:
    expression_manifest,


rule collect_gene_counts:
    """One gene by library count matrix, pools summed."""
    input:
        counts=expand_sample_pools(results("align", "pass2", "{sample}",
                                           "{pool}", "ReadsPerGene.out.tab")),
    output:
        matrix=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        assignment=op.join(EXPRESSION_DIR, "gene_assignment.tsv"),
    params:
        strandedness=config["strandedness"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "expression", "collect_gene_counts.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/gene_counts_matrix.py \
            --counts {input.counts} \
            --strandedness {params.strandedness} \
            --matrix {output.matrix} \
            --assignment {output.assignment}
        """


rule expression_manifest:
    """Which conditions sit on which side of each contrast.

    Same shape and the same staleness guard as rmats_manifest: the tables are
    inputs and the contrast list is in params, so a changed definition triggers
    a rerun from either side.
    """
    input:
        samples=config["samples"],
        conditions=config["conditions"],
    output:
        table=op.join(EXPRESSION_DIR, "contrasts.tsv"),
    params:
        contrasts=sorted(EXPRESSION_CONTRASTS),
    run:
        rows = [
            {"contrast": contrast, "role": role, "condition_id": condition}
            for contrast in sorted(EXPRESSION_CONTRASTS)
            for role, members in zip(("test", "control"),
                                     EXPRESSION_CONTRASTS[contrast])
            for condition in members
        ]
        pd.DataFrame(rows).to_csv(output.table, sep="\t", index=False)


rule edger_dge:
    """edgeR quasi-likelihood tests, one per contrast, and camera over MSigDB."""
    input:
        matrix=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        assignment=op.join(EXPRESSION_DIR, "gene_assignment.tsv"),
        manifest=op.join(EXPRESSION_DIR, "contrasts.tsv"),
        gtf=ANNOTATION_GTF,
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        distances="workflow/report/distances.R",
        outliers="workflow/report/outliers.R",
        rmd="workflow/report/edger_dge.Rmd",
    output:
        html=results("reports", "edger_dge.html"),
        results=expand(op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
                       contrast=sorted(EXPRESSION_CONTRASTS)),
        se=op.join(EXPRESSION_DIR, "edger_dge.rds"),
        distances=op.join(EXPRESSION_DIR, "library_distances.tsv"),
    params:
        outdir=EXPRESSION_DIR,
        design=EXPRESSION["design"],
        dispersion_from=EXPRESSION["dispersion_from"],
        min_lfc=EXPRESSION["min_lfc"],
        control_consequences=",".join(EXPRESSION["control_consequences"]),
        fdr=EXPRESSION["fdr"],
        distance_metric=EXPRESSION["distance_metric"],
        top_genes=EXPRESSION["top_genes"],
        camera=str(as_bool(EXPRESSION["camera"]["enabled"],
                           "expression.camera.enabled")).upper(),
        organism=EXPRESSION["camera"]["organism"],
        collections=",".join(EXPRESSION["camera"]["collections"]),
        literature_sets=str(as_bool(EXPRESSION["camera"]["literature_sets"],
                                    "expression.camera.literature_sets")).upper(),
        min_size=EXPRESSION["camera"]["min_size"],
        max_size=EXPRESSION["camera"]["max_size"],
        commit=report_version("workflow/report/edger_dge.Rmd"),
    threads: 1
    resources:
        # 54 libraries by 60000 genes is small. The cost is camera over GO BP,
        # which is some 7500 sets before the size filter, and the pairwise
        # distances, which are 1378 pairs for 53 libraries.
        mem_mb_per_cpu=16000,
        runtime=240,
    conda:
        "../envs/edger.yaml"
    log:
        op.join(LOGS, "expression", "edger_dge.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                matrix = '{input.matrix}',
                assignment = '{input.assignment}',
                manifest = '{input.manifest}',
                gtf = '{input.gtf}',
                literature = '{input.literature}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                outdir = '{params.outdir}',
                design = '{params.design}',
                dispersion_from = '{params.dispersion_from}',
                min_lfc = {params.min_lfc},
                control_consequences = '{params.control_consequences}',
                fdr = {params.fdr},
                distance_metric = '{params.distance_metric}',
                top_genes = {params.top_genes},
                camera = {params.camera},
                organism = '{params.organism}',
                collections = '{params.collections}',
                literature_sets = {params.literature_sets},
                min_size = {params.min_size},
                max_size = {params.max_size},
                commit = '{params.commit}'))"
        """


rule integration_report:
    """Expression and splicing on the same contrasts, in one report."""
    input:
        dge=expand(op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
                   contrast=sorted(EXPRESSION_CONTRASTS)),
        expression_manifest=op.join(EXPRESSION_DIR, "contrasts.tsv"),
        distances=op.join(EXPRESSION_DIR, "library_distances.tsv"),
        rmats_manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[EXPRESSION["integration_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        samples=config["samples"],
        allele_fraction=results("qc", "allele_fraction.tsv"),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        correlations="workflow/report/correlations.R",
        condition_names="workflow/report/conditions.R",
        distance_helpers="workflow/report/distances.R",
        outliers="workflow/report/outliers.R",
        rmats_helpers="workflow/report/rmats.R",
        stats=results("splicing", "rmats", "event_stats.tsv"),
        rmd="workflow/report/integration.Rmd",
    output:
        html=results("reports", "integration.html"),
    params:
        expression_dir=EXPRESSION_DIR,
        rmats_dir=RMATS_DIR,
        read_set=EXPRESSION["integration_read_set"],
        gene=config["sf3b1"]["symbol"],
        fdr=EXPRESSION["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=RMATS["event_filter"]["psi_floor"],
        min_mean_reads=RMATS["event_filter"]["min_mean_reads"],
        commit=report_version("workflow/report/integration.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "expression", "integration_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                expression_dir = '{params.expression_dir}',
                expression_manifest = '{input.expression_manifest}',
                distances = '{input.distances}',
                rmats_dir = '{params.rmats_dir}',
                rmats_manifest = '{input.rmats_manifest}',
                literature = '{input.literature}',
                read_set = '{params.read_set}',
                gene = '{params.gene}',
                samples = '{input.samples}',
                allele_fraction = '{input.allele_fraction}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                psi_floor = {params.psi_floor},
                min_mean_reads = {params.min_mean_reads},
                event_stats = '{input.stats}',
                commit = '{params.commit}'))"
        """


def questions_optional_input(path, present):
    """An optional input as a list, since snakemake reads "" as a missing file."""
    return [path] if optional_table(path, present) else []


def questions_challenge_table(name):
    """A mixscape challenge table when the screen object is readable, else none."""
    return questions_optional_input(op.join(SC_DIR, "mixscape_challenge", name),
                                    single_cell_enabled() and bool(h5ad_path()))


def questions_screen_path(key):
    """A screen table named in the config, or empty when it is not on disk."""
    path = sc_path(key)
    return path if path and op.exists(path) else ""


rule questions_report:
    """Answers to the questions of 2026-08-19 and 2026-09-11, from the tables.

    It links to the other reports rather than redrawing their figures, so what
    is here is only the part they do not carry: editing efficiency beside the
    two counts, the attenuated expression response, the event class share
    along the protein, the mixscape challenge, and the HEAT 4-8, similarity and
    severity questions. The screen, structure and feature tables are read
    through functions because their modules are included after this one.
    """
    input:
        features=lambda w: FEATURES_TABLE,
        direction=lambda w: questions_optional_input(
            op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_direction_summary.tsv"),
            cryptic_enabled()),
        sharing_pairs=op.join(RMATS_DIR, "event_sharing_pairs.tsv"),
        mixscape=lambda w: umbrella_file("mixscape_summary"),
        mixscape_null=lambda w: questions_challenge_table("null_calls.tsv"),
        mixscape_settings=lambda w: questions_challenge_table("settings_calls.tsv"),
        correlations="workflow/report/correlations.R",
        challenge_helpers="workflow/report/mixscape_challenge.R",
        question_panels="workflow/report/questions_panels.R",
        summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        counts=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        results=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(RMATS_CONTRASTS)),
        star_metrics=results("qc", "star_metrics.wide.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[EXPRESSION["integration_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=op.join(RMATS_DIR, "event_stats.tsv"),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        outliers="workflow/report/outliers.R",
        rmats_helpers="workflow/report/rmats.R",
        rmd="workflow/report/questions.Rmd",
    output:
        html=results("reports", "questions.html"),
        figure=results("reports", "summary_figure.pdf"),
    params:
        expression_dir=EXPRESSION_DIR,
        rnaseq_metrics=results("qc", "rnaseq_metrics"),
        read_set=EXPRESSION["integration_read_set"],
        fdr=EXPRESSION["fdr"],
        reference=QUESTIONS_REFERENCE,
        protein_length=config["sf3b1"]["protein_length"],
        rmats_dir=RMATS_DIR,
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=RMATS["event_filter"]["psi_floor"],
        min_mean_reads=RMATS["event_filter"]["min_mean_reads"],
        overlap_facets=QUESTIONS["overlap_facets"],
        min_overlap_genes=QUESTIONS["min_overlap_genes"],
        figure_dir=lambda w, output: op.dirname(output.html),
        sashimi_dir=results("splicing", "sashimi"),
        windows=";".join(f"{name}={bounds[0]}-{bounds[1]}"
                         for name, bounds in config["sf3b1"]["windows"].items()),
        # Last commit touching each report, so the page says which version of
        # the others it is describing.
        report_commits=";".join(
            f"{name}={report_version(op.join('workflow', 'report', name))}"
            for name in sorted(n for n in os.listdir("workflow/report")
                               if n.endswith(".Rmd"))),
        commit=report_version("workflow/report/questions.Rmd"),
        # Written by edger_dge but not declared by it, ADR 0036.
        camera=op.join(EXPRESSION_DIR, "camera_gsa.rds"),
        heat_repeats=lambda w: optional_table(HEAT_REPEATS, structure_enabled()),
        mixscape_day=lambda w: SINGLE_CELL.get("day", "d6").lstrip("d"),
        screen_de_padj=lambda w: questions_screen_path("screen_de_padj"),
        pertperm_stats=lambda w: questions_screen_path("pertperm_stats"),
        permutations=QUESTIONS.get("permutations", 10000),
        min_window_events=QUESTIONS.get("min_window_events", 5),
        low_editing_pct=QUESTIONS.get("low_editing_pct", 15),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=180,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "expression", "questions_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                summary = '{input.summary}',
                expression_dir = '{params.expression_dir}',
                counts = '{input.counts}',
                star_metrics = '{input.star_metrics}',
                rnaseq_metrics = '{params.rnaseq_metrics}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                windows = '{params.windows}',
                reference_condition = '{params.reference}',
                protein_length = {params.protein_length},
                rmats_dir = '{params.rmats_dir}',
                event_stats = '{input.stats}',
                literature = '{input.literature}',
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                psi_floor = {params.psi_floor},
                min_mean_reads = {params.min_mean_reads},
                overlap_facets = {params.overlap_facets},
                min_overlap_genes = {params.min_overlap_genes},
                figure_dir = '{params.figure_dir}',
                sashimi_dir = '{params.sashimi_dir}',
                features = '{input.features}',
                direction = '{input.direction}',
                sharing_pairs = '{input.sharing_pairs}',
                camera = '{params.camera}',
                heat_repeats = '{params.heat_repeats}',
                mixscape = '{input.mixscape}',
                mixscape_day = {params.mixscape_day},
                mixscape_null = '{input.mixscape_null}',
                mixscape_settings = '{input.mixscape_settings}',
                screen_de_padj = '{params.screen_de_padj}',
                pertperm_stats = '{params.pertperm_stats}',
                permutations = {params.permutations},
                min_window_events = {params.min_window_events},
                low_editing_pct = {params.low_editing_pct},
                report_commits = '{params.report_commits}',
                commit = '{params.commit}'))"
        """


def expression_targets():
    """The integration report needs rMATS, so it is dropped when rMATS is off."""
    if not as_bool(EXPRESSION["enabled"], "expression.enabled"):
        return []
    targets = [results("reports", "edger_dge.html")]
    if as_bool(RMATS["enabled"], "splicing.rmats.enabled"):
        targets.append(results("reports", "integration.html"))
        targets.append(results("reports", "questions.html"))
    return targets


rule expression_all:
    input:
        expression_targets(),
