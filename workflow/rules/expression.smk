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


def questions_clusterability_input():
    """The clusterability tables when the screen arm can write them, else none."""
    return questions_optional_input(op.join(SC_DIR, "clusterability", "sets.tsv"),
                                    single_cell_enabled())


def questions_screen_sources():
    """table=path for the screen inputs this report quotes, for its Sources table."""
    named = (("cNMF usage", "cnmf_usage"), ("guide calls", "guide_assignments"),
             ("pegRNA names", "pegrna_names"), ("program betas", "program_betas"),
             ("lab clusters", "lab_clusters"), ("screen DE", "screen_de_lfc"))
    return ";".join(f"{label}={sc_path(key)}" for label, key in named
                    if sc_path(key))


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
        clusterability=lambda w: questions_clusterability_input(),
        library_psi=op.join(RMATS_DIR, "library_psi.tsv"),
        significant_events=op.join(RMATS_DIR, "significant_events.tsv"),
        library_logcpm=op.join(EXPRESSION_DIR, "expression_splicing", "library_logcpm.tsv"),
        responsive_lfc=lambda w: questions_optional_input(
            op.join(SC_DIR, "gene_concordance_responsive_lfc.tsv"), screen_de_present()),
        cnmf_usage=lambda w: questions_optional_input(
            op.join(SC_DIR, "cnmf_usage_by_variant.tsv"), single_cell_enabled()),
        correlations="workflow/report/correlations.R",
        similarity="workflow/report/similarity.R",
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
        lab_clusters=lambda w: questions_screen_path("lab_clusters"),
        screen_sources=lambda w: questions_screen_sources(),
        clusterability_dir=lambda w, input: (op.dirname(input.clusterability[0])
                                             if input.clusterability else ""),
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
                clusterability_dir = '{params.clusterability_dir}',
                library_psi = '{input.library_psi}',
                significant_events = '{input.significant_events}',
                library_logcpm = '{input.library_logcpm}',
                responsive_lfc = '{input.responsive_lfc}',
                cnmf_usage = '{input.cnmf_usage}',
                lab_clusters = '{params.lab_clusters}',
                screen_sources = '{params.screen_sources}',
                permutations = {params.permutations},
                min_window_events = {params.min_window_events},
                low_editing_pct = {params.low_editing_pct},
                report_commits = '{params.report_commits}',
                commit = '{params.commit}'))"
        """


EXPRESSION_SPLICING = EXPRESSION["expression_splicing"]
EXPRESSION_SPLICING_DIR = op.join(EXPRESSION_DIR, "expression_splicing")
EXPRESSION_SPLICING_TABLES = [
    "pls_axes.tsv", "pls_agreement.tsv", "pls_null.tsv", "pls_scores.tsv",
    "pls_leave_one_out.tsv", "pls_genes.tsv", "pls_events.tsv", "pls_top_gene_logfc.tsv",
    "pls_top_event_dpsi.tsv", "cis_genes.tsv", "cis_tests.tsv", "cis_pooled.tsv",
    "cis_share.tsv", "consequence_counts.tsv", "regulator_enrichment.tsv",
    "regulator_autoregulation.tsv", "regulator_logfc.tsv", "within_edit.tsv",
    "within_summary.tsv", "modules.tsv", "library_logcpm.tsv", "library_de_calls.tsv"]


rule expression_splicing:
    """Splicing against differential expression across edits. ADR 0041."""
    input:
        features=lambda w: FEATURES_TABLE,
        differential=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(EXPRESSION_CONTRASTS)),
        counts=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
        samples=config["samples"],
        library_psi=op.join(RMATS_DIR, "library_psi.tsv"),
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        consequence=op.join(RMATS_DIR, "event_consequence.tsv"),
        direction=op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_direction_events.tsv"),
        allele_fraction=results("qc", "allele_fraction.tsv"),
        functions="workflow/scripts/expression_splicing_functions.R",
        script="workflow/scripts/expression_splicing.R",
    output:
        tables=[op.join(EXPRESSION_SPLICING_DIR, name) for name in EXPRESSION_SPLICING_TABLES],
    params:
        output_dir=EXPRESSION_SPLICING_DIR,
        # Written by edger_dge but not declared by it, ADR 0036.
        gene_sets=op.join(EXPRESSION_DIR, "camera_gsa.rds"),
        de_fdr=EXPRESSION["fdr"],
        min_edits=EXPRESSION_SPLICING["min_edits"],
        strict_edits=EXPRESSION_SPLICING["sensitivity_min_edits"],
        permutations=EXPRESSION_SPLICING["permutations"],
        bootstraps=EXPRESSION_SPLICING["bootstraps"],
        axes=EXPRESSION_SPLICING["axes"],
        seed=EXPRESSION_SPLICING["seed"],
        background=config["edit_features"]["background_contrast"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/edger.yaml"
    log:
        op.join(LOGS, "expression", "expression_splicing.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {input.script} \
            --output-dir={params.output_dir} \
            --features={input.features} \
            --de-dir={EXPRESSION_DIR} \
            --samples={input.samples} \
            --library-psi={input.library_psi} \
            --significant-events={input.events} \
            --direction-events={input.direction} \
            --allele-fraction={input.allele_fraction} \
            --consequence={input.consequence} \
            --gene-sets={params.gene_sets} \
            --counts={input.counts} \
            --de-fdr={params.de_fdr} \
            --min-edits={params.min_edits} \
            --sensitivity-min-edits={params.strict_edits} \
            --permutations={params.permutations} \
            --bootstraps={params.bootstraps} \
            --seed={params.seed} \
            --axes={params.axes} \
            --background={params.background}
        """


rule expression_splicing_report:
    """Whether splicing and the transcriptome move together, and how. ADR 0041."""
    input:
        tables=[op.join(EXPRESSION_SPLICING_DIR, name) for name in EXPRESSION_SPLICING_TABLES],
        features=lambda w: FEATURES_TABLE,
        theme="workflow/report/theme.R",
        rmd="workflow/report/expression_splicing.Rmd",
    output:
        html=results("reports", "expression_splicing.html"),
    params:
        table_dir=EXPRESSION_SPLICING_DIR,
        figure_dir=results("reports", "figures", "expression_splicing"),
        cnmf_usage=lambda w: optional_table(op.join(SC_DIR, "cnmf_usage_by_variant.tsv"),
                                            single_cell_enabled()),
        cnmf_labels=lambda w: optional_table(op.join(SC_DIR, "cnmf_program_labels.tsv"),
                                             single_cell_enabled()),
        permutations=EXPRESSION_SPLICING["permutations"],
        bootstraps=EXPRESSION_SPLICING["bootstraps"],
        min_edits=EXPRESSION_SPLICING["min_edits"],
        de_fdr=EXPRESSION["fdr"],
        commit=report_version("workflow/report/expression_splicing.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "expression", "expression_splicing_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                table_dir = '{params.table_dir}',
                features = '{input.features}',
                figure_dir = '{params.figure_dir}',
                cnmf_usage = '{params.cnmf_usage}',
                cnmf_labels = '{params.cnmf_labels}',
                permutations = {params.permutations},
                bootstraps = {params.bootstraps},
                min_edits = {params.min_edits},
                de_fdr = {params.de_fdr},
                commit = '{params.commit}'))"
        """


MOFA = EXPRESSION["mofa"]
# One fit per entry of mofa.fits, named after its output directory and report.
MOFA_FITS = MOFA["fits"]
MOFA_DIR = op.join(EXPRESSION_DIR, "{fit}")
MOFA_TABLES = ["views.tsv", "factor_scores.tsv", "variance_explained.tsv", "weights.tsv",
               "factor_lead.tsv", "factor_covariates.tsv", "stability_seeds.tsv",
               "stability_leave_one_edit_out.tsv", "sensitivity.tsv", "edit_scores.tsv",
               "edit_groups.tsv"]


def mofa_fitted_edits(wildcards):
    """The edited conditions of a fit; its projected edits are left out. ADR 0047."""
    projected = MOFA_FITS[wildcards.fit].get("projected") or []
    return [c for c in CONDITIONS
            if CONDITION_TABLE.loc[c, "group"] == "edited" and c not in projected]


def mofa_structure_tables(names):
    return [op.join(STRUCTURE_OUT, name) for name in names] if structure_enabled() else []


rule mofa:
    """MOFA2 over the edited libraries: expression and splicing by class. ADR 0042, 0043,
    0047."""
    input:
        logcpm=op.join(EXPRESSION_SPLICING_DIR, "library_logcpm.tsv"),
        events=op.join(EXPRESSION_SPLICING_DIR, "pls_events.tsv"),
        library_psi=op.join(RMATS_DIR, "library_psi.tsv"),
        significant=op.join(RMATS_DIR, "significant_events.tsv"),
        de_calls=op.join(EXPRESSION_SPLICING_DIR, "library_de_calls.tsv"),
        samples=config["samples"],
        allele_fraction=results("qc", "allele_fraction.tsv"),
        script="workflow/scripts/mofa_views.py",
    output:
        tables=[op.join(MOFA_DIR, name) for name in MOFA_TABLES],
    params:
        output_dir=MOFA_DIR,
        edits=lambda w: " ".join(mofa_fitted_edits(w)),
        factors=MOFA["factors"],
        seeds=MOFA["seeds"],
        iterations=MOFA["iterations"],
        min_view_features=MOFA["min_view_features"],
        min_edits=EXPRESSION_SPLICING["min_edits"],
        strict_edits=EXPRESSION_SPLICING["sensitivity_min_edits"],
        exclude_gene=config["sf3b1"]["symbol"],
    wildcard_constraints:
        fit="|".join(MOFA_FITS),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=480,
    conda:
        "../envs/mofa.yaml"
    log:
        op.join(LOGS, "expression", "{fit}.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --logcpm {input.logcpm} \
            --library-psi {input.library_psi} \
            --pls-events {input.events} \
            --significant-events {input.significant} \
            --de-calls {input.de_calls} \
            --min-edits {params.min_edits} \
            --strict-edits {params.strict_edits} \
            --exclude-gene {params.exclude_gene} \
            --samples {input.samples} \
            --allele-fraction {input.allele_fraction} \
            --edits {params.edits} \
            --factors {params.factors} \
            --seeds {params.seeds} \
            --iterations {params.iterations} \
            --min-view-features {params.min_view_features} \
            --output-dir {params.output_dir}
        """


rule mofa_report:
    """Edits grouped by shared expression and splicing factors. ADR 0042, 0047."""
    input:
        tables=[op.join(MOFA_DIR, name) for name in MOFA_TABLES],
        features=lambda w: FEATURES_TABLE,
        samples=config["samples"],
        star_metrics=results("qc", "star_metrics.wide.tsv"),
        allele_fraction=results("qc", "allele_fraction.tsv"),
        regulator_logfc=op.join(EXPRESSION_SPLICING_DIR, "regulator_logfc.tsv"),
        event_consequence=op.join(RMATS_DIR, "event_consequence.tsv"),
        library_logcpm=op.join(EXPRESSION_SPLICING_DIR, "library_logcpm.tsv"),
        de_calls=op.join(EXPRESSION_SPLICING_DIR, "library_de_calls.tsv"),
        differential=expand(op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
                            contrast=sorted(EXPRESSION_CONTRASTS)),
        # Inputs, not params, so the report waits for them; empty when the arm is off.
        cnmf_usage_all_days=lambda w: [USAGE_ALL_DAYS] if all_days_enabled() else [],
        sugp1_edits=lambda w: [SUGP1_EDITS] if sugp1_enabled() else [],
        other_placements=lambda w: mofa_structure_tables(
            "sf3b1_placement_{}.tsv".format(entry) for entry in STRUCTURE.get("bound", [])[1:]),
        mutant_shifts=lambda w: mofa_structure_tables(
            "sf3b1_shift_edits_{}.tsv".format(mutant) for mutant in sorted(MUTANTS)),
        theme="workflow/report/theme.R",
        figures="workflow/report/figures.R",
        panels="workflow/report/mofa_panels.R",
        rmd="workflow/report/mofa.Rmd",
    output:
        html=results("reports", "{fit}.html"),
    params:
        table_dir=MOFA_DIR,
        figure_dir=results("reports", "figures", "{fit}"),
        export_dir=results("reports", "tables", "{fit}"),
        differential_prefix=op.join(EXPRESSION_DIR, "edger_dge_results"),
        other_placements=lambda w, input: ",".join(input.other_placements),
        mutant_shifts=lambda w, input: ",".join(input.mutant_shifts),
        placement=lambda w: optional_table(
            op.join(STRUCTURE_OUT, "sf3b1_placement_{}.tsv".format(
                STRUCTURE.get("bound", ["9K1R"])[0])), structure_enabled()),
        heat_repeats=lambda w: optional_table(HEAT_REPEATS, structure_enabled()),
        # Written by edger_dge but not declared by it, ADR 0036.
        gene_sets=op.join(EXPRESSION_DIR, "camera_gsa.rds"),
        cnmf_usage=lambda w: optional_table(op.join(SC_DIR, "cnmf_usage_by_variant.tsv"),
                                            single_cell_enabled()),
        cnmf_labels=lambda w: optional_table(op.join(SC_DIR, "cnmf_program_labels.tsv"),
                                             single_cell_enabled()),
        cnmf_spectra=lambda w: optional_table(sc_path("cnmf_spectra_scores"),
                                              single_cell_enabled()),
        regulators=" ".join(MOFA["regulators"]),
        hotspot=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["cancer_hotspot"]),
        edit_clusters=lambda w: MOFA_FITS[w.fit]["edit_clusters"],
        commit=report_version("workflow/report/mofa.Rmd"),
    wildcard_constraints:
        fit="|".join(MOFA_FITS),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "expression", "{fit}_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                table_dir = '{params.table_dir}',
                features = '{input.features}',
                figure_dir = '{params.figure_dir}',
                export_dir = '{params.export_dir}',
                samples = '{input.samples}',
                star_metrics = '{input.star_metrics}',
                allele_fraction = '{input.allele_fraction}',
                placement = '{params.placement}',
                heat_repeats = '{params.heat_repeats}',
                gene_sets = '{params.gene_sets}',
                cnmf_usage = '{params.cnmf_usage}',
                cnmf_labels = '{params.cnmf_labels}',
                cnmf_usage_all_days = '{input.cnmf_usage_all_days}',
                sugp1_edits = '{input.sugp1_edits}',
                other_placements = '{params.other_placements}',
                mutant_shifts = '{params.mutant_shifts}',
                cnmf_spectra = '{params.cnmf_spectra}',
                regulator_logfc = '{input.regulator_logfc}',
                event_consequence = '{input.event_consequence}',
                library_logcpm = '{input.library_logcpm}',
                de_calls = '{input.de_calls}',
                differential = '{params.differential_prefix}',
                regulators = '{params.regulators}',
                hotspot = '{params.hotspot}',
                edit_clusters = {params.edit_clusters},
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
        targets.append(results("reports", "expression_splicing.html"))
        targets.extend(results("reports", fit + ".html") for fit in MOFA_FITS)
    return targets


rule expression_all:
    input:
        expression_targets(),
