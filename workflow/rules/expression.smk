EXPRESSION = config["expression"]
EXPRESSION_DIR = results("expression")
EXPRESSION_CONTRASTS = condition_contrasts(EXPRESSION["control_consequences"])
localrules:
    expression_manifest,


rule collect_gene_counts:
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
