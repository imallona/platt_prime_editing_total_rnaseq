"""Differential gene expression, from the STAR gene counts."""

EXPRESSION = config["expression"]
EXPRESSION_DIR = op.join(RESULTS, "expression")
EXPRESSION_CONTRASTS = condition_contrasts(EXPRESSION["control_consequences"])


# One tiny file written from the condition table; a Slurm job for it would cost
# more than the write.
localrules:
    expression_manifest,


rule collect_gene_counts:
    """One gene by library count matrix, pools summed."""
    input:
        counts=expand_sample_pools(op.join(RESULTS, "align", "pass2", "{sample}",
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
        html=op.join(RESULTS, "reports", "edger_dge.html"),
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
            output_file = normalizePath('{output.html}', mustWork = FALSE),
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
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        distance_helpers="workflow/report/distances.R",
        outliers="workflow/report/outliers.R",
        rmats_helpers="workflow/report/rmats.R",
        rmd="workflow/report/integration.Rmd",
    output:
        html=op.join(RESULTS, "reports", "integration.html"),
    params:
        expression_dir=EXPRESSION_DIR,
        rmats_dir=RMATS_DIR,
        read_set=EXPRESSION["integration_read_set"],
        gene=config["sf3b1"]["symbol"],
        fdr=EXPRESSION["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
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
            output_file = normalizePath('{output.html}', mustWork = FALSE),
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
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                commit = '{params.commit}'))"
        """


def expression_targets():
    """The integration report needs rMATS, so it is dropped when rMATS is off."""
    if not as_bool(EXPRESSION["enabled"], "expression.enabled"):
        return []
    targets = [op.join(RESULTS, "reports", "edger_dge.html")]
    if as_bool(RMATS["enabled"], "splicing.rmats.enabled"):
        targets.append(op.join(RESULTS, "reports", "integration.html"))
    return targets


rule expression_all:
    input:
        expression_targets(),
