FIGURES_DIR = results("reports", "figures")
AGREED_FIGURE_NAMES = ["agreed_figure_3", "agreed_figure_4", "agreed_supplementary_figure_3",
                       "agreed_supplementary_figure_4"]
AGREED_PANEL_NAMES = (
    ["panel_3" + letter for letter in "abcdefgh"]
    + ["panel_4ab", "panel_4c", "panel_4d", "panel_4e"]
    + ["panel_ed5" + letter for letter in "abcdefgh"]
    + ["panel_ed6" + letter for letter in "abcde"]
)


def optional_table(path, present):
    return path if present or op.exists(path) else ""


FIGURE_CONCORDANCE = optional_table(
    op.join(SC_DIR, "gene_concordance_pairs.tsv"),
    single_cell_enabled() and screen_de_present())
FIGURE_CONCORDANCE_SIGNS = optional_table(
    op.join(SC_DIR, "gene_concordance_sign_pairs.tsv"),
    single_cell_enabled() and screen_de_present())
FIGURE_COHORT_PAIRS = optional_table(
    op.join(LIT_DIR, "cohort_sharing_pairs.tsv"), literature_enabled())
FIGURE_COHORT_SAMPLES = optional_table(
    op.join(LIT_DIR, "embedding", "samples.tsv"), literature_enabled())
FIGURE_COHORT_SETS = optional_table(
    op.join(LIT_DIR, "cohort_sharing_sets.tsv"), literature_enabled())
FIGURE_BOUND = STRUCTURE.get("bound", ["9K1R"])[0]
FIGURE_PLACEMENT = optional_table(
    op.join(STRUCTURE_OUT, f"sf3b1_placement_{FIGURE_BOUND}.tsv"),
    structure_enabled())
FIGURE_BACKGROUND = optional_table(
    op.join(STRUCTURE_OUT, f"sf3b1_background_{FIGURE_BOUND}.tsv"),
    structure_enabled())
FIGURE_HEAT_REPEATS = optional_table(HEAT_REPEATS, structure_enabled())
FIGURE_CNMF_USAGE = optional_table(
    op.join(SC_DIR, "cnmf_usage_by_variant.tsv"), single_cell_enabled())
FIGURE_CNMF_LABELS = optional_table(
    op.join(SC_DIR, "cnmf_program_labels.tsv"), single_cell_enabled())
FIGURE_INPUTS = dict(
    summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
    events=expand(
        op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
        read_set=[EXPRESSION["integration_read_set"]],
        contrast=sorted(RMATS_CONTRASTS),
        event=RMATS_EVENTS,
    ),
    stats=EVENT_STATS,
    differential=expand(
        op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
        contrast=sorted(RMATS_CONTRASTS)),
    samples=config["samples"],
    conditions=config["conditions"],
    palette=config["palette"],
    literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
    gene_counts=op.join(EXPRESSION_DIR, "gene_counts.tsv"),
    mixscape=umbrella_file("mixscape_summary"),
    allele_fraction=results("qc", "allele_fraction.tsv"),
    sharing_pairs=op.join(RMATS_DIR, "event_sharing_pairs.tsv"),
    direction=op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_direction_summary.tsv"),
    cryptic_windows=op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_windows.tsv"),
    calibration=op.join(RMATS_DIR, "rmats_calibration.tsv"),
    sashimi_events=op.join(SASHIMI_DIR, "tracks", "events.tsv"),
    sashimi_junctions=op.join(SASHIMI_DIR, "tracks", "junctions.tsv"),
    features=FEATURES_TABLE,
    uniprot=STRUCTURE["uniprot"],
    library_psi=op.join(RMATS_DIR, "library_psi.tsv"),
    significant_events=op.join(RMATS_DIR, "significant_events.tsv"),
    event_consequence=op.join(RMATS_DIR, "event_consequence.tsv"),
    regulator_logfc=op.join(EXPRESSION_SPLICING_DIR, "regulator_logfc.tsv"),
    fitness=umbrella_file("fitness"),
    amplicons=umbrella_file("amplicons"),
    optional=[path for path in (FIGURE_CONCORDANCE, FIGURE_CONCORDANCE_SIGNS,
                                FIGURE_COHORT_PAIRS, FIGURE_COHORT_SAMPLES,
                                FIGURE_COHORT_SETS,
                                FIGURE_PLACEMENT, FIGURE_BACKGROUND,
                                FIGURE_HEAT_REPEATS, FIGURE_CNMF_USAGE,
                                FIGURE_CNMF_LABELS) if path],
    theme="workflow/report/theme.R",
    condition_names="workflow/report/conditions.R",
    outliers="workflow/report/outliers.R",
    rmats_helpers="workflow/report/rmats.R",
    correlations="workflow/report/correlations.R",
    panels="workflow/report/figures.R",
    figure4_panels="workflow/report/figure4_panels.R",
    heat_severity_panels="workflow/report/heat_severity_panels.R",
    similarity="workflow/report/similarity.R",
    mofa_panels="workflow/report/mofa_panels.R",
)
FIGURE_PARAMS = dict(
    rmats_dir=RMATS_DIR,
    read_set=EXPRESSION["integration_read_set"],
    expression_dir=EXPRESSION_DIR,
    mixscape_day=SINGLE_CELL.get("day", "d6").lstrip("d"),
    concordance_pairs=FIGURE_CONCORDANCE,
    concordance_signs=FIGURE_CONCORDANCE_SIGNS,
    cohort_pairs=FIGURE_COHORT_PAIRS,
    cohort_samples=FIGURE_COHORT_SAMPLES,
    cohort_sets=FIGURE_COHORT_SETS,
    placement=FIGURE_PLACEMENT,
    background=FIGURE_BACKGROUND,
    heat_repeats=FIGURE_HEAT_REPEATS,
    cnmf_usage=FIGURE_CNMF_USAGE,
    cnmf_labels=FIGURE_CNMF_LABELS,
    sashimi_dir=SASHIMI_DIR,
    figure_dir=FIGURES_DIR,
    fdr=RMATS["fdr"],
    min_delta_psi=RMATS["min_delta_psi"],
    min_reads=RMATS["min_reads_per_replicate"],
    psi_floor=EVENT_FILTER["psi_floor"],
    min_mean_reads=EVENT_FILTER["min_mean_reads"],
    expression_fdr=EXPRESSION["fdr"],
    sharing_q=SHARING["q_value"],
    min_shift=CRYPTIC["min_shift_nt"],
    max_shift=CRYPTIC["max_shift_nt"],
    heat_4_7="{}-{}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
    background_contrast=FEATURES["background_contrast"],
    amplicon_day=AMPLICONS["day"],
    min_amplicon_reads=AMPLICONS["min_aligned_reads"],
)
FIGURE_RENDER = """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                summary = '{input.summary}',
                rmats_dir = '{params.rmats_dir}',
                event_stats = '{input.stats}',
                read_set = '{params.read_set}',
                expression_dir = '{params.expression_dir}',
                gene_counts = '{input.gene_counts}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                literature = '{input.literature}',
                mixscape = '{input.mixscape}',
                mixscape_day = {params.mixscape_day},
                concordance_pairs = '{params.concordance_pairs}',
                concordance_signs = '{params.concordance_signs}',
                allele_fraction = '{input.allele_fraction}',
                sharing_pairs = '{input.sharing_pairs}',
                direction = '{input.direction}',
                cryptic_windows = '{input.cryptic_windows}',
                cohort_pairs = '{params.cohort_pairs}',
                cohort_samples = '{params.cohort_samples}',
                cohort_sets = '{params.cohort_sets}',
                placement = '{params.placement}',
                background = '{params.background}',
                heat_repeats = '{params.heat_repeats}',
                calibration = '{input.calibration}',
                sashimi_dir = '{params.sashimi_dir}',
                sashimi_events = '{input.sashimi_events}',
                sashimi_junctions = '{input.sashimi_junctions}',
                features = '{input.features}',
                library_psi = '{input.library_psi}',
                significant_events = '{input.significant_events}',
                event_consequence = '{input.event_consequence}',
                regulator_logfc = '{input.regulator_logfc}',
                fitness = '{input.fitness}',
                amplicons = '{input.amplicons}',
                amplicon_day = '{params.amplicon_day}',
                min_amplicon_reads = {params.min_amplicon_reads},
                cnmf_usage = '{params.cnmf_usage}',
                cnmf_labels = '{params.cnmf_labels}',
                uniprot = '{input.uniprot}',
                figure_dir = '{params.figure_dir}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                psi_floor = {params.psi_floor},
                min_mean_reads = {params.min_mean_reads},
                expression_fdr = {params.expression_fdr},
                sharing_q = {params.sharing_q},
                min_shift_nt = {params.min_shift},
                max_shift_nt = {params.max_shift},
                heat_4_7 = '{params.heat_4_7}',
                background_contrast = '{params.background_contrast}',
                commit = '{params.commit}'))"
        """


rule agreed_figures:
    input:
        **FIGURE_INPUTS,
        draft_rmd="workflow/report/assembled_figures.Rmd",
        rmd="workflow/report/agreed_figures.Rmd",
    output:
        html=results("reports", "agreed_figures.html"),
        figures=expand(op.join(FIGURES_DIR, "{name}.{extension}"),
                       name=AGREED_FIGURE_NAMES, extension=["pdf", "svg", "png"]),
        panels=expand(op.join(FIGURES_DIR, "agreed_panels", "{name}.{extension}"),
                      name=AGREED_PANEL_NAMES, extension=["pdf", "svg", "png"]),
        dse_de_genes=op.join(FIGURES_DIR, "agreed_dse_de_genes.tsv"),
        panel_events=op.join(FIGURES_DIR, "agreed_panel_events.tsv"),
    params:
        **FIGURE_PARAMS,
        commit=report_version("workflow/report/agreed_figures.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "reports", "agreed_figures.log"),
    shell:
        FIGURE_RENDER


rule literature_target_table:
    input:
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        consequence=op.join(RMATS_DIR, "event_consequence.tsv"),
        tested=op.join(RMATS_DIR, "tested_genes.tsv"),
        expression=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(RMATS_CONTRASTS)),
        gtf=ANNOTATION_GTF,
        panels=op.join(FIGURES_DIR, "agreed_panel_events.tsv"),
        references="config/sf3b1_literature_references.tsv",
        script="workflow/scripts/literature_target_table.py",
        consequence_script="workflow/scripts/event_consequence.py",
    output:
        table=results("reports", "literature_targets.tsv"),
    params:
        read_set=EXPRESSION["integration_read_set"],
        assembly=REFERENCE["assembly"],
        annotation=REFERENCE["gencode_release"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        expression_fdr=EXPRESSION["fdr"],
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "reports", "literature_target_table.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --literature {input.literature} \
            --events {input.events} \
            --consequence {input.consequence} \
            --tested {input.tested} \
            --expression {input.expression} \
            --gtf {input.gtf} \
            --panels {input.panels} \
            --references {input.references} \
            --read-set {params.read_set} \
            --assembly {params.assembly} \
            --annotation {params.annotation} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --expression-fdr {params.expression_fdr} \
            --output {output.table}
        """
