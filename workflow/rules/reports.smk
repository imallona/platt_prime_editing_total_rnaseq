"""The index page over whatever reports this configuration builds.

Included last, so the module target functions it reads are already defined.
"""


FIGURES_DIR = results("reports", "figures")
FIGURE_NAMES = ["figure_3", "figure_4", "supplementary_figure_3", "supplementary_figure_4",
                "supplementary_figure_5", "supplementary_figure_6",
                "variant_supplementary_figure_6_full_heatmap"]
AGREED_FIGURE_NAMES = ["agreed_figure_3", "agreed_figure_4", "agreed_supplementary_figure_3",
                       "agreed_supplementary_figure_4"]
# One file per panel, for assembly outside R.
AGREED_PANEL_NAMES = (
    ["panel_3" + letter for letter in "abcdefgh"]
    + ["panel_4ab", "panel_4c", "panel_4d", "panel_4e"]
    + ["panel_ed5" + letter for letter in "abcdefgh"]
    + ["panel_ed6" + letter for letter in "abcde"]
)


def figures_enabled():
    """The assembled figures need both readouts."""
    return (as_bool(RMATS["enabled"], "splicing.rmats.enabled")
            and as_bool(EXPRESSION["enabled"], "expression.enabled"))


def optional_table(path, present):
    """A table this configuration does not write, or a copy already on disk.

    A rule that can build the table wins. Otherwise an existing file is read,
    which is how a laptop draws the panels of the screen rules it cannot run.
    The report draws a placeholder where the path is empty.
    """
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


# The inputs, params and render call of both figure reports. The agreed
# figures reuse the draft's chunks, so they read the same tables.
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


rule assembled_figures:
    """The manuscript figures, as PDF and SVG beside the page that shows them.

    Every panel is redrawn from the tables the other reports read, at the
    print theme. The acceptor panels read the junction tracks; the
    rmats2sashimiplot PDFs of the same events are copied beside the figure.
    """
    input:
        **FIGURE_INPUTS,
        rmd="workflow/report/assembled_figures.Rmd",
    output:
        html=results("reports", "assembled_figures.html"),
        figures=expand(op.join(FIGURES_DIR, "{name}.{extension}"),
                       name=FIGURE_NAMES, extension=["pdf", "svg", "png"]),
    params:
        **FIGURE_PARAMS,
        commit=report_version("workflow/report/assembled_figures.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "reports", "assembled_figures.log"),
    shell:
        FIGURE_RENDER


rule agreed_figures:
    """The panels agreed with the assembler, rearranged from the draft figures.

    agreed_figures.Rmd runs the data and panel chunks of assembled_figures.Rmd
    and lays the panels out again, with a few new ones.
    """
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
    """Supplementary table of the known missplicing targets and their events.

    Reads the panel events the agreed figures write, so the figure_panel column
    names the events those figures draw.
    """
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


def report_index_inputs():
    """Every report html the enabled modules produce."""
    candidates = [
        results("reports", "alignment_qc.html"),
        results("reports", "multiqc.html"),
        results("reports", "splicing_sashimi.html"),
    ]
    if figures_enabled():
        candidates.append(results("reports", "assembled_figures.html"))
        candidates.append(results("reports", "agreed_figures.html"))
        candidates.append(results("reports", "figure_candidates.html"))
    for targets in (splicing_targets(), expression_targets(),
                    single_cell_targets(), literature_targets(),
                    structure_targets()):
        candidates.extend(targets)
    reports = results("reports")
    return sorted({path for path in candidates
                   if path.endswith(".html") and op.dirname(path) == reports})


rule reports_index:
    """One page linking the reports, grouped as config/reports.tsv says."""
    input:
        reports=report_index_inputs(),
        # Built with the figures, not linked from the index.
        tables=[results("reports", "literature_targets.tsv")] if figures_enabled() else [],
        metadata=config["reports_index"],
        script="workflow/scripts/build_reports_index.py",
    output:
        html=results("reports", "index.html"),
    params:
        commit=report_version("config/reports.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=10,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reports", "index.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/build_reports_index.py \
            --metadata {input.metadata} \
            --output {output.html} \
            --commit '{params.commit}' \
            {input.reports}
        """
rule figure_candidates:
    """Candidate panels for the splicing against expression slot. ADR 0041.

    Alternatives to the agreed figures, drawn from the same tables at the
    print theme, so a panel can be compared before it is adopted. D1 counts the
    DEGs shared across edits from the edgeR tables of every edit.
    """
    input:
        tables=[op.join(EXPRESSION_SPLICING_DIR, name) for name in EXPRESSION_SPLICING_TABLES],
        dge=[op.join(EXPRESSION_DIR, f"edger_dge_results_{contrast}.tsv")
             for contrast in FEATURE_CONTRASTS if contrast.endswith(FEATURE_SUFFIX)],
        features=lambda w: FEATURES_TABLE,
        fitness=umbrella_file("fitness"),
        palette=config["palette"],
        conditions=config["conditions"],
        theme="workflow/report/theme.R",
        figures="workflow/report/figures.R",
        sharedness="workflow/report/dge_sharedness.R",
        rmd="workflow/report/figure_candidates.Rmd",
    output:
        html=results("reports", "figure_candidates.html"),
        figures=expand(op.join(FIGURES_DIR, "{name}.{extension}"),
                       name=["candidate_axes", "candidate_axes_supplement", "dge_sharedness"],
                       extension=["pdf", "svg", "png"]),
        source_data=expand(op.join(FIGURES_DIR, "dge_sharedness_{table}.tsv"),
                           table=["genes", "bubbles", "recurrence"]),
    params:
        table_dir=EXPRESSION_SPLICING_DIR,
        dge_suffix=FEATURE_SUFFIX,
        figure_dir=FIGURES_DIR,
        commit=report_version("workflow/report/figure_candidates.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "expression", "figure_candidates.log"),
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
                palette = '{input.palette}',
                conditions = '{input.conditions}',
                figure_dir = '{params.figure_dir}',
                fitness = '{input.fitness}',
                dge_tables = '{input.dge}',
                dge_suffix = '{params.dge_suffix}',
                commit = '{params.commit}'))"
        """
