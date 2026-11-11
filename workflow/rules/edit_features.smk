"""One wide feature table over the edited conditions. ADR 0036.

After every module whose tables it joins and before reports.smk.
"""

FEATURES = config["edit_features"]
AMPLICONS = config["amplicons"]
SCREEN_DIR = FEATURES["screen_dir"]
FEATURES_TABLE = results("reports", "edit_features.tsv")
FEATURE_CONTRASTS = sorted(EXPRESSION_CONTRASTS)
# The control label the item is read off the contrast name with.
FEATURE_SUFFIX = "_vs_" + "_".join(sorted(EXPRESSION["control_consequences"]))


def feature_table(path, present):
    """A table this configuration writes, or a copy already on disk, else none.

    The screen and literature arms run only on the cluster, so a laptop joins
    the copies it has and leaves the columns of a missing table as NA.
    """
    return path if present or op.exists(path) else ""


FEATURE_OPTIONAL = {
    "acceptor_direction": feature_table(
        op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_direction_summary.tsv"),
        cryptic_enabled()),
    "concordance": feature_table(
        op.join(SC_DIR, "gene_concordance_pairs.tsv"),
        single_cell_enabled() and screen_de_present()),
    "cnmf_usage": feature_table(
        op.join(SC_DIR, "cnmf_usage_by_variant.tsv"), single_cell_enabled()),
    "cnmf_labels": feature_table(
        op.join(SC_DIR, "cnmf_program_labels.tsv"), single_cell_enabled()),
    "cohort_pairs": feature_table(
        op.join(LIT_DIR, "cohort_sharing_pairs.tsv"), literature_enabled()),
    "placement": feature_table(
        op.join(STRUCTURE_OUT,
                f"sf3b1_placement_{STRUCTURE.get('bound', ['9K1R'])[0]}.tsv"),
        structure_enabled()),
}
if not (FEATURE_OPTIONAL["cnmf_usage"] and FEATURE_OPTIONAL["cnmf_labels"]):
    FEATURE_OPTIONAL["cnmf_usage"] = FEATURE_OPTIONAL["cnmf_labels"] = ""


def feature_optional_arguments():
    return " ".join(f"--{name.replace('_', '-')} {path}"
                    for name, path in FEATURE_OPTIONAL.items() if path)


rule edit_features:
    """Join the per edit readouts into one row per edited condition."""
    input:
        conditions=config["conditions"],
        samples=config["samples"],
        allele_fraction=results("qc", "allele_fraction.tsv"),
        amplicons=lambda w: umbrella_file("amplicons"),
        variant_effects=op.join(SCREEN_DIR, "variant_effects.tsv"),
        depletion_rates=op.join(SCREEN_DIR, "depletion_rates.tsv"),
        provenance=op.join(SCREEN_DIR, "provenance.tsv"),
        dge=expand(op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
                   contrast=FEATURE_CONTRASTS),
        rmats_summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        optional=[path for path in FEATURE_OPTIONAL.values() if path],
        script="workflow/scripts/edit_features.py",
    output:
        table=FEATURES_TABLE,
    params:
        # Side outputs of edger_dge that its rule does not declare, so they
        # cannot be inputs; the dge tables of the same job order the two rules.
        camera=lambda w: " ".join(
            path for path in expand(
                op.join(EXPRESSION_DIR, "camera_gsa_results_{contrast}.tsv"),
                contrast=FEATURE_CONTRASTS) if op.exists(path)),
        edits=",".join(c for c in CONDITIONS
                       if CONDITION_TABLE.loc[c, "group"] == "edited"),
        contrast_suffix=FEATURE_SUFFIX,
        background=FEATURES["background_contrast"],
        read_set=FEATURES["read_set"],
        fdr=EXPRESSION["fdr"],
        gene_set_fdr=FEATURES["gene_set_fdr"],
        slope_fdr=FEATURES["slope_fdr"],
        upstream_share=FEATURES["a3ss_upstream_share"],
        concordance_gene_set=FEATURES["concordance_gene_set"],
        cnmf_subset=FEATURES["cnmf_subset"],
        cnmf_control_prefix=FEATURES["cnmf_control_prefix"],
        cohort_class=FEATURES["cohort_class"],
        amplicon_day=AMPLICONS["day"],
        min_amplicon_reads=AMPLICONS["min_aligned_reads"],
        optional=feature_optional_arguments(),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=15,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reports", "edit_features.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/edit_features.py \
            --conditions {input.conditions} \
            --samples {input.samples} \
            --allele-fraction {input.allele_fraction} \
            --amplicons {input.amplicons} \
            --amplicon-day {params.amplicon_day} \
            --min-amplicon-reads {params.min_amplicon_reads} \
            --variant-effects {input.variant_effects} \
            --depletion-rates {input.depletion_rates} \
            --dge {input.dge} \
            --camera {params.camera} \
            --rmats-summary {input.rmats_summary} \
            --items {params.edits} \
            --contrast-suffix {params.contrast_suffix} \
            --background-contrast {params.background} \
            --read-set {params.read_set} \
            --fdr {params.fdr} \
            --gene-set-fdr {params.gene_set_fdr} \
            --slope-fdr {params.slope_fdr} \
            --a3ss-upstream-share {params.upstream_share} \
            --concordance-gene-set {params.concordance_gene_set} \
            --cnmf-subset {params.cnmf_subset} \
            --cnmf-control-prefix {params.cnmf_control_prefix} \
            --cohort-class {params.cohort_class} \
            {params.optional} \
            --output {output.table}
        """


rule edit_features_all:
    input:
        FEATURES_TABLE,
