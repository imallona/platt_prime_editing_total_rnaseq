SINGLE_CELL = config.get("single_cell", {})
SC_DIR = results("single_cell")
CONTROL_CONDITIONS = sorted(c for c in CONDITIONS
                            if CONDITION_TABLE.loc[c, "group"] == "control")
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
    entry = UMBRELLA.get("files", {}).get(name, {})
    commit = UMBRELLA.get("commit", "unpinned")[:8]
    return op.join(METADATA_DIR, commit, op.basename(entry.get("path", name)))


def umbrella_outputs():
    return {name: umbrella_file(name) for name in UMBRELLA.get("files", {})}


def umbrella_arguments(output):
    return " ".join(
        '--file "{}={}={}"'.format(entry["path"], entry["sha256"], output[name])
        for name, entry in sorted(UMBRELLA.get("files", {}).items()))


def sc_path(key):
    return op.expandvars(SINGLE_CELL.get(key) or "")


def single_cell_enabled():
    if not as_bool(SINGLE_CELL.get("enabled", False), "single_cell.enabled"):
        return False
    return all(sc_path(key) and op.exists(sc_path(key)) for key in SC_REQUIRED)


def screen_de_present():
    return all(sc_path(key) and op.exists(sc_path(key))
               for key in ("screen_de_lfc", "screen_de_padj"))


def h5ad_path():
    path = sc_path("h5ad")
    return path if path and op.exists(path) else ""


rule fetch_umbrella_metadata:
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


rule sc_cell_annotations:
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


rule cnmf_program_labels:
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


rule gene_concordance:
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
