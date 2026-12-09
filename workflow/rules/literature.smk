LITERATURE = config.get("literature", {})
UVEAL = LITERATURE.get("uveal", {})
CLL = LITERATURE.get("cll", {})
PANCAN = LITERATURE.get("pancan", {})
SPLADDER = LITERATURE.get("spladder", {})
EMBEDDING = LITERATURE.get("embedding", {})
LIT_DIR = op.join(RESOURCES, "literature")
UVEAL_DIR = op.join(LIT_DIR, "uveal")
CLL_DIR = op.join(LIT_DIR, "cll")
PANCAN_DIR = op.join(LIT_DIR, "pancan")
SPLADDER_DIR = op.join(PANCAN_DIR, "spladder")
EMBEDDING_DIR = op.join(LIT_DIR, "embedding")
EMBEDDING_TABLES = ["samples", "events", "signatures", "embedding", "variance",
                    "loadings", "scores", "tests", "checks"]
SDRF = op.join(UVEAL_DIR, "sdrf.txt")


def literature_enabled():
    return as_bool(LITERATURE.get("enabled", False), "literature.enabled")


rule uveal_sdrf:
    output:
        sdrf=SDRF,
    params:
        url=lambda w: f"{UVEAL['base_url']}/{UVEAL['sdrf']}",
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_sdrf.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.sdrf} "{params.url}"
        """


checkpoint uveal_junctions:
    input:
        sdrf=SDRF,
    output:
        directory(op.join(UVEAL_DIR, "junctions")),
    params:
        base=lambda w: UVEAL["base_url"],
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_junctions.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {output}
        cut -f1 -d. <(tail -n +2 {input.sdrf} | cut -f30) | sort -u \
            | while read -r sample; do
            [ -n "$sample" ] || continue
            curl --fail --location --retry 3 --max-time 900 \
                --output "{output}/$sample.junctions.bed" \
                "{params.base}/$sample.junctions.bed"
        done
        ls {output} | wc -l
        """


rule liftover_chain:
    output:
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    params:
        url=lambda w: UVEAL["chain_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "liftover_chain.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.chain} "{params.url}"
        """


def uveal_junction_files(wildcards):
    directory_out = checkpoints.uveal_junctions.get(**wildcards).output[0]
    return sorted(glob.glob(op.join(directory_out, "*.junctions.bed")))


rule uveal_acceptor_pairs:
    input:
        junctions=uveal_junction_files,
    output:
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg19.tsv"),
        usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        bed=op.join(UVEAL_DIR, "acceptor_sites.hg19.bed"),
    params:
        min_shift=lambda w: LITERATURE["min_shift_nt"],
        max_shift=lambda w: LITERATURE["max_shift_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=32000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_acceptor_pairs.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tophat_junctions.py \
            --junctions {input.junctions} \
            --pairs {output.pairs} \
            --usage {output.usage} \
            --bed {output.bed} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift}
        """


rule uveal_liftover:
    input:
        bed=op.join(UVEAL_DIR, "acceptor_sites.hg19.bed"),
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg19.tsv"),
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    output:
        lifted=temp(op.join(UVEAL_DIR, "acceptor_sites.hg38.bed")),
        unmapped=op.join(UVEAL_DIR, "acceptor_sites.unmapped.bed"),
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        report=op.join(UVEAL_DIR, "liftover_report.tsv"),
    params:
        min_kept=lambda w: UVEAL["min_kept_fraction"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/liftover.yaml"
    log:
        op.join(LOGS, "literature", "uveal_liftover.log"),
    shell:
        """
        exec > {log} 2>&1
        liftOver {input.bed} {input.chain} {output.lifted} {output.unmapped}
        python workflow/scripts/liftover_pairs.py \
            --pairs {input.pairs} \
            --lifted {output.lifted} \
            --output {output.pairs} \
            --report {output.report} \
            --min-kept-fraction {params.min_kept}
        """


rule cll_calls_supplement:
    output:
        xlsx=op.join(CLL_DIR, "supplementary_data_3.xlsx"),
    params:
        url=lambda w: CLL["events_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_calls_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.xlsx} "{params.url}"
        """


rule cll_splice_events:
    input:
        xlsx=op.join(CLL_DIR, "supplementary_data_3.xlsx"),
    output:
        events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
    params:
        sheet=lambda w: CLL.get("events_sheet", "Sheet1"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_splice_events.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tang_splice_events.py \
            --xlsx {input.xlsx} \
            --sheet '{params.sheet}' \
            --output {output.events}
        """


rule pancan_supplement:
    output:
        mutations=op.join(PANCAN_DIR, "table_s2_mutations.xlsx"),
        junctions=op.join(PANCAN_DIR, "table_s3_junctions.xlsx"),
    params:
        mutations_url=lambda w: PANCAN["mutations_url"],
        junctions_url=lambda w: PANCAN["junctions_url"],
        mutations_sha256=lambda w: PANCAN["mutations_sha256"],
        junctions_sha256=lambda w: PANCAN["junctions_sha256"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "pancan_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.mutations} "{params.mutations_url}"
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.junctions} "{params.junctions_url}"
        echo "{params.mutations_sha256}  {output.mutations}" | sha256sum --check
        echo "{params.junctions_sha256}  {output.junctions}" | sha256sum --check
        """


rule pancan_tables:
    input:
        mutations=op.join(PANCAN_DIR, "table_s2_mutations.xlsx"),
        junctions=op.join(PANCAN_DIR, "table_s3_junctions.xlsx"),
        script="workflow/scripts/seiler_supplement.py",
    output:
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        pairs=op.join(PANCAN_DIR, "acceptor_pairs.hg19.tsv"),
        bed=op.join(PANCAN_DIR, "acceptor_sites.hg19.bed"),
    params:
        mutations_sheet=lambda w: PANCAN["mutations_sheet"],
        junctions_sheet=lambda w: PANCAN["junctions_sheet"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "pancan_tables.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/seiler_supplement.py \
            --mutations-xlsx {input.mutations} \
            --junctions-xlsx {input.junctions} \
            --mutations-sheet {params.mutations_sheet} \
            --junctions-sheet {params.junctions_sheet} \
            --mutations-output {output.mutations} \
            --pairs-output {output.pairs} \
            --bed-output {output.bed}
        """


def spladder_checksum(cohort):
    path = SPLADDER.get("checksums")
    if not path or not op.exists(path):
        return ""
    with open(path) as handle:
        for line in handle.read().splitlines()[1:]:
            fields = line.split("\t")
            if len(fields) == 2 and fields[0] == cohort:
                return fields[1]
    return ""


rule spladder_psi:
    output:
        psi=op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
    params:
        url=lambda w: SPLADDER["url"].format(cohort=w.cohort),
        sha256=lambda w: spladder_checksum(w.cohort),
    wildcard_constraints:
        cohort="|".join(SPLADDER.get("cohorts", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_{cohort}.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 1800 \
            --output {output.psi} "{params.url}"
        test -n "{params.sha256}" || \
            {{ echo "no checksum for {wildcards.cohort}"; exit 1; }}
        echo "{params.sha256}  {output.psi}" | sha256sum --check
        """


rule spladder_events:
    input:
        psi=ancient(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz")),
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        catalogue=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        script="workflow/scripts/spladder_events.py",
        helper="workflow/scripts/sample_embedding.py",
    output:
        events=op.join(SPLADDER_DIR, "{cohort}_moved.hg38.tsv"),
        universe=op.join(SPLADDER_DIR, "{cohort}_universe.hg38.tsv"),
    params:
        residues=",".join(str(r) for r in SPLADDER.get("residues", [])),
        delta=lambda w: SPLADDER.get("delta_psi", 0.10),
        min_present=lambda w: SPLADDER.get("min_present", 10),
        min_carriers=lambda w: SPLADDER.get("min_carriers", 1),
    wildcard_constraints:
        cohort="|".join(SPLADDER.get("cohorts", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_events_{cohort}.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/spladder_events.py \
            --psi {input.psi} \
            --cohort {wildcards.cohort} \
            --mutations {input.mutations} \
            --catalogue {input.catalogue} \
            --lifted {input.lifted} \
            --residues '{params.residues}' \
            --delta-psi {params.delta} \
            --min-present {params.min_present} \
            --min-carriers {params.min_carriers} \
            --output {output.events} \
            --universe-output {output.universe}
        """


rule cohort_sharing:
    input:
        mats=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"]),
        ),
        stats=EVENT_STATS,
        spladder=expand(op.join(SPLADDER_DIR, "{cohort}_moved.hg38.tsv"),
                        cohort=SPLADDER.get("cohorts", [])),
        universes=expand(op.join(SPLADDER_DIR, "{cohort}_universe.hg38.tsv"),
                         cohort=SPLADDER.get("cohorts", [])),
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        sdrf=SDRF,
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        script="workflow/scripts/cohort_sharing.py",
        helper="workflow/scripts/sample_embedding.py",
    output:
        pairs=op.join(LIT_DIR, "cohort_sharing_pairs.tsv"),
        sets=op.join(LIT_DIR, "cohort_sharing_sets.tsv"),
        members=op.join(LIT_DIR, "cohort_sharing_members.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        wild_type=lambda w: UVEAL["wild_type"],
        classes=",".join(EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"])),
        min_events=lambda w: LITERATURE.get("sharing_min_events", 5),
        uveal_min_reads=EMBEDDING.get("uveal_min_reads", 10),
        uveal_min_delta=lambda w: LITERATURE.get("min_delta_psi", 0.1),
        uveal_min_wild_type=EMBEDDING.get("min_wild_type", 10),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cohort_sharing.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/cohort_sharing.py \
            --mats {input.mats} \
            --event-stats {input.stats} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --spladder {input.spladder} \
            --spladder-universes {input.universes} \
            --uveal-pairs {input.uveal_pairs} \
            --uveal-usage {input.uveal_usage} \
            --sdrf {input.sdrf} \
            --wild-type '{params.wild_type}' \
            --uveal-min-reads {params.uveal_min_reads} \
            --uveal-min-delta {params.uveal_min_delta} \
            --uveal-min-wild-type {params.uveal_min_wild_type} \
            --cll-events {input.cll_events} \
            --classes {params.classes} \
            --min-events {params.min_events} \
            --pairs-output {output.pairs} \
            --sets-output {output.sets} \
            --members-output {output.members}
        """


rule spladder_catalogue:
    input:
        psi=ancient(expand(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
                           cohort=SPLADDER.get("cohorts", []))),
        script="workflow/scripts/spladder_catalogue.py",
    output:
        table=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        bed=op.join(SPLADDER_DIR, "catalogue.hg19.bed"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_catalogue.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/spladder_catalogue.py \
            --psi {input.psi} \
            --table-output {output.table} \
            --bed-output {output.bed}
        """


rule spladder_catalogue_liftover:
    input:
        bed=op.join(SPLADDER_DIR, "catalogue.hg19.bed"),
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    output:
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        unmapped=op.join(SPLADDER_DIR, "catalogue.unmapped.bed"),
    params:
        min_kept=lambda w: UVEAL["min_kept_fraction"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/liftover.yaml"
    log:
        op.join(LOGS, "literature", "spladder_catalogue_liftover.log"),
    shell:
        """
        exec > {log} 2>&1
        liftOver {input.bed} {input.chain} {output.lifted} {output.unmapped}
        before=$(wc -l < {input.bed})
        after=$(wc -l < {output.lifted})
        echo "lifted $after of $before boundaries"
        python -c "import sys; kept = $after / $before; \
sys.exit(0) if kept >= {params.min_kept} else sys.exit(f'only {{kept:.2f}} lifted')"
        """


rule sample_embedding:
    input:
        mats=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"]),
        ),
        contrasts=op.join(RMATS_DIR, "contrasts.tsv"),
        stats=EVENT_STATS,
        catalogue=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        psi=ancient(expand(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
                           cohort=SPLADDER.get("cohorts", []))),
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        sdrf=SDRF,
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        script="workflow/scripts/sample_embedding.py",
        helper="workflow/scripts/rmats_tables.py",
    output:
        tables=expand(op.join(EMBEDDING_DIR, "{table}.tsv"), table=EMBEDDING_TABLES),
        deviations=op.join(EMBEDDING_DIR, "deviations.tsv.gz"),
        standardized=op.join(EMBEDDING_DIR, "standardized.tsv.gz"),
    params:
        outdir=EMBEDDING_DIR,
        cohorts=" ".join(SPLADDER.get("cohorts", [])),
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        wild_type=lambda w: UVEAL["wild_type"],
        classes=",".join(EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"])),
        min_events=EMBEDDING.get("min_events", 10),
        min_quantified=EMBEDDING.get("min_quantified_fraction", 0.8),
        max_fill=EMBEDDING.get("max_fill_fraction", 0.5),
        min_wild_type=EMBEDDING.get("min_wild_type", 10),
        min_carriers=EMBEDDING.get("min_carriers", 3),
        min_signature=EMBEDDING.get("min_signature_events", 5),
        sd_floor=EMBEDDING.get("sd_floor", 0.02),
        components=EMBEDDING.get("components", 3),
        draws=EMBEDDING.get("draws", 1000),
        sign_draws=EMBEDDING.get("sign_draws", 200),
        seed=EMBEDDING.get("seed", 1),
        offset_ratio=EMBEDDING.get("offset_ratio", 10),
        rho_floor=EMBEDDING.get("baseline_rho_floor", 0.3),
        uveal_min_reads=EMBEDDING.get("uveal_min_reads", 10),
    threads: 1
    resources:
        mem_mb_per_cpu=32000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "sample_embedding.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/sample_embedding.py \
            --mats {input.mats} \
            --contrasts {input.contrasts} \
            --event-stats {input.stats} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --spladder-catalogue {input.catalogue} \
            --spladder-lifted {input.lifted} \
            --spladder-psi {input.psi} \
            --cohorts {params.cohorts} \
            --mutations {input.mutations} \
            --uveal-pairs {input.uveal_pairs} \
            --uveal-usage {input.uveal_usage} \
            --sdrf {input.sdrf} \
            --wild-type '{params.wild_type}' \
            --uveal-min-reads {params.uveal_min_reads} \
            --cll-events {input.cll_events} \
            --classes {params.classes} \
            --min-events {params.min_events} \
            --min-quantified-fraction {params.min_quantified} \
            --max-fill-fraction {params.max_fill} \
            --min-wild-type {params.min_wild_type} \
            --min-carriers {params.min_carriers} \
            --min-signature-events {params.min_signature} \
            --sd-floor {params.sd_floor} \
            --components {params.components} \
            --draws {params.draws} \
            --sign-draws {params.sign_draws} \
            --seed {params.seed} \
            --offset-ratio {params.offset_ratio} \
            --baseline-rho-floor {params.rho_floor} \
            --samples-output {params.outdir}/samples.tsv \
            --events-output {params.outdir}/events.tsv \
            --signatures-output {params.outdir}/signatures.tsv \
            --deviations-output {output.deviations} \
            --standardized-output {output.standardized} \
            --embedding-output {params.outdir}/embedding.tsv \
            --variance-output {params.outdir}/variance.tsv \
            --loadings-output {params.outdir}/loadings.tsv \
            --scores-output {params.outdir}/scores.tsv \
            --tests-output {params.outdir}/tests.tsv \
            --checks-output {params.outdir}/checks.tsv
        """


def literature_targets():
    if not literature_enabled():
        return []
    return [results("reports", "cohort_comparison.html")]
