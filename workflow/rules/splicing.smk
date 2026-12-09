RMATS = config["splicing"]["rmats"]
RMATS_EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]
RMATS_READ_SETS = ["all_reads", "reads_125nt"]
RMATS_LIBTYPE = {
    "reverse": "fr-firststrand",
    "forward": "fr-secondstrand",
    "unstranded": "fr-unstranded",
}[config["strandedness"]]
RMATS_DIR = results("splicing", "rmats")
PREP_DIR = op.join(SCRATCH, "splicing", "rmats_prep")
EVENT_SET_DIR = op.join(RMATS_DIR, "event_set")
wildcard_constraints:
    read_set="|".join(RMATS_READ_SETS),
    contrast=r"[^/]+_vs_[^/]+",
    cstat=r"[0-9.]+",
localrules:
    rmats_manifest,


def pool_125nt():
    at_125 = {pool_id(p) for p, v in config["pools"].items()
              if v["read_length"] == 125}
    in_every = set.intersection(
        *({pool_id(p) for p in sample_pools(s)} for s in SAMPLES))
    shared = at_125 & in_every
    if len(shared) != 1:
        raise ValueError(
            "reads_125nt needs exactly one 125 nt pool present in every "
            f"library; 125 nt pools are {sorted(at_125)} and the pools common "
            f"to every library are {sorted(in_every)}"
        )
    return shared.pop()


POOL_125NT = pool_125nt() if SAMPLES else None
RMATS_CONTRASTS = condition_contrasts(RMATS["control_consequences"])
EVENT_FILTER = RMATS["event_filter"]
SHARING = RMATS["sharing"]
EVENT_STATS = op.join(RMATS_DIR, "event_stats.tsv")
CALIBRATION = RMATS["calibration"]
CRYPTIC = RMATS["cryptic"]
CRYPTIC_DIR = op.join(RMATS_DIR, "cryptic")
CONFIGURED = "configured"


def cryptic_stringency():
    sets = {CONFIGURED: {"fdr": RMATS["fdr"],
                         "min_delta_psi": RMATS["min_delta_psi"],
                         "min_reads_per_replicate":
                             RMATS["min_reads_per_replicate"]}}
    sets.update(CRYPTIC.get("extra_stringency") or {})
    return sets


CRYPTIC_STRINGENCY = cryptic_stringency()
CRYPTIC_SET = op.join(CRYPTIC_DIR, "{stringency}")


def stringency_value(wildcards, key):
    return CRYPTIC_STRINGENCY[wildcards.stringency][key]


CRYPTIC_READ_SET = "all_reads"


def prep_read_set(sample, read_set):
    if read_set == "all_reads" or len(sample_pools(sample)) == 1:
        return "all_reads"
    return "reads_125nt"


def read_set_bam(sample, read_set):
    if prep_read_set(sample, read_set) == "all_reads":
        return results("align", "merged", f"{sample}.bam")
    return op.join(SCRATCH, "splicing", "reads_125nt", f"{sample}.bam")


def prep_dir(sample, read_set):
    return op.join(PREP_DIR, prep_read_set(sample, read_set), sample)


def condition_samples(conditions):
    return [
        s for s in SAMPLES if SAMPLE_TABLE.loc[s, "condition_id"] in conditions
    ]


def contrast_groups(contrast):
    conditions, controls = RMATS_CONTRASTS[contrast]
    return condition_samples(conditions), condition_samples(controls)


def rmats_prep_dirs(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    return [prep_dir(s, wildcards.read_set) for s in test + control]


def every_prep_dir():
    return [prep_dir(s, "all_reads") for s in SAMPLES]


def rmats_group_paths(wildcards, group):
    test, control = contrast_groups(wildcards.contrast)
    samples = test if group == "b1" else control
    return ",".join(read_set_bam(s, wildcards.read_set) for s in samples)


rule rmats_125nt_bam:
    input:
        bam=results("align", "merged", "{sample}.bam"),
        bai=results("align", "merged", "{sample}.bam.bai"),
    output:
        bam=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam")),
        bai=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam.bai")),
    params:
        read_group=lambda w: f"{w.sample}.{POOL_125NT}",
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "splicing", "reads_125nt_bam_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools view -b -@ {threads} -r {params.read_group} \
            -o {output.bam} {input.bam}
        samtools index -@ {threads} {output.bam}
        """


RMATS_COMMON = " ".join(filter(None, [
    f"--readLength {RMATS['read_length']}",
    "--variable-read-length",
    f"--libType {RMATS_LIBTYPE}",
    "-t paired",
    "--allow-clipping",
    "--novelSS" if as_bool(RMATS["novel_splice_sites"],
                           "splicing.rmats.novel_splice_sites") else "",
]))


rule rmats_prep:
    input:
        bam=lambda w: read_set_bam(w.sample, w.prep_set),
        bai=lambda w: read_set_bam(w.sample, w.prep_set) + ".bai",
        gtf=ANNOTATION_GTF,
    output:
        prep=directory(op.join(PREP_DIR, "{prep_set}", "{sample}")),
    params:
        bam=lambda w: read_set_bam(w.sample, w.prep_set),
        common=RMATS_COMMON,
    wildcard_constraints:
        prep_set="|".join(RMATS_READ_SETS),
    threads: 4
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_prep_{prep_set}_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        rm -rf {output.prep}
        mkdir -p {output.prep} "${{TMPDIR:-$HOME/tmp}}"
        unused=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_od_XXXXXX")
        trap 'rm -rf "$unused"' EXIT
        echo "{params.bam}" > {output.prep}/b1.txt
        rmats.py \
            --b1 {output.prep}/b1.txt \
            --gtf {input.gtf} \
            {params.common} \
            --task prep \
            --nthread {threads} \
            --od "$unused" \
            --tmp {output.prep}
        count=$(ls {output.prep}/*.rmats | wc -l)
        test "$count" -eq 1 || {{ echo "expected 1 .rmats, found $count"; exit 1; }}
        """


rule rmats_event_set:
    input:
        preps=every_prep_dir(),
        gtf=ANNOTATION_GTF,
    output:
        from_gtf=expand(op.join(EVENT_SET_DIR, "fromGTF.{event}.txt"),
                        event=RMATS_EVENTS),
        events=expand(op.join(EVENT_SET_DIR, "{event}.MATS.JC.txt"),
                      event=RMATS_EVENTS),
        bams=op.join(EVENT_SET_DIR, "b1.txt"),
    params:
        outdir=EVENT_SET_DIR,
        common=RMATS_COMMON,
        bams=",".join(read_set_bam(s, "all_reads") for s in SAMPLES),
    threads: 8
    resources:
        mem_mb_per_cpu=8000,
        runtime=360,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_event_set.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        linked=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_tmp_XXXXXX")
        trap 'rm -rf "$linked"' EXIT
        for prep in {input.preps}; do
            ln -s "$(realpath "$prep")"/*.rmats \
                "$linked/$(basename "$(dirname "$prep")")_$(basename "$prep").rmats"
        done
        echo "{params.bams}" > {output.bams}
        rmats.py \
            --b1 {output.bams} \
            --gtf {input.gtf} \
            {params.common} \
            --task post \
            --statoff \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$linked"
        """


rule rmats_event_stats:
    input:
        events=expand(op.join(EVENT_SET_DIR, "{event}.MATS.JC.txt"),
                      event=RMATS_EVENTS),
    output:
        table=EVENT_STATS,
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_event_stats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/rmats_event_stats.py \
            --mats {input.events} \
            --output {output.table}
        """


rule rmats_run:
    input:
        preps=rmats_prep_dirs,
        event_set=expand(op.join(EVENT_SET_DIR, "fromGTF.{event}.txt"),
                         event=RMATS_EVENTS),
        gtf=ANNOTATION_GTF,
    output:
        events=expand(
            op.join(RMATS_DIR, "{{read_set}}", "{{contrast}}", "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS,
        ),
        summary=op.join(RMATS_DIR, "{read_set}", "{contrast}", "summary.txt"),
    params:
        outdir=op.join(RMATS_DIR, "{read_set}", "{contrast}"),
        b1=lambda w: rmats_group_paths(w, "b1"),
        b2=lambda w: rmats_group_paths(w, "b2"),
        common=RMATS_COMMON,
        event_set=EVENT_SET_DIR,
        cstat=RMATS["cstat"],
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        linked=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_tmp_XXXXXX")
        trap 'rm -rf "$linked"' EXIT
        for prep in {input.preps}; do
            ln -s "$(realpath "$prep")"/*.rmats \
                "$linked/$(basename "$(dirname "$prep")")_$(basename "$prep").rmats"
        done
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            {params.common} \
            --task post \
            --fixed-event-set {params.event_set} \
            --cstat {params.cstat} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$linked"
        """


rule event_sharing:
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        pairs=op.join(RMATS_DIR, "event_sharing_pairs.tsv"),
        sets=op.join(RMATS_DIR, "event_sharing_sets.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        min_events=SHARING["min_events"],
        draws=SHARING["draws"],
        seed=SHARING["seed"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "event_sharing.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/event_sharing.py \
            --mats {input.events} \
            --pairs-output {output.pairs} \
            --sets-output {output.sets} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --min-events {params.min_events} \
            --draws {params.draws} \
            --seed {params.seed}
        """


rule significant_events:
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
        script="workflow/scripts/significant_events.py",
    output:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        tested=op.join(RMATS_DIR, "tested_genes.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        runtime=60,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "significant_events.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --mats {input.events} \
            --events-output {output.events} \
            --tested-output {output.tested} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


rule library_psi:
    input:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        contrasts=op.join(RMATS_DIR, "contrasts.tsv"),
        mats=expand(
            op.join(RMATS_DIR, "all_reads", "{contrast}", "{event}.MATS.JC.txt"),
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        script="workflow/scripts/library_psi.py",
    output:
        table=op.join(RMATS_DIR, "library_psi.tsv"),
    params:
        min_edits=config["expression"]["expression_splicing"]["min_edits"],
        background=config["edit_features"]["background_contrast"],
    threads: 1
    resources:
        runtime=30,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "library_psi.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --events {input.events} \
            --contrasts {input.contrasts} \
            --mats {input.mats} \
            --min-edits {params.min_edits} \
            --background {params.background} \
            --output {output.table}
        """


rule event_consequence:
    input:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        gtf=ANNOTATION_GTF,
        script="workflow/scripts/event_consequence.py",
    output:
        table=op.join(RMATS_DIR, "event_consequence.tsv"),
    threads: 1
    resources:
        runtime=30,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "event_consequence.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --events {input.events} \
            --gtf {input.gtf} \
            --output {output.table}
        """


rule collect_rmats:
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        table=op.join(RMATS_DIR, "rmats_summary.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "collect_rmats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/collect_rmats.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


rule rmats_calibration:
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        table=op.join(RMATS_DIR, "rmats_calibration.tsv"),
    params:
        fdr=" ".join(str(v) for v in CALIBRATION["fdr"]),
        min_delta_psi=" ".join(str(v) for v in CALIBRATION["min_delta_psi"]),
        min_reads=" ".join(str(v) for v in CALIBRATION["min_reads_per_replicate"]),
        psi_floor=" ".join(str(v) for v in CALIBRATION["psi_floor"]),
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=1440,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_calibration.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/rmats_calibration.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


def cryptic_enabled():
    return as_bool(CRYPTIC["enabled"], "splicing.rmats.cryptic.enabled")


rule cryptic_acceptor_sites:
    input:
        mats=expand(
            op.join(RMATS_DIR, CRYPTIC_READ_SET, "{contrast}", "A3SS.MATS.JC.txt"),
            contrast=sorted(RMATS_CONTRASTS),
        ),
        stats=EVENT_STATS,
    output:
        sites=op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
        bed=op.join(CRYPTIC_SET, "acceptor_windows.bed"),
        funnel=op.join(CRYPTIC_SET, "acceptor_funnel.tsv"),
    params:
        fdr=lambda w: stringency_value(w, "fdr"),
        min_delta_psi=lambda w: stringency_value(w, "min_delta_psi"),
        min_reads=lambda w: stringency_value(w, "min_reads_per_replicate"),
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
        upstream=CRYPTIC["upstream_nt"],
        downstream=CRYPTIC["downstream_nt"],
        background=CRYPTIC["background_per_contrast"],
        seed=CRYPTIC["seed"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_sites_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/cryptic_acceptors.py \
            --mats {input.mats} \
            --event-stats {input.stats} \
            --sites {output.sites} \
            --bed {output.bed} \
            --funnel {output.funnel} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift} \
            --upstream {params.upstream} \
            --downstream {params.downstream} \
            --background-per-contrast {params.background} \
            --seed {params.seed}
        """


rule cryptic_acceptor_sequences:
    input:
        bed=op.join(CRYPTIC_SET, "acceptor_windows.bed"),
        sites=op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
        fasta=GENOME_FASTA,
    output:
        fasta=temp(op.join(CRYPTIC_SET, "acceptor_windows.fa")),
        windows=op.join(CRYPTIC_SET, "acceptor_windows.tsv"),
    params:
        upstream=CRYPTIC["upstream_nt"],
        downstream=CRYPTIC["downstream_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_sequences_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        bedtools getfasta -s -nameOnly \
            -fi {input.fasta} -bed {input.bed} -fo {output.fasta}
        python workflow/scripts/acceptor_windows.py \
            --sites {input.sites} \
            --fasta {output.fasta} \
            --output {output.windows} \
            --upstream {params.upstream} \
            --downstream {params.downstream}
        """


rule acceptor_direction:
    input:
        a3ss=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "A3SS.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
        ),
        stats=EVENT_STATS,
        gtf=ANNOTATION_GTF,
    output:
        events=op.join(CRYPTIC_SET, "acceptor_direction_events.tsv"),
        summary=op.join(CRYPTIC_SET, "acceptor_direction_summary.tsv"),
    params:
        fdr=lambda w: stringency_value(w, "fdr"),
        min_delta_psi=lambda w: stringency_value(w, "min_delta_psi"),
        min_reads=lambda w: stringency_value(w, "min_reads_per_replicate"),
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "acceptor_direction_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_direction.py \
            --mats {input.a3ss} \
            --gtf {input.gtf} \
            --events-output {output.events} \
            --summary-output {output.summary} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift}
        """


rule rmats_manifest:
    input:
        samples=config["samples"],
        conditions=config["conditions"],
    output:
        table=op.join(RMATS_DIR, "contrasts.tsv"),
    params:
        contrasts=sorted(RMATS_CONTRASTS),
    run:
        rows = [
            {"contrast": contrast, "role": role, "sample_id": sample}
            for contrast in sorted(RMATS_CONTRASTS)
            for role, members in zip(
                ("test", "control"), contrast_groups(contrast)
            )
            for sample in members
        ]
        pd.DataFrame(rows).to_csv(output.table, sep="\t", index=False)
