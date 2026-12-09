SASHIMI_DIR = results("splicing", "sashimi")
SASHIMI = RMATS["sashimi"]
SASHIMI_READ_SET = "all_reads"


rule sashimi_events:
    input:
        events=expand(
            op.join(RMATS_DIR, SASHIMI_READ_SET, "{{contrast}}",
                    "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS),
        stats=EVENT_STATS,
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
    output:
        events=expand(op.join(SASHIMI_DIR, "{{contrast}}", "{event}.txt"),
                      event=RMATS_EVENTS),
        chosen=op.join(SASHIMI_DIR, "{contrast}", "chosen.tsv"),
    params:
        outdir=op.join(SASHIMI_DIR, "{contrast}"),
        top=SASHIMI["top_events"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "sashimi_events_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/select_sashimi_events.py \
            --mats {input.events} \
            --literature {input.literature} \
            --event-stats {input.stats} \
            --outdir {params.outdir} \
            --top {params.top} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


def sashimi_track_bams():
    samples = []
    for contrast in sorted(RMATS_CONTRASTS):
        test, control = contrast_groups(contrast)
        samples.extend(test + control)
    bams = sorted({read_set_bam(s, SASHIMI_READ_SET) for s in samples})
    return bams + [b + ".bai" for b in bams]


def sashimi_track_controls():
    return [f"{contrast}={','.join(RMATS_CONTRASTS[contrast][1])}"
            for contrast in sorted(RMATS_CONTRASTS)]


rule sashimi_tracks:
    input:
        events=expand(op.join(SASHIMI_DIR, "{contrast}", "{event}.txt"),
                      contrast=sorted(RMATS_CONTRASTS), event=RMATS_EVENTS),
        bams=sashimi_track_bams(),
        samples=config["samples"],
        script="workflow/scripts/sashimi_tracks.py",
    output:
        events=op.join(SASHIMI_DIR, "tracks", "events.tsv"),
        coverage=op.join(SASHIMI_DIR, "tracks", "coverage.tsv"),
        junctions=op.join(SASHIMI_DIR, "tracks", "junctions.tsv"),
    params:
        bins=SASHIMI["track_bins"],
        controls=sashimi_track_controls(),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=120,
    conda:
        "../envs/sashimi.yaml"
    log:
        op.join(LOGS, "splicing", "sashimi_tracks.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sashimi_tracks.py \
            --events {input.events} \
            --samples {input.samples} \
            --bams {input.bams} \
            --bins {params.bins} \
            --controls {params.controls} \
            --events-output {output.events} \
            --coverage-output {output.coverage} \
            --junctions-output {output.junctions}
        """
