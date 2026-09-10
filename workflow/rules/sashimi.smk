"""Sashimi plots of the rMATS calls, with rmats2sashimiplot.

The companion the rMATS-turbo protocol names for its own output (Wang et al.
2024, procedure 1 step 5). It reads a slice of a MATS table and draws coverage
with junction arcs and read counts, which is the picture a 3 prime splice site
shift needs and a binned coverage track cannot give.

Two groups per figure rather than nine libraries, through --group-info. The per
library spread is a number, not a curve, and the report draws it separately.

Only all_reads is plotted. reads_125nt exists to check that the read length
imbalance is not driving the calls, which is a question about counts.
"""

SASHIMI_DIR = results("splicing", "sashimi")
SASHIMI = RMATS["sashimi"]
SASHIMI_READ_SET = "all_reads"
HUB = config["hub"]


def sashimi_contrast_bams(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    bams = [read_set_bam(s, SASHIMI_READ_SET) for s in test + control]
    return bams + [b + ".bai" for b in bams]


def sashimi_group_info(contrast):
    """`name:first-last` per group, over the combined b1 then b2 order.

    rmats2sashimiplot indexes the two --b lists as one list, from 1.
    """
    test, control = contrast_groups(contrast)
    conditions, controls = RMATS_CONTRASTS[contrast]
    return [
        f"{'_'.join(conditions)}:1-{len(test)}",
        f"{'_'.join(controls)}:{len(test) + 1}-{len(test) + len(control)}",
    ]


rule sashimi_events:
    """The events of one contrast that get a figure.

    Every called event in a literature gene, plus the strongest few of the rest.
    One file per event class, because rmats2sashimiplot takes one class per run.
    """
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


rule sashimi_plots:
    """One class of one contrast, drawn from the merged BAMs.

    The BAMs are tens of GB each and the plot reads a few kilobases, which the
    index turns into a seek rather than a pass over the file.

    rmats2sashimiplot writes pdf and names each file after the event; the count
    is not known until it runs, so the directory is the output. The pdf are
    converted to png here because that is what an html report can embed.
    """
    input:
        events=op.join(SASHIMI_DIR, "{contrast}", "{event}.txt"),
        bams=sashimi_contrast_bams,
    output:
        plots=directory(op.join(SASHIMI_DIR, "{contrast}", "{event}_plots")),
    params:
        b1=lambda w: ",".join(read_set_bam(s, SASHIMI_READ_SET)
                              for s in contrast_groups(w.contrast)[0]),
        b2=lambda w: ",".join(read_set_bam(s, SASHIMI_READ_SET)
                              for s in contrast_groups(w.contrast)[1]),
        groups=lambda w: sashimi_group_info(w.contrast),
        labels=lambda w: ["_".join(part)
                          for part in RMATS_CONTRASTS[w.contrast]],
        exon_scale=SASHIMI["exon_scale"],
        intron_scale=SASHIMI["intron_scale"],
        dpi=SASHIMI["dpi"],
    threads: 2
    resources:
        mem_mb_per_cpu=8000,
        runtime=120,
    conda:
        "../envs/sashimi.yaml"
    log:
        op.join(LOGS, "splicing", "sashimi_plots_{contrast}_{event}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {output.plots}
        # A header and nothing else means nothing was chosen for this class.
        if [ "$(wc -l < {input.events})" -le 1 ]; then
            echo "no events chosen"
            exit 0
        fi
        printf '%s\n' {params.groups} > {output.plots}/group_info.txt
        rmats2sashimiplot \
            --b1 {params.b1} \
            --b2 {params.b2} \
            --event-type {wildcards.event} \
            -e {input.events} \
            --l1 {params.labels[0]} \
            --l2 {params.labels[1]} \
            --exon_s {params.exon_scale} \
            --intron_s {params.intron_scale} \
            --group-info {output.plots}/group_info.txt \
            -o {output.plots}
        for pdf in {output.plots}/Sashimi_plot/*.pdf; do
            [ -e "$pdf" ] || continue
            pdftoppm -png -r {params.dpi} -singlefile "$pdf" "${{pdf%.pdf}}"
        done
        ls {output.plots}/Sashimi_plot/*.png | wc -l
        """


def sashimi_track_bams():
    """Every BAM a contrast draws on, once, on the read set the rasters use."""
    samples = []
    for contrast in sorted(RMATS_CONTRASTS):
        test, control = contrast_groups(contrast)
        samples.extend(test + control)
    bams = sorted({read_set_bam(s, SASHIMI_READ_SET) for s in samples})
    return bams + [b + ".bai" for b in bams]


def sashimi_track_controls():
    """`contrast=condition,condition` per contrast, its control conditions as rMATS pooled them."""
    return [f"{contrast}={','.join(RMATS_CONTRASTS[contrast][1])}"
            for contrast in sorted(RMATS_CONTRASTS)]


rule sashimi_tracks:
    """Coverage and junction reads under every chosen event, per library.

    Read from the same BAMs as the rasters, through the reader inside
    rmats2sashimiplot, so the assembled figures draw their own sashimi panels
    from three tables and the numbers match the rasters.
    """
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


rule sashimi_ucsc_links:
    """A UCSC browser link per drawn event, over the coverage hub.

    The hub carries stranded coverage and no splicing model, so the link is the
    read pileup beside the sashimi figure rather than a second copy of it.
    """
    input:
        events=expand(op.join(SASHIMI_DIR, "{contrast}", "{event}.txt"),
                      contrast=sorted(RMATS_CONTRASTS), event=RMATS_EVENTS),
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        samples=config["samples"],
    output:
        links=op.join(SASHIMI_DIR, "ucsc_links.tsv"),
    params:
        sashimi_dir=SASHIMI_DIR,
        hub_url=HUB["ucsc_url"],
        db=REFERENCE["ucsc_db"],
        flank=HUB["link_flank"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "sashimi_ucsc_links.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/ucsc_links.py \
            --sashimi-dir {params.sashimi_dir} \
            --manifest {input.manifest} \
            --samples {input.samples} \
            --hub-url "{params.hub_url}" \
            --db {params.db} \
            --flank {params.flank} \
            --output {output.links}
        """


rule sashimi_report:
    """The figures, the events behind them, and the competing acceptor usage."""
    input:
        plots=expand(op.join(SASHIMI_DIR, "{contrast}", "{event}_plots"),
                     contrast=sorted(RMATS_CONTRASTS), event=RMATS_EVENTS),
        chosen=expand(op.join(SASHIMI_DIR, "{contrast}", "chosen.tsv"),
                      contrast=sorted(RMATS_CONTRASTS)),
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        competing=results("qc", "competing_acceptors.tsv"),
        windows=results("qc", "event_windows.tsv"),
        links=op.join(SASHIMI_DIR, "ucsc_links.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmd="workflow/report/splicing_sashimi.Rmd",
    output:
        html=results("reports", "splicing_sashimi.html"),
    params:
        sashimi_dir=SASHIMI_DIR,
        read_set=SASHIMI_READ_SET,
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        commit=report_version("workflow/report/splicing_sashimi.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "sashimi_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                sashimi_dir = '{params.sashimi_dir}',
                manifest = '{input.manifest}',
                competing = '{input.competing}',
                windows = '{input.windows}',
                links = '{input.links}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                commit = '{params.commit}'))"
        """


rule sashimi_all:
    input:
        results("reports", "splicing_sashimi.html"),
