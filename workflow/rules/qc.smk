"""Alignment and junction QC, and the reports that read it.

Answers four questions before any differential test: did the libraries align
comparably, how much of each one is residual rRNA rather than usable depth, does
the pool read length difference show up in junction discovery, and is the SF3B1
signature visible in the priority variants.
"""



rule collect_star_stats:
    input:
        pass1=expand_sample_pools(op.join(RESULTS, "align", "pass1",
                                          "{sample}", "{pool}", "Log.final.out")),
        pass2=expand_sample_pools(op.join(RESULTS, "align", "pass2",
                                          "{sample}", "{pool}", "Log.final.out")),
    output:
        long=op.join(RESULTS, "qc", "star_metrics.long.tsv"),
        wide=op.join(RESULTS, "qc", "star_metrics.wide.tsv"),
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "qc", "collect_star_stats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/parse_star_logs.py \
            --logs {input.pass1} {input.pass2} \
            --long {output.long} \
            --wide {output.wide}
        """


rule collect_junction_stats:
    """Junction summaries and the alternative acceptor candidates."""
    input:
        sj=expand_sample_pools(op.join(RESULTS, "align", "pass2", "{sample}",
                                       "{pool}", "SJ.out.tab")),
        gtf=ANNOTATION_GTF,
    output:
        summary=op.join(RESULTS, "qc", "junction_summary.tsv"),
        summary_library=op.join(RESULTS, "qc", "junction_summary.library.tsv"),
        candidates=op.join(RESULTS, "qc", "cryptic_acceptor_candidates.tsv"),
        competing=op.join(RESULTS, "qc", "competing_acceptors.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "qc", "collect_junction_stats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/junction_stats.py \
            --sj {input.sj} \
            --gtf {input.gtf} \
            --summary {output.summary} \
            --summary-library {output.summary_library} \
            --candidates {output.candidates} \
            --competing {output.competing} \
            --min-reads 3 \
            --shift-min 5 \
            --shift-max 50
        """


rule allele_fraction:
    """Reference and edited allele counts at every edit site, in every library.

    The editing efficiency in the metadata is a gDNA measurement made by the
    lab. This is the RNA counterpart, and every library is counted at every
    site so a sample swap shows up as an alternative allele where there should
    be none.
    """
    input:
        bams=expand_samples(op.join(RESULTS, "align", "merged", "{sample}.bam")),
        bais=expand_samples(op.join(RESULTS, "align", "merged",
                                    "{sample}.bam.bai")),
        fasta=GENOME_FASTA,
        conditions=config["conditions"],
        samples=config["samples"],
    output:
        table=op.join(RESULTS, "qc", "allele_fraction.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=120,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "qc", "allele_fraction.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/allele_fraction.py \
            --bam {input.bams} \
            --conditions {input.conditions} \
            --samples {input.samples} \
            --fasta {input.fasta} \
            --output {output.table}
        """


rule event_windows:
    """The competing acceptor pairs worth a track figure, and the GTF around them.

    Whole gene coverage cannot resolve a 10 to 30 nt acceptor shift, so the
    sashimi report zooms to these few hundred base windows. Slicing the
    annotation here keeps a 1.6 GB GTF import out of R.
    """
    input:
        competing=op.join(RESULTS, "qc", "competing_acceptors.tsv"),
        samples=config["samples"],
        gtf=ANNOTATION_GTF,
    output:
        windows=op.join(RESULTS, "qc", "event_windows.tsv"),
        gtf=op.join(RESULTS, "qc", "event_loci.gtf"),
    params:
        top=config["coverage"]["max_event_figures"],
        flank=config["coverage"]["event_flank"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "qc", "event_windows.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/event_windows.py \
            --competing {input.competing} \
            --samples {input.samples} \
            --gtf {input.gtf} \
            --windows {output.windows} \
            --gtf-slice {output.gtf} \
            --top {params.top} \
            --flank {params.flank}
        """


rule infer_strandedness:
    """Measure library strandedness rather than trusting the kit description.

    A wrong strandedness call silently inverts every stranded track and every 3
    prime end assignment, and it is invisible unless it is measured.
    """
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
        bed=op.join(REFERENCE_DIR, "annotation.bed12"),
    output:
        report=op.join(RESULTS, "qc", "strandedness", "{sample}.txt"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=60,
    conda:
        "../envs/rseqc.yaml"
    log:
        op.join(LOGS, "qc", "strandedness_{sample}.log"),
    shell:
        """
        infer_experiment.py -i {input.bam} -r {input.bed} -s 400000 \
            > {output.report} 2> {log}
        """


rule fastqc:
    """Read level QC, one report per library per pool.

    Per pool rather than per library, so the read length of each pool is visible
    instead of averaged away.

    The reads are streamed rather than concatenated, and `stdin:NAME` sets the
    report name. FastQC otherwise names a report after its input file, and every
    library's file is called `POOL-1507_R1`, so MultiQC keys them all to one row
    and keeps whichever it parsed last.
    """
    input:
        unpack(star_input_fastq),
    output:
        r1_zip=op.join(RESULTS, "qc", "fastqc", "{sample}",
                       "{sample}_{pool}_R1_fastqc.zip"),
        r2_zip=op.join(RESULTS, "qc", "fastqc", "{sample}",
                       "{sample}_{pool}_R2_fastqc.zip"),
    params:
        directory=op.join(RESULTS, "qc", "fastqc", "{sample}"),
    threads: 2
    resources:
        mem_mb_per_cpu=2000,
        runtime=120,
    conda:
        "../envs/multiqc.yaml"
    log:
        op.join(LOGS, "qc", "fastqc_{sample}_{pool}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}" {params.directory}
        for mate in 1 2; do
            list=$([ "$mate" = 1 ] && echo {input.r1_list} || echo {input.r2_list})
            zcat $(tr ',' ' ' < "$list") \
              | fastqc --threads 1 --outdir {params.directory} \
                  --dir ${{TMPDIR:-$HOME/tmp}} \
                  stdin:{wildcards.sample}_{wildcards.pool}_R$mate
        done
        """


rule rnaseq_metrics:
    """Picard CollectRnaSeqMetrics: residual rRNA and where the bases land.

    These are Ribo-Zero Plus libraries, so residual rRNA varies between them and
    sets how much of the nominal depth is usable. Total RNA also carries
    pre-mRNA, so PCT_INTRONIC is the baseline any intron retention signal has to
    be read against.

    Picard is single threaded, so samtools does the decompression and the
    subsampling and hands it uncompressed records on stdin. See
    rnaseq_metrics_subsample in config.yaml for why sampling is free here.
    """
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
        refflat=op.join(REFERENCE_DIR, "annotation.refFlat"),
        intervals=op.join(REFERENCE_DIR, "rrna.interval_list"),
    output:
        metrics=op.join(RESULTS, "qc", "rnaseq_metrics", "{sample}.RNA_Metrics"),
    params:
        # dUTP libraries put read 2 on the transcription strand. config
        # strandedness is measured by infer_strandedness, not assumed.
        strand={
            "reverse": "SECOND_READ_TRANSCRIPTION_STRAND",
            "forward": "FIRST_READ_TRANSCRIPTION_STRAND",
            "unstranded": "NONE",
        }[config["strandedness"]],
        # Heap, left below the request so the JVM overhead has somewhere to go.
        heap="8g",
        subsample=config["rnaseq_metrics_subsample"],
    # Picard uses one thread whatever it is given, so these are samtools'.
    # Subsampling moves the cost there: samtools still decompresses every record
    # to sample a tenth of them, while Picard only sees the tenth. Four keeps
    # all 24 libraries of the first pass inside a cores_used budget of 128, so
    # they run in one wave rather than two.
    threads: 4
    resources:
        mem_mb_per_cpu=6000,
        runtime=120,
    conda:
        "../envs/picard.yaml"
    log:
        op.join(LOGS, "qc", "rnaseq_metrics_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        sampling=""
        if [ "{params.subsample}" != "1" ]; then
            sampling="-s {params.subsample}"
        fi
        samtools view -@ {threads} -u $sampling {input.bam} \
          | picard -Xmx{params.heap} CollectRnaSeqMetrics \
            --INPUT /dev/stdin \
            --OUTPUT {output.metrics} \
            --REF_FLAT {input.refflat} \
            --RIBOSOMAL_INTERVALS {input.intervals} \
            --STRAND_SPECIFICITY {params.strand} \
            --TMP_DIR "${{TMPDIR:-$HOME/tmp}}"
        """


rule multiqc:
    """One page over FastQC, both STAR passes, RSeQC and Picard.

    MultiQC is given the file list explicitly rather than a directory to walk,
    so a run restricted to the priority libraries reports on those libraries and
    does not silently pick up leftovers from an earlier full run.

    Every STAR log is called Log.final.out. MultiQC strips that as an extension,
    is left with no name, and falls back to the containing directory, which is
    the pool: all libraries and both passes collapse onto two rows. The logs are
    staged here under names carrying the library, the pool and the pass. The
    Picard half of the same problem is in config/multiqc_config.yaml.
    """
    input:
        fastqc=expand_sample_pools(op.join(RESULTS, "qc", "fastqc", "{sample}",
                                           "{sample}_{pool}_R{mate}_fastqc.zip"),
                                   mate=["1", "2"]),
        pass1=expand_sample_pools(op.join(RESULTS, "align", "pass1",
                                          "{sample}", "{pool}", "Log.final.out")),
        pass2=expand_sample_pools(op.join(RESULTS, "align", "pass2",
                                          "{sample}", "{pool}", "Log.final.out")),
        strandedness=expand_samples(op.join(RESULTS, "qc", "strandedness",
                                            "{sample}.txt")),
        rnaseq_metrics=expand_samples(op.join(RESULTS, "qc", "rnaseq_metrics",
                                              "{sample}.RNA_Metrics")),
        multiqc_config=config["multiqc_config"],
    output:
        html=op.join(RESULTS, "reports", "multiqc.html"),
        data=directory(op.join(RESULTS, "reports", "multiqc_data")),
        staging=temp(directory(op.join(RESULTS, "qc", "multiqc_star_logs"))),
    params:
        directory=lambda w, output: op.dirname(output.html),
        file_list=op.join(RESULTS, "qc", "multiqc_file_list.txt"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=60,
    conda:
        "../envs/multiqc.yaml"
    log:
        op.join(LOGS, "qc", "multiqc.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p $(dirname {params.file_list}) {output.staging}
        for star_log in {input.pass1} {input.pass2}; do
            pool=$(basename $(dirname "$star_log"))
            sample=$(basename $(dirname $(dirname "$star_log")))
            pass=$(basename $(dirname $(dirname $(dirname "$star_log"))))
            ln -sf $(readlink -f "$star_log") \
                {output.staging}/"$sample"_"$pool"_"$pass".Log.final.out
        done
        printf '%s\\n' {input.fastqc} {output.staging}/*.Log.final.out \
            {input.strandedness} {input.rnaseq_metrics} > {params.file_list}
        multiqc --force \
            --config {input.multiqc_config} \
            --file-list {params.file_list} \
            --outdir {params.directory} \
            --filename multiqc.html \
            --title "SF3B1 prime editing total RNA-seq"
        """


rule qc_report:
    input:
        star_long=op.join(RESULTS, "qc", "star_metrics.long.tsv"),
        star_wide=op.join(RESULTS, "qc", "star_metrics.wide.tsv"),
        junctions=op.join(RESULTS, "qc", "junction_summary.library.tsv"),
        junctions_pool=op.join(RESULTS, "qc", "junction_summary.tsv"),
        candidates=op.join(RESULTS, "qc", "cryptic_acceptor_candidates.tsv"),
        competing=op.join(RESULTS, "qc", "competing_acceptors.tsv"),
        alleles=op.join(RESULTS, "qc", "allele_fraction.tsv"),
        pooled=op.join(RESULTS, "align", "pooled_junctions.summary.tsv"),
        fastqc=expand_sample_pools(op.join(RESULTS, "qc", "fastqc", "{sample}",
                                           "{sample}_{pool}_R{mate}_fastqc.zip"),
                                   mate=["1", "2"]),
        strandedness=expand_samples(op.join(RESULTS, "qc", "strandedness",
                                            "{sample}.txt")),
        rnaseq_metrics=expand_samples(op.join(RESULTS, "qc", "rnaseq_metrics",
                                              "{sample}.RNA_Metrics")),
        literature=op.join(RESULTS, "coverage", "literature_genes.signal.tsv"),
        literature_table=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        distances="workflow/report/distances.R",
        outliers="workflow/report/outliers.R",
        rmd="workflow/report/alignment_qc.Rmd",
    output:
        html=op.join(RESULTS, "reports", "alignment_qc.html"),
    params:
        strandedness_dir=lambda w, input: op.dirname(input.strandedness[0]),
        rnaseq_metrics_dir=lambda w, input: op.dirname(input.rnaseq_metrics[0]),
        fastqc_dir=lambda w, input: op.dirname(op.dirname(input.fastqc[0])),
        declared_strandedness=config["strandedness"],
        # The report draws every library in samples.tsv, so it has to say which
        # of them no other readout used.
        excluded=",".join(sorted(EXCLUDED)),
        commit=report_version("workflow/report/alignment_qc.Rmd"),
    threads: 1
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "qc", "qc_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                star_long = '{input.star_long}',
                star_wide = '{input.star_wide}',
                junctions = '{input.junctions}',
                junctions_pool = '{input.junctions_pool}',
                candidates = '{input.candidates}',
                competing = '{input.competing}',
                alleles = '{input.alleles}',
                pooled = '{input.pooled}',
                strandedness_dir = '{params.strandedness_dir}',
                rnaseq_metrics_dir = '{params.rnaseq_metrics_dir}',
                fastqc_dir = '{params.fastqc_dir}',
                declared_strandedness = '{params.declared_strandedness}',
                excluded = '{params.excluded}',
                literature_signal = '{input.literature}',
                literature_table = '{input.literature_table}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                commit = '{params.commit}'
            ))"
        """


rule qc_all:
    input:
        op.join(RESULTS, "reports", "alignment_qc.html"),
        op.join(RESULTS, "reports", "multiqc.html"),
