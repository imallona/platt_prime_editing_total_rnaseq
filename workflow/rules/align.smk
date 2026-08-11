"""STAR multi-sample two pass alignment, one run per library per pool.

Pass one keeps only junction tables. They are pooled and filtered once, a second
index is built containing them, and pass two maps against that. Per-library
`--twopassMode Basic` would give each library an index containing its own novel
junctions, which biases a differential design; see docs/plan.md.

Each sequencing pool of a library is aligned on its own, because the two pools
differ in read length. The BAMs are merged afterwards with a read group per
pool, so the read length effect stays measurable and no read is discarded.
"""


rule star_pass1:
    """First pass. Only the junction table and the mapping stats are kept.

    STAR writes every file under one prefix, so the prefix is on scratch and the
    two kept files are moved to results.
    """
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS1,
    output:
        sj=op.join(RESULTS, "align", "pass1", "{sample}", "{pool}", "SJ.out.tab"),
        log_final=op.join(RESULTS, "align", "pass1", "{sample}", "{pool}",
                          "Log.final.out"),
    params:
        prefix=op.join(SCRATCH, "align", "pass1", "{sample}", "{pool}") + "/",
        results_dir=op.join(RESULTS, "align", "pass1", "{sample}", "{pool}"),
        extra=config["star"]["extra"],
    threads: 12
    resources:
        # 96 GB in total. No BAM is sorted here, so the peak is the index at
        # about 29 GB plus the aligner buffers.
        mem_mb_per_cpu=8000,
        runtime=120,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "pass1_{sample}_{pool}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}"
        STAR --genomeDir {input.index} \
            --readFilesIn "$(cat {input.r1_list})" "$(cat {input.r2_list})" \
            --readFilesCommand zcat \
            --runThreadN {threads} \
            --outFileNamePrefix {params.prefix} \
            --outSAMtype None \
            --outTmpDir ${{TMPDIR:-$HOME/tmp}}/star_p1_{wildcards.sample}_{wildcards.pool}_$$ \
            {params.extra}
        mkdir -p {params.results_dir}
        mv {params.prefix}SJ.out.tab {params.prefix}Log.final.out {params.results_dir}/
        """


rule filter_pass1_junctions:
    """Pool the first pass junctions and pick the ones worth inserting."""
    input:
        sj=expand_sample_pools(op.join(RESULTS, "align", "pass1", "{sample}",
                                       "{pool}", "SJ.out.tab")),
    output:
        junctions=op.join(RESULTS, "align", "pooled_junctions.tab"),
        summary=op.join(RESULTS, "align", "pooled_junctions.summary.tsv"),
    params:
        min_reads=config["star"]["pass1_min_unique_reads"],
        min_samples=config["star"]["pass1_min_samples"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "align", "filter_pass1_junctions.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/filter_junctions.py \
            --sj {input.sj} \
            --output {output.junctions} \
            --summary {output.summary} \
            --min-unique-reads {params.min_reads} \
            --min-samples {params.min_samples}
        """


rule star_index_pass2:
    """Annotation plus the junctions found across the pool."""
    input:
        fasta=GENOME_FASTA,
        gtf=ANNOTATION_GTF,
        junctions=op.join(RESULTS, "align", "pooled_junctions.tab"),
    output:
        directory(STAR_INDEX_PASS2),
    params:
        overhang=config["star"]["sjdb_overhang"],
        extra=config["star"]["index_extra"],
    threads: 16
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "star_index_pass2.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}"
        mkdir -p {output}
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {output} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbFileChrStartEnd {input.junctions} \
            --sjdbOverhang {params.overhang} \
            {params.extra} \
            --outTmpDir ${{TMPDIR:-$HOME/tmp}}/star_index_pass2_$$
        """


rule star_pass2:
    """Second pass, against the pooled junction index.

    The read group carries the pool, so per-pool statistics survive the merge.

    `--outSAMunmapped Within` keeps the unmapped reads, so the BAM holds every
    read its fastq held and the fastq are not archived.

    STAR writes every file under one prefix, so the prefix is on scratch, where
    the BAM belongs, and the small files are moved to results.
    """
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS2,
    output:
        # Only merge_bam reads this, so it goes once the merge is done. Keeping
        # both would double the BAM footprint for no downstream use.
        bam=temp(op.join(SCRATCH, "align", "pass2", "{sample}", "{pool}",
                         "Aligned.sortedByCoord.out.bam")),
        sj=op.join(RESULTS, "align", "pass2", "{sample}", "{pool}", "SJ.out.tab"),
        log_final=op.join(RESULTS, "align", "pass2", "{sample}", "{pool}",
                          "Log.final.out"),
        counts=op.join(RESULTS, "align", "pass2", "{sample}", "{pool}",
                       "ReadsPerGene.out.tab"),
    params:
        prefix=op.join(SCRATCH, "align", "pass2", "{sample}", "{pool}") + "/",
        results_dir=op.join(RESULTS, "align", "pass2", "{sample}", "{pool}"),
        extra=config["star"]["extra"],
        # Bytes, 60 GB. STAR's default of 0 derives the buffer from the index
        # size; an explicit value keeps most of the sort off node local scratch.
        sort_ram=60000000000,
        read_group=lambda w: (
            f"ID:{w.sample}.{w.pool} SM:{w.sample} LB:{w.sample} "
            f"PU:{w.pool} PL:ILLUMINA"
        ),
    threads: 12
    resources:
        # 120 GB in total, against a peak of about 29 GB of index plus sort_ram.
        # The ceiling is the node, not the job: most of Euler has 249200 MB, so
        # a request past that only fits the few 380 GB nodes and queues for them.
        # How many run at once is set by the cores_used budget, not by threads.
        mem_mb_per_cpu=10000,
        # Minutes. Measured at 17 to 22 on 95 to 116 M cluster libraries, and
        # the deepest library is 1.4x that. Kept under 240 because Euler routes
        # by requested time and normal.4h has more nodes than normal.24h.
        runtime=120,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "pass2_{sample}_{pool}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}"
        STAR --genomeDir {input.index} \
            --readFilesIn "$(cat {input.r1_list})" "$(cat {input.r2_list})" \
            --readFilesCommand zcat \
            --runThreadN {threads} \
            --outFileNamePrefix {params.prefix} \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI AS nM NM MD jM jI \
            --outSAMunmapped Within \
            --outSAMattrRGline {params.read_group} \
            --quantMode GeneCounts \
            --limitBAMsortRAM {params.sort_ram} \
            --outTmpDir ${{TMPDIR:-$HOME/tmp}}/star_p2_{wildcards.sample}_{wildcards.pool}_$$ \
            {params.extra}
        mkdir -p {params.results_dir}
        mv {params.prefix}SJ.out.tab {params.prefix}Log.final.out \
            {params.prefix}ReadsPerGene.out.tab {params.results_dir}/
        """


rule merge_bam:
    """One BAM per library, from its per-pool BAMs.

    A single-pool library also goes through samtools merge, so every library is
    produced the same way.
    """
    input:
        bams=sample_pool_bams,
    output:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=120,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "align", "merge_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools merge -@ {threads} -f -o {output.bam} {input.bams}
        """


rule index_bam:
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
    output:
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "align", "index_{sample}.log"),
    shell:
        "samtools index -@ {threads} {input.bam} > {log} 2>&1"


rule align_all:
    input:
        expand_samples(op.join(RESULTS, "align", "merged", "{sample}.bam.bai")),
        op.join(RESULTS, "align", "pooled_junctions.summary.tsv"),
