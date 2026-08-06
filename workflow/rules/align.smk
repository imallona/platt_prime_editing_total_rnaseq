"""STAR multi-sample two pass alignment.

Pass one keeps only junction tables. They are pooled and filtered once, a second
index is built containing them, and pass two maps against that. Per-library
`--twopassMode Basic` would give each library an index containing its own novel
junctions, which biases a differential design; see docs/plan.md.
"""


rule star_pass1:
    """First pass. No alignment is written; only the junction table is kept."""
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS1,
    output:
        sj=op.join(RESULTS, "align", "pass1", "{sample}", "SJ.out.tab"),
        log_final=op.join(RESULTS, "align", "pass1", "{sample}", "Log.final.out"),
    params:
        prefix=op.join(RESULTS, "align", "pass1", "{sample}") + "/",
        extra=config["star"]["extra"],
    threads: 12
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "pass1_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        STAR --genomeDir {input.index} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --runThreadN {threads} \
            --outFileNamePrefix {params.prefix} \
            --outSAMtype None \
            --outTmpDir ${{TMPDIR:-/tmp}}/star_pass1_{wildcards.sample}_$$ \
            {params.extra}
        """


rule filter_pass1_junctions:
    """Pool the first pass junctions and pick the ones worth inserting."""
    input:
        sj=expand_samples(op.join(RESULTS, "align", "pass1", "{sample}", "SJ.out.tab")),
    output:
        junctions=op.join(RESULTS, "align", "pooled_junctions.tab"),
        summary=op.join(RESULTS, "align", "pooled_junctions.summary.tsv"),
    params:
        min_reads=config["star"]["pass1_min_unique_reads"],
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
            --min-samples 2
        """


rule star_index_pass2:
    """Second index: the annotation plus the junctions found across the pool."""
    input:
        fasta=GENOME_FASTA,
        gtf=ANNOTATION_GTF,
        junctions=op.join(RESULTS, "align", "pooled_junctions.tab"),
    output:
        directory(STAR_INDEX_PASS2),
    params:
        overhang=config["star"]["sjdb_overhang"],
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
        mkdir -p {output}
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {output} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbFileChrStartEnd {input.junctions} \
            --sjdbOverhang {params.overhang} \
            --outTmpDir ${{TMPDIR:-/tmp}}/star_index_pass2_$$
        """


rule star_pass2:
    """Second pass, against the pooled junction index. This produces the BAMs."""
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS2,
    output:
        bam=op.join(RESULTS, "align", "pass2", "{sample}",
                    "Aligned.sortedByCoord.out.bam"),
        sj=op.join(RESULTS, "align", "pass2", "{sample}", "SJ.out.tab"),
        log_final=op.join(RESULTS, "align", "pass2", "{sample}", "Log.final.out"),
    params:
        prefix=op.join(RESULTS, "align", "pass2", "{sample}") + "/",
        extra=config["star"]["extra"],
    threads: 12
    resources:
        mem_mb_per_cpu=4000,
        runtime=360,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "pass2_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        STAR --genomeDir {input.index} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --runThreadN {threads} \
            --outFileNamePrefix {params.prefix} \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI AS nM NM MD jM jI \
            --quantMode GeneCounts \
            --outTmpDir ${{TMPDIR:-/tmp}}/star_pass2_{wildcards.sample}_$$ \
            {params.extra}
        """


rule index_bam:
    input:
        bam=op.join(RESULTS, "align", "pass2", "{sample}",
                    "Aligned.sortedByCoord.out.bam"),
    output:
        bai=op.join(RESULTS, "align", "pass2", "{sample}",
                    "Aligned.sortedByCoord.out.bam.bai"),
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
        expand_samples(op.join(RESULTS, "align", "pass2", "{sample}",
                               "Aligned.sortedByCoord.out.bam.bai")),
        op.join(RESULTS, "align", "pooled_junctions.summary.tsv"),
