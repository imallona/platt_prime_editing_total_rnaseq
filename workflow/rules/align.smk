rule star_pass1:
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS1_DONE,
    output:
        sj=results("align", "pass1", "{sample}", "{pool}", "SJ.out.tab"),
        log_final=results("align", "pass1", "{sample}", "{pool}",
                          "Log.final.out"),
    params:
        prefix=op.join(SCRATCH, "align", "pass1", "{sample}", "{pool}") + "/",
        results_dir=results("align", "pass1", "{sample}", "{pool}"),
        extra=config["star"]["extra"],
    threads: 12
    resources:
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
        STAR --genomeDir $(dirname {input.index}) \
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
    input:
        sj=expand_sample_pools(results("align", "pass1", "{sample}",
                                       "{pool}", "SJ.out.tab")),
    output:
        junctions=results("align", "pooled_junctions.tab"),
        summary=results("align", "pooled_junctions.summary.tsv"),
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
    input:
        fasta=GENOME_FASTA,
        gtf=ANNOTATION_GTF,
        junctions=results("align", "pooled_junctions.tab"),
    output:
        STAR_INDEX_PASS2_DONE,
    params:
        directory=STAR_INDEX_PASS2,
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
        mkdir -p {params.directory}
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {params.directory} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbFileChrStartEnd {input.junctions} \
            --sjdbOverhang {params.overhang} \
            {params.extra} \
            --outTmpDir ${{TMPDIR:-$HOME/tmp}}/star_index_pass2_$$
        """


rule star_pass2:
    input:
        unpack(star_input_fastq),
        index=STAR_INDEX_PASS2_DONE,
    output:
        bam=temp(op.join(SCRATCH, "align", "pass2", "{sample}", "{pool}",
                         "Aligned.sortedByCoord.out.bam")),
        sj=results("align", "pass2", "{sample}", "{pool}", "SJ.out.tab"),
        log_final=results("align", "pass2", "{sample}", "{pool}",
                          "Log.final.out"),
        counts=results("align", "pass2", "{sample}", "{pool}",
                       "ReadsPerGene.out.tab"),
    params:
        prefix=op.join(SCRATCH, "align", "pass2", "{sample}", "{pool}") + "/",
        results_dir=results("align", "pass2", "{sample}", "{pool}"),
        extra=config["star"]["extra"],
        sort_ram=60000000000,
        read_group=lambda w: (
            f"ID:{w.sample}.{w.pool} SM:{w.sample} LB:{w.sample} "
            f"PU:{w.pool} PL:ILLUMINA"
        ),
    threads: 12
    resources:
        mem_mb_per_cpu=10000,
        runtime=120,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "align", "pass2_{sample}_{pool}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}"
        STAR --genomeDir $(dirname {input.index}) \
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
    input:
        bams=sample_pool_bams,
    output:
        bam=results("align", "merged", "{sample}.bam"),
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
        bam=results("align", "merged", "{sample}.bam"),
    output:
        bai=results("align", "merged", "{sample}.bam.bai"),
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
