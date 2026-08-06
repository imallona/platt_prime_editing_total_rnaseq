"""Genome, annotation, STAR index and the derived interval files.

The GENCODE release named in config/references/<reference_id>.yaml pins what
counts as annotated, so changing it invalidates every downstream call.
"""

localrules:
    download_genome,
    download_annotation,
    chrom_sizes,
    literature_gene_intervals,
    annotation_bed12,


rule download_genome:
    output:
        fasta=GENOME_FASTA,
    params:
        url=REFERENCE["genome_fasta_url"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "download_genome.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --silent --show-error {params.url} \
            | gzip --decompress > {output.fasta}
        """


rule download_annotation:
    output:
        gtf=ANNOTATION_GTF,
    params:
        url=REFERENCE["annotation_gtf_url"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "download_annotation.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --silent --show-error {params.url} \
            | gzip --decompress > {output.gtf}
        """


rule chrom_sizes:
    """Chromosome sizes, needed by the bigwig writer and the UCSC track hub."""
    input:
        fasta=GENOME_FASTA,
    output:
        sizes=op.join(REFERENCE_DIR, "chrom.sizes"),
    threads: 1
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "reference", "chrom_sizes.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools faidx {input.fasta}
        cut -f1,2 {input.fasta}.fai > {output.sizes}
        """


rule star_index_pass1:
    """First pass index, built from the annotation alone.

    sjdbOverhang is the longest read minus one. The topped up pool ran 150 bp,
    so 149 even though most libraries are 125 bp; a larger value than a given
    read needs costs index size, a smaller one costs junction sensitivity.
    """
    input:
        fasta=GENOME_FASTA,
        gtf=ANNOTATION_GTF,
    output:
        directory(STAR_INDEX_PASS1),
    params:
        overhang=config["star"]["sjdb_overhang"],
    threads: 16
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "reference", "star_index_pass1.log"),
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
            --sjdbOverhang {params.overhang} \
            --outTmpDir ${{TMPDIR:-$HOME/tmp}}/star_index_pass1_$$
        """


rule annotation_bed12:
    """BED12 of the annotation, for the RSeQC strandedness check."""
    input:
        gtf=ANNOTATION_GTF,
    output:
        bed=op.join(REFERENCE_DIR, "annotation.bed12"),
    threads: 1
    conda:
        "../envs/rseqc.yaml"
    log:
        op.join(LOGS, "reference", "annotation_bed12.log"),
    shell:
        """
        exec > {log} 2>&1
        gtfToGenePred -genePredExt -ignoreGroupsWithoutExons {input.gtf} /dev/stdout \
            | genePredToBed /dev/stdin {output.bed}
        """


rule literature_gene_intervals:
    """Resolve the literature misspliced gene list against this annotation.

    The list is the positive control set. Symbols in it predate some GENCODE
    renames and a few are transcription slips, so the resolver keeps an explicit
    alias table and writes anything it cannot resolve to its own file rather
    than dropping it.
    """
    input:
        gene_list="config/sf3b1_literature_misspliced_genes.csv",
        gtf=ANNOTATION_GTF,
    output:
        bed=op.join(REFERENCE_DIR, "literature_genes.bed"),
        table=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        unresolved=op.join(REFERENCE_DIR, "literature_genes.unresolved.tsv"),
    params:
        flank=2000,
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "literature_gene_intervals.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/resolve_gene_list.py \
            --gene-list {input.gene_list} \
            --gtf {input.gtf} \
            --bed {output.bed} \
            --table {output.table} \
            --unresolved {output.unresolved} \
            --flank {params.flank}
        """


rule reference_all:
    input:
        STAR_INDEX_PASS1,
        op.join(REFERENCE_DIR, "chrom.sizes"),
        op.join(REFERENCE_DIR, "annotation.bed12"),
        op.join(REFERENCE_DIR, "literature_genes.bed"),
