"""Genome, annotation, STAR index and the derived interval files.

The two download rules are the only things in the workflow that leave the ETH
network. They set the proxy themselves rather than trusting that `eth_proxy` was
loaded in the shell that ran make, because a submitted job inherits that shell's
environment through --export=ALL and would otherwise fail on a compute node with
no route out.

The GENCODE release named in config/references/<reference_id>.yaml pins what
counts as annotated, so changing it invalidates every downstream call.
"""



rule download_genome:
    output:
        fasta=GENOME_FASTA,
    params:
        url=REFERENCE["genome_fasta_url"],
        proxy=config["proxy"]["url"],
        no_proxy=config["proxy"]["no_proxy"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "download_genome.log"),
    shell:
        """
        exec > {log} 2>&1
        export http_proxy="${{http_proxy:-{params.proxy}}}"
        export https_proxy="${{https_proxy:-$http_proxy}}"
        export no_proxy="${{no_proxy:-{params.no_proxy}}}"
        curl --fail --location --silent --show-error {params.url} \
            | gzip --decompress > {output.fasta}
        """


rule download_annotation:
    output:
        gtf=ANNOTATION_GTF,
    params:
        url=REFERENCE["annotation_gtf_url"],
        proxy=config["proxy"]["url"],
        no_proxy=config["proxy"]["no_proxy"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "download_annotation.log"),
    shell:
        """
        exec > {log} 2>&1
        export http_proxy="${{http_proxy:-{params.proxy}}}"
        export https_proxy="${{https_proxy:-$http_proxy}}"
        export no_proxy="${{no_proxy:-{params.no_proxy}}}"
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


rule refflat:
    """Annotation in refFlat, the only transcript format Picard reads.

    gtfToGenePred writes genePredExt, whose columns are the refFlat ones in a
    different order with the gene symbol last, so the awk reorders rather than
    computes. Transcripts on a gene with no exon are dropped instead of failing
    the conversion.
    """
    input:
        gtf=ANNOTATION_GTF,
    output:
        refflat=op.join(REFERENCE_DIR, "annotation.refFlat"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/picard.yaml"
    log:
        op.join(LOGS, "reference", "refflat.log"),
    shell:
        """
        exec > {log} 2>&1
        gtfToGenePred -genePredExt -geneNameAsName2 -ignoreGroupsWithoutExons \
            {input.gtf} /dev/stdout \
            | awk 'BEGIN {{ OFS = "\\t" }} \
                   {{ print $12, $1, $2, $3, $4, $5, $6, $7, $8, $9, $10 }}' \
            > {output.refflat}
        """


rule rrna_intervals:
    """Ribosomal gene intervals, for Picard's PCT_RIBOSOMAL_BASES."""
    input:
        gtf=ANNOTATION_GTF,
        sizes=op.join(REFERENCE_DIR, "chrom.sizes"),
    output:
        intervals=op.join(REFERENCE_DIR, "rrna.interval_list"),
    threads: 1
    resources:
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "rrna_intervals.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/build_rrna_intervals.py \
            --gtf {input.gtf} \
            --chrom-sizes {input.sizes} \
            --output {output.intervals}
        """


rule gene_symbols:
    """gene_id to gene_name, off the GTF gene rows.

    The counts are Ensembl ids and every gene list that arrives from elsewhere
    is symbols, so the join needs this once rather than a 1.6 GB parse inside
    each report.
    """
    input:
        gtf=ANNOTATION_GTF,
    output:
        symbols=op.join(REFERENCE_DIR, "gene_symbols.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reference", "gene_symbols.log"),
    shell:
        """
        exec > {log} 2>&1
        printf 'gene_id\tgene_name\n' > {output.symbols}
        awk -F'\t' '$3 == "gene" {{
            id = $9; sub(/.*gene_id "/, "", id); sub(/".*/, "", id)
            name = $9; sub(/.*gene_name "/, "", name); sub(/".*/, "", name)
            if (name != $9) print id "\t" name
        }}' {input.gtf} >> {output.symbols}
        wc -l < {output.symbols}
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
        STAR_INDEX_PASS1_DONE,
    params:
        directory=STAR_INDEX_PASS1,
        overhang=config["star"]["sjdb_overhang"],
        extra=config["star"]["index_extra"],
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
        mkdir -p {params.directory}
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {params.directory} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.overhang} \
            {params.extra} \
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
        always_plot=" ".join(config["coverage"]["always_plot"]),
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
            --always-plot {params.always_plot} \
            --flank {params.flank}
        """


rule reference_all:
    input:
        STAR_INDEX_PASS1_DONE,
        op.join(REFERENCE_DIR, "chrom.sizes"),
        op.join(REFERENCE_DIR, "annotation.bed12"),
        op.join(REFERENCE_DIR, "literature_genes.bed"),
        op.join(REFERENCE_DIR, "gene_symbols.tsv"),
