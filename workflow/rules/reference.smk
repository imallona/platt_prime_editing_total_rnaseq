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


rule star_index_pass1:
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


rule literature_gene_intervals:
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
