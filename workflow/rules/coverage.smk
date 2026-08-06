"""Stranded coverage tracks for browser inspection.

One bigwig per strand per library. On a directional library, intronic signal on
the antisense strand is antisense transcription or mispriming, while the same
signal on the sense strand is a retained or cryptic exon; an unstranded track
cannot separate them.

Bin size is one base, because cryptic 3 prime splice sites sit 10 to 30 nt from
the canonical acceptor. deeptools assumes a dUTP library for --filterRNAstrand,
which this kit produces; infer_strandedness measures it rather than assuming.
"""


rule bigwig:
    input:
        bam=op.join(RESULTS, "align", "pass2", "{sample}",
                    "Aligned.sortedByCoord.out.bam"),
        bai=op.join(RESULTS, "align", "pass2", "{sample}",
                    "Aligned.sortedByCoord.out.bam.bai"),
    output:
        bigwig=op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
    params:
        bin_size=config["coverage"]["bin_size"],
        normalize=config["coverage"]["normalize_using"],
        min_mapq=config["coverage"]["min_mapping_quality"],
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/deeptools.yaml"
    log:
        op.join(LOGS, "coverage", "{sample}.{strand}.log"),
    shell:
        """
        exec > {log} 2>&1
        bamCoverage \
            --bam {input.bam} \
            --outFileName {output.bigwig} \
            --outFileFormat bigwig \
            --binSize {params.bin_size} \
            --normalizeUsing {params.normalize} \
            --exactScaling \
            --minMappingQuality {params.min_mapq} \
            --filterRNAstrand {wildcards.strand} \
            --samFlagExclude 1024 \
            --numberOfProcessors {threads}
        """


rule literature_gene_signal:
    """Coverage of every literature misspliced gene in every library.

    This is the cheap check that the positive control set behaves. A gene
    reported as misspliced in SF3B1 mutants that has no coverage at all in any
    library cannot be evaluated, and that has to be visible before any splicing
    call is trusted.
    """
    input:
        bigwigs=expand_samples(
            op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
            strand=["forward", "reverse"],
        ),
        bed=op.join(REFERENCE_DIR, "literature_genes.bed"),
    output:
        matrix=op.join(RESULTS, "coverage", "literature_genes.matrix.npz"),
        table=op.join(RESULTS, "coverage", "literature_genes.signal.tsv"),
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=120,
    conda:
        "../envs/deeptools.yaml"
    log:
        op.join(LOGS, "coverage", "literature_gene_signal.log"),
    shell:
        """
        exec > {log} 2>&1
        multiBigwigSummary BED-file \
            --bwfiles {input.bigwigs} \
            --BED {input.bed} \
            --outFileName {output.matrix} \
            --outRawCounts {output.table} \
            --numberOfProcessors {threads}
        """


rule ucsc_track_hub:
    """Assemble a UCSC track hub over the bigwigs.

    The hub is written with relative bigDataUrl entries. It has to be served
    over http before UCSC can load it, so the hub directory is copied to a web
    accessible location and the URL of hub.txt is what UCSC is given.
    """
    input:
        bigwigs=expand_samples(
            op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
            strand=["forward", "reverse"],
        ),
        samples=config["samples"],
    output:
        hub=op.join(RESULTS, "hub", "hub.txt"),
        genomes=op.join(RESULTS, "hub", "genomes.txt"),
        trackdb=op.join(RESULTS, "hub", REFERENCE["assembly"], "trackDb.txt"),
    params:
        directory=op.join(RESULTS, "hub"),
        assembly=REFERENCE["assembly"],
        bigwig_dir=op.join(RESULTS, "coverage"),
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "coverage", "ucsc_track_hub.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/build_track_hub.py \
            --samples {input.samples} \
            --bigwig-dir {params.bigwig_dir} \
            --hub-dir {params.directory} \
            --assembly {params.assembly} \
            --hub-name sf3b1_prime_editing \
            --email {config[contact_email]}
        """


rule coverage_all:
    input:
        expand_samples(op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
                       strand=["forward", "reverse"]),
        op.join(RESULTS, "coverage", "literature_genes.signal.tsv"),
        op.join(RESULTS, "hub", "hub.txt"),
