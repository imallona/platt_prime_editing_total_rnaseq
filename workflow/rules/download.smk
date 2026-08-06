"""openBIS retrieval: resolve datasets, download, concatenate per library.

Every rule here talks to the network, so all are local rules and run on the
login node.
"""

localrules:
    resolve_datasets,
    download_dataset,
    merge_fastq,


checkpoint resolve_datasets:
    """Ask openBIS which datasets belong to each library.

    This is a checkpoint because the number of datasets per library is not known
    until openBIS answers: eight libraries were topped up in a second pool and
    have two datasets, the rest have one.
    """
    input:
        samples=config["samples"],
    output:
        table=config["datasets"],
    threads: 1
    log:
        op.join(LOGS, "download", "resolve_datasets.log"),
    conda:
        "../envs/openbis.yaml"
    shell:
        """
        python workflow/scripts/openbis_resolve_datasets.py \
            --samples {input.samples} \
            --output {output.table} \
            --url {config[openbis][url]} \
            --dataset-type {config[openbis][dataset_type]} \
            --suffix {config[openbis][file_suffix]} \
            > {log} 2>&1
        """


rule download_dataset:
    """Fetch one openBIS dataset and record what arrived.

    The manifest carries the size and CRC32 openBIS holds for each file, so a
    truncated transfer is caught here rather than surfacing as a short library
    after alignment.
    """
    output:
        manifest=op.join(RESOURCES, "openbis", "{permid}", "manifest.tsv"),
    params:
        destination=op.join(RESOURCES, "openbis", "{permid}"),
    threads: 1
    log:
        op.join(LOGS, "download", "{permid}.log"),
    conda:
        "../envs/openbis.yaml"
    retries: 2
    shell:
        """
        python workflow/scripts/openbis_download.py \
            --permid {wildcards.permid} \
            --destination {params.destination} \
            --manifest {output.manifest} \
            --url {config[openbis][url]} \
            --suffix {config[openbis][file_suffix]} \
            --retries {config[openbis][download_retries]} \
            > {log} 2>&1
        """


rule merge_fastq:
    """Concatenate every fastq a library has into one file per mate.

    Two things get merged here. A library sequenced across the four AVITI runs
    of one pool has several files in a single dataset, and a topped up library
    has files in two datasets. Concatenating gzip members is valid gzip, so no
    recompression is needed.

    Mate order must match between R1 and R2 or every pair is scrambled, so both
    outputs are produced by one job from one sorted file list rather than by two
    independent jobs.
    """
    input:
        manifests=sample_manifests,
    output:
        r1=op.join(RESOURCES, "fastq", "{sample}_R1.fastq.gz"),
        r2=op.join(RESOURCES, "fastq", "{sample}_R2.fastq.gz"),
        table=op.join(RESOURCES, "fastq", "{sample}.merged_from.tsv"),
    threads: 1
    log:
        op.join(LOGS, "download", "merge_{sample}.log"),
    conda:
        "../envs/openbis.yaml"
    shell:
        """
        python workflow/scripts/merge_fastq.py \
            --manifests {input.manifests} \
            --r1 {output.r1} \
            --r2 {output.r2} \
            --table {output.table} \
            > {log} 2>&1
        """


rule download_all:
    input:
        expand_samples(op.join(RESOURCES, "fastq", "{sample}_R1.fastq.gz")),
        expand_samples(op.join(RESOURCES, "fastq", "{sample}_R2.fastq.gz")),
