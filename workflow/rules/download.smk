"""openBIS retrieval: resolve datasets, download, concatenate per pool.

Network rules, so all local and run on the login node.
"""

localrules:
    resolve_datasets,


checkpoint resolve_datasets:
    """Ask openBIS which datasets belong to each library.

    config/datasets.tsv is committed, so this normally does not run at all. The
    input is ancient() because a fresh clone gives every file the same checkout
    timestamp, and without it Snakemake may decide the table is out of date and
    re-query openBIS, which needs a session that a compute run has no reason to
    hold. Delete the table to force a real refresh.
    """
    input:
        samples=ancient(config["samples"]),
    output:
        table=config["datasets"],
    params:
        url=config["openbis"]["url"],
        dataset_type=config["openbis"]["dataset_type"],
        suffix=config["openbis"]["file_suffix"],
    threads: 1
    conda:
        "../envs/openbis.yaml"
    log:
        op.join(LOGS, "download", "resolve_datasets.log"),
    shell:
        """
        python workflow/scripts/openbis_resolve_datasets.py \
            --samples {input.samples} \
            --output {output.table} \
            --url {params.url} \
            --dataset-type {params.dataset_type} \
            --suffix {params.suffix} \
            > {log} 2>&1
        """


rule download_dataset:
    """Fetch one dataset, on a compute node.

    Submitted rather than local. openBIS is inside the ETH network and Euler
    does not block outgoing connections to ETH hosts, the session token under
    ~/.pybis is on shared home, and the destination is on shared scratch, so a
    compute node has everything it needs. Running these on the login node put
    real load on a machine shared with ten other people.

    The manifest carries the sizes openBIS holds, so a truncated transfer is
    caught here rather than as a short library after alignment.
    """
    output:
        manifest=op.join(RESOURCES, "openbis", "{permid}", "manifest.tsv"),
    params:
        destination=lambda w, output: op.dirname(output.manifest),
        url=config["openbis"]["url"],
        suffix=config["openbis"]["file_suffix"],
        retries=config["openbis"]["download_retries"],
    threads: 1
    resources:
        # Concurrent openBIS transfers, capped by --resources openbis_slots=N.
        # A resource is enforced by the scheduler; --local-cores was not, and a
        # run started dozens at once.
        openbis_slots=1,
        mem_mb_per_cpu=2000,
        # Datasets are not the same size: most are about 1.6 GB but the POOL-1532
        # top up ones reach 5.5 GB, and a flat 30 minutes killed three of those.
        # Growing the limit with the attempt lets Snakemake retry a timeout with
        # more room rather than failing, and keeps the first attempt short
        # enough to backfill into gaps on a full partition.
        runtime=lambda wildcards, attempt: 45 * attempt,
    conda:
        "../envs/openbis.yaml"
    log:
        op.join(LOGS, "download", "{permid}.log"),
    retries: 2
    shell:
        """
        python workflow/scripts/openbis_download.py \
            --permid {wildcards.permid} \
            --destination {params.destination} \
            --manifest {output.manifest} \
            --url {params.url} \
            --suffix {params.suffix} \
            --retries {params.retries} \
            > {log} 2>&1
        """


rule pool_fastq:
    """One fastq pair per library per pool.

    Only the sequencing runs within a pool are concatenated, so read length is
    uniform in each file. The two pools of a topped up library stay apart and
    are aligned separately.

    Mate order must match between R1 and R2, so both outputs come from one job
    and one sorted file list.
    """
    input:
        manifests=pool_manifests,
    output:
        # Deleted once the alignments have read them. What is archived is the
        # facility's per dataset delivery under resources/openbis; keeping this
        # concatenation as well would store every read twice.
        r1=temp(op.join(SCRATCH, "fastq", "{sample}", "{pool}_R1.fastq.gz")),
        r2=temp(op.join(SCRATCH, "fastq", "{sample}", "{pool}_R2.fastq.gz")),
        # Kept: it records which files went into the concatenation.
        table=op.join(RESULTS, "fastq", "{sample}", "{pool}.merged_from.tsv"),
    threads: 1
    conda:
        "../envs/openbis.yaml"
    log:
        op.join(LOGS, "download", "pool_fastq_{sample}_{pool}.log"),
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
    """Everything the download step produces.

    The target is the per dataset manifest, not the concatenated fastq. Those
    are temp() and only exist while an alignment needs them, so asking for them
    here would make Snakemake build and then immediately delete them.
    """
    input:
        lambda w: [
            op.join(RESOURCES, "openbis", permid, "manifest.tsv")
            for permid in read_dataset_table()
            .query("sample_id in @SAMPLES")["dataset_permid"]
        ],
