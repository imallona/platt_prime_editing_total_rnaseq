"""openBIS retrieval: resolve datasets, download, concatenate per pool.

Only resolve_datasets is local. The downloads are submitted, because openBIS is
inside the ETH network and a compute node reaches it.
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
    compute node has everything it needs.

    The manifest carries the sizes openBIS holds, so a truncated transfer is
    caught here rather than as a short library after alignment.

    The fastq are temp(): openBIS holds them permanently, so the copy here is a
    cache and Snakemake deletes it once the second STAR pass has read it. The
    manifest sits outside that directory and survives, as the record of what was
    fetched. Asking for the directory again re-runs this rule and re-downloads.

    The cost is that an interrupted transfer is no longer resumed: Snakemake
    removes a directory output before re-running, so `already_complete()` sees
    an empty directory rather than the partial files. One dataset is 1.6 to
    5.5 GB, which bounds what a restart repeats.
    """
    output:
        payload=temp(directory(op.join(RESOURCES, "openbis", "{permid}"))),
        manifest=op.join(RESOURCES, "manifests", "{permid}.tsv"),
    params:
        destination=lambda w, output: output.payload,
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
        # Datasets are not the same size: most are about 1.6 GB, the POOL-1532
        # top up ones reach 5.5 GB and need more than half an hour. Growing the
        # limit with the attempt lets a timeout retry with more room, and keeps
        # the first attempt short enough to backfill into gaps on a full
        # partition. Three attempts reach 135 minutes, still inside normal.4h.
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


rule fastq_lists:
    """The fastq of one library and one pool, ordered, one comma list per mate.

    STAR reads a comma separated list, so nothing is concatenated and no read is
    stored twice. Mate order is positional, so both lists come from one sorted
    set of pair keys and one job.

    Only the runs within a pool are listed together, which keeps read length
    uniform per alignment.
    """
    input:
        manifests=pool_manifests,
    output:
        r1=op.join(RESULTS, "fastq", "{sample}", "{pool}.R1.txt"),
        r2=op.join(RESULTS, "fastq", "{sample}", "{pool}.R2.txt"),
        table=op.join(RESULTS, "fastq", "{sample}", "{pool}.files.tsv"),
    threads: 1
    conda:
        "../envs/openbis.yaml"
    log:
        op.join(LOGS, "download", "fastq_lists_{sample}_{pool}.log"),
    shell:
        """
        python workflow/scripts/fastq_lists.py \
            --manifests {input.manifests} \
            --r1 {output.r1} \
            --r2 {output.r2} \
            --table {output.table} \
            > {log} 2>&1
        """


rule download_all:
    """Every dataset fetched and verified.

    The target is the manifest rather than the payload directory, which is
    temp() and would be built and immediately deleted if asked for here.
    """
    input:
        lambda w: [
            op.join(RESOURCES, "manifests", permid + ".tsv")
            for permid in read_dataset_table()
            .query("sample_id in @SAMPLES")["dataset_permid"]
        ],
