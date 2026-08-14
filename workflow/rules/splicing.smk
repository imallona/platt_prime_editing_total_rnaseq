"""rMATS-turbo differential splicing, the five classical event classes.

On unless `splicing.rmats.enabled` is turned off. rMATS tests annotated events, so it answers
the comparability question against the published SF3B1 work, all of which used
it. A cryptic acceptor that no transcript model contains is invisible to it;
junction_stats.py carries that annotation-free readout.

Every contrast runs twice. `all_reads` uses every read a library has. `reads_125nt`
drops the 150 nt reads, which only the eight topped up libraries carry, so read
length is 125 everywhere. rMATS has no covariate slot, so the read length
imbalance is checked by comparing the two runs rather than modelled.
"""

RMATS = config["splicing"]["rmats"]
RMATS_EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]
RMATS_READ_SETS = ["all_reads", "reads_125nt"]

# rMATS names library types the TopHat way.
RMATS_LIBTYPE = {
    "reverse": "fr-firststrand",
    "forward": "fr-secondstrand",
    "unstranded": "fr-unstranded",
}[config["strandedness"]]

RMATS_DIR = op.join(RESULTS, "splicing", "rmats")

# Both appear as path components, so without these the wildcards would also
# match the separator and read_set could swallow the contrast directory.
wildcard_constraints:
    read_set="|".join(RMATS_READ_SETS),
    contrast=r"[^/]+_vs_[^/]+",
    cstat=r"[0-9.]+",


# One tiny file written from the sample table; a Slurm job for it would cost
# more than the write.
localrules:
    rmats_manifest,


def pool_125nt():
    """The 125 nt pool, which every library was sequenced in.

    Restricting to it needs no realignment: merge_bam tagged each pool with its
    own read group.
    """
    at_125 = {pool_id(p) for p, v in config["pools"].items()
              if v["read_length"] == 125}
    in_every = set.intersection(
        *({pool_id(p) for p in sample_pools(s)} for s in SAMPLES))
    shared = at_125 & in_every
    if len(shared) != 1:
        raise ValueError(
            "reads_125nt needs exactly one 125 nt pool present in every "
            f"library; 125 nt pools are {sorted(at_125)} and the pools common "
            f"to every library are {sorted(in_every)}"
        )
    return shared.pop()


POOL_125NT = pool_125nt() if SAMPLES else None


RMATS_CONTRASTS = condition_contrasts(RMATS["control_consequences"])

CALIBRATION = RMATS["calibration"]
CSTAT_SWEEP = RMATS["cstat_sweep"]
# The sweep is intermediate: only the calibration table it feeds is kept. It
# lives on scratch and its outputs are temp(), so nine more rMATS runs cost
# nothing lasting on a filesystem with a fixed quota.
CSTAT_DIR = op.join(SCRATCH, "splicing", "rmats_cstat")


def cstat_values():
    """The cstat values swept, as the strings that appear in the paths."""
    if not as_bool(CSTAT_SWEEP["enabled"], "splicing.rmats.cstat_sweep.enabled"):
        return []
    return [str(value) for value in CSTAT_SWEEP["values"]]


def cstat_contrasts():
    """The subset of contrasts the sweep runs, intersected with this run's.

    A priority-only run has 7 of the 17 contrasts, so a name in the config that
    is not in the run is dropped rather than fatal, and said out loud: a sweep
    that quietly covers less than it was asked to is worse than a warning.
    """
    if not cstat_values():
        return []
    named = list(CSTAT_SWEEP["contrasts"])
    present = [c for c in named if c in RMATS_CONTRASTS]
    dropped = [c for c in named if c not in RMATS_CONTRASTS]
    if dropped:
        print("cstat sweep: this run has no", ", ".join(sorted(dropped)),
              file=sys.stderr)
    if not present:
        raise ValueError(
            "splicing.rmats.cstat_sweep.contrasts names none of this run's "
            f"contrasts. Asked for {sorted(named)}, available "
            f"{sorted(RMATS_CONTRASTS)}"
        )
    return present


def read_set_bam(sample, read_set):
    """A library with no 150 nt reads is its own 125 nt subset, so it is not cut.

    That is 46 of the 54 libraries, and cutting one copies the whole BAM.
    """
    if read_set == "all_reads" or len(sample_pools(sample)) == 1:
        return op.join(RESULTS, "align", "merged", f"{sample}.bam")
    return op.join(SCRATCH, "splicing", "reads_125nt", f"{sample}.bam")


def condition_samples(conditions):
    return [
        s for s in SAMPLES if SAMPLE_TABLE.loc[s, "condition_id"] in conditions
    ]


def contrast_groups(contrast):
    """The test libraries and the control libraries, in that order."""
    conditions, controls = RMATS_CONTRASTS[contrast]
    return condition_samples(conditions), condition_samples(controls)


def rmats_input_bams(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    bams = [read_set_bam(s, wildcards.read_set) for s in test + control]
    return bams + [b + ".bai" for b in bams]


def rmats_group_paths(wildcards, group):
    test, control = contrast_groups(wildcards.contrast)
    samples = test if group == "b1" else control
    return ",".join(read_set_bam(s, wildcards.read_set) for s in samples)


rule rmats_125nt_bam:
    """The 125 nt reads of a topped up library, dropping its 150 nt ones."""
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
    output:
        bam=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam")),
        bai=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam.bai")),
    params:
        read_group=lambda w: f"{w.sample}.{POOL_125NT}",
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "splicing", "reads_125nt_bam_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools view -b -@ {threads} -r {params.read_group} \
            -o {output.bam} {input.bam}
        samtools index -@ {threads} {output.bam}
        """


rule rmats_run:
    """One rMATS comparison. JCEC counts land in the same directory as the JC ones."""
    input:
        bams=rmats_input_bams,
        gtf=ANNOTATION_GTF,
    output:
        events=expand(
            op.join(RMATS_DIR, "{{read_set}}", "{{contrast}}", "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS,
        ),
        summary=op.join(RMATS_DIR, "{read_set}", "{contrast}", "summary.txt"),
    params:
        outdir=op.join(RMATS_DIR, "{read_set}", "{contrast}"),
        b1=lambda w: rmats_group_paths(w, "b1"),
        b2=lambda w: rmats_group_paths(w, "b2"),
        # Nominal length for the effective length normalisation. rMATS takes one
        # value, so it is the length every library has; --variable-read-length
        # admits the 150 bp reads the eight topped up libraries also carry.
        read_length=RMATS["read_length"],
        libtype=RMATS_LIBTYPE,
        # The null the likelihood ratio test uses. ADR 0007.
        cstat=RMATS["cstat"],
        novel=lambda w: (
            "--novelSS"
            if as_bool(RMATS["novel_splice_sites"], "splicing.rmats.novel_splice_sites")
            else ""
        ),
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        tmp=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            -t paired \
            --readLength {params.read_length} \
            --variable-read-length \
            --libType {params.libtype} \
            --cstat {params.cstat} \
            {params.novel} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$tmp"
        """


rule collect_rmats:
    """Event class by contrast, counted at the configured FDR and deltaPSI."""
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
    output:
        table=op.join(RMATS_DIR, "rmats_summary.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
    threads: 1
    resources:
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "collect_rmats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/collect_rmats.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads}
        """


rule rmats_calibration:
    """Counts over a grid of thresholds, for choosing them against the null.

    Cheap: it re-counts tables rMATS has already written, so the grid can be
    explored without a rerun. ADR 0007.
    """
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
    output:
        table=op.join(RMATS_DIR, "rmats_calibration.tsv"),
    params:
        fdr=" ".join(str(v) for v in CALIBRATION["fdr"]),
        min_delta_psi=" ".join(str(v) for v in CALIBRATION["min_delta_psi"]),
        min_reads=" ".join(str(v) for v in CALIBRATION["min_reads_per_replicate"]),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_calibration.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/rmats_calibration.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads}
        """


rule rmats_cstat_run:
    """One rMATS comparison at one cstat, for the sweep.

    Same call as rmats_run with the null moved. Separate rule and separate
    output tree so the sweep cannot overwrite the run the reports read.
    """
    input:
        bams=lambda w: rmats_input_bams(w),
        gtf=ANNOTATION_GTF,
    output:
        events=temp(expand(
            op.join(CSTAT_DIR, "{{cstat}}", "{{read_set}}", "{{contrast}}",
                    "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS,
        )),
    params:
        outdir=op.join(CSTAT_DIR, "{cstat}", "{read_set}", "{contrast}"),
        b1=lambda w: rmats_group_paths(w, "b1"),
        b2=lambda w: rmats_group_paths(w, "b2"),
        read_length=RMATS["read_length"],
        libtype=RMATS_LIBTYPE,
        novel=lambda w: (
            "--novelSS"
            if as_bool(RMATS["novel_splice_sites"], "splicing.rmats.novel_splice_sites")
            else ""
        ),
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_cstat_{cstat}_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        tmp=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            -t paired \
            --readLength {params.read_length} \
            --variable-read-length \
            --libType {params.libtype} \
            --cstat {wildcards.cstat} \
            {params.novel} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$tmp"
        # Only the JC tables are read. rMATS writes about 400 MB more per
        # contrast in JCEC, raw input and fromGTF files, which on a fixed quota
        # is 3.6 GB across the sweep for nothing.
        find {params.outdir} -type f \
            ! -name '*.MATS.JC.txt' ! -name 'b1.txt' ! -name 'b2.txt' -delete
        """


rule rmats_cstat_calibration:
    """The sweep collapsed into one table, one row per cstat and threshold."""
    input:
        events=expand(
            op.join(CSTAT_DIR, "{cstat}", "{read_set}", "{contrast}",
                    "{event}.MATS.JC.txt"),
            cstat=cstat_values(),
            read_set=[CSTAT_SWEEP["read_set"]],
            contrast=cstat_contrasts() if cstat_values() else [],
            event=RMATS_EVENTS,
        ),
    output:
        table=op.join(RMATS_DIR, "rmats_cstat_calibration.tsv"),
    params:
        fdr=" ".join(str(v) for v in CALIBRATION["fdr"]),
        min_delta_psi=" ".join(str(v) for v in CALIBRATION["min_delta_psi"]),
        min_reads=" ".join(str(v) for v in CALIBRATION["min_reads_per_replicate"]),
        cstat_dir=CSTAT_DIR,
        # The values this run swept, rather than whatever directories are on
        # disk: a value dropped from the config would otherwise stay in the table.
        values=" ".join(cstat_values()),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_cstat_calibration.log"),
    shell:
        """
        exec > {log} 2>&1
        rm -f {output.table}.part
        for value in {params.values}; do
            python workflow/scripts/rmats_calibration.py \
                --mats {params.cstat_dir}/$value/*/*/*.MATS.JC.txt \
                --output {output.table}.$value \
                --cstat $value \
                --fdr {params.fdr} \
                --min-delta-psi {params.min_delta_psi} \
                --min-reads-per-replicate {params.min_reads}
            if [ -s {output.table}.part ]; then
                tail -n +2 {output.table}.$value >> {output.table}.part
            else
                cat {output.table}.$value > {output.table}.part
            fi
            rm -f {output.table}.$value
        done
        mv {output.table}.part {output.table}
        """


rule rmats_manifest:
    """Which libraries went into which side of each contrast, so the report
    describes what ran rather than re-deriving it from the sample table.

    The content comes from RMATS_CONTRASTS, which config and the two tables
    decide. Both have to reach Snakemake for a changed contrast definition to
    trigger a rerun: the tables as inputs, the contrast list as params. Given
    neither, the table survives the change and the reports filter their event
    files through a manifest naming contrasts that no longer exist, which
    empties them rather than failing.
    """
    input:
        samples=config["samples"],
        conditions=config["conditions"],
    output:
        table=op.join(RMATS_DIR, "contrasts.tsv"),
    params:
        contrasts=sorted(RMATS_CONTRASTS),
    run:
        rows = [
            {"contrast": contrast, "role": role, "sample_id": sample}
            for contrast in sorted(RMATS_CONTRASTS)
            for role, members in zip(
                ("test", "control"), contrast_groups(contrast)
            )
            for sample in members
        ]
        pd.DataFrame(rows).to_csv(output.table, sep="\t", index=False)


rule rmats_report:
    input:
        summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        distances="workflow/report/distances.R",
        outliers="workflow/report/outliers.R",
        rmats_helpers="workflow/report/rmats.R",
        rmd="workflow/report/splicing_rmats.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_rmats.html"),
    params:
        rmats_dir=RMATS_DIR,
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        distance_metric=RMATS["distance_metric"],
        protein_length=config["sf3b1"]["protein_length"],
        uniprot=config["sf3b1"]["uniprot"],
        commit=report_version("workflow/report/splicing_rmats.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = normalizePath('{output.html}', mustWork = FALSE),
            knit_root_dir = getwd(),
            params = list(
                summary = '{input.summary}',
                manifest = '{input.manifest}',
                rmats_dir = '{params.rmats_dir}',
                literature = '{input.literature}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                distance_metric = '{params.distance_metric}',
                protein_length = {params.protein_length},
                uniprot = '{params.uniprot}',
                commit = '{params.commit}'))"
        """


rule rmats_sharing_report:
    """How many rMATS events are shared between edits, one UpSet per class.

    Separate from rmats_report because it answers a different question and is
    cheap to rerun: that one counts events per edit, this one intersects them.
    """
    input:
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        conditions=config["conditions"],
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmats_helpers="workflow/report/rmats.R",
        rmd="workflow/report/splicing_sharing.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_sharing.html"),
    params:
        rmats_dir=RMATS_DIR,
        read_set=RMATS["sharing_read_set"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        commit=report_version("workflow/report/splicing_sharing.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/sharing-report.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_sharing_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = normalizePath('{output.html}', mustWork = FALSE),
            knit_root_dir = getwd(),
            params = list(
                manifest = '{input.manifest}',
                rmats_dir = '{params.rmats_dir}',
                conditions = '{input.conditions}',
                literature = '{input.literature}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                commit = '{params.commit}'))"
        """


rule splicing_calibration_report:
    """How the splicing thresholds were chosen against the control comparison."""
    input:
        calibration=op.join(RMATS_DIR, "rmats_calibration.tsv"),
        sweep=(op.join(RMATS_DIR, "rmats_cstat_calibration.tsv")
               if cstat_values() else []),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmd="workflow/report/splicing_calibration.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_calibration.html"),
    params:
        sweep=op.join(RMATS_DIR, "rmats_cstat_calibration.tsv"),
        read_set=CSTAT_SWEEP["read_set"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        cstat=RMATS["cstat"],
        commit=report_version("workflow/report/splicing_calibration.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "splicing_calibration_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = normalizePath('{output.html}', mustWork = FALSE),
            knit_root_dir = getwd(),
            params = list(
                calibration = '{input.calibration}',
                cstat_calibration = '{params.sweep}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                cstat = {params.cstat},
                commit = '{params.commit}'))"
        """


def splicing_targets():
    if not as_bool(RMATS["enabled"], "splicing.rmats.enabled"):
        return []
    return [
        op.join(RESULTS, "reports", "splicing_rmats.html"),
        op.join(RESULTS, "reports", "splicing_sharing.html"),
        op.join(RESULTS, "reports", "splicing_calibration.html"),
    ]


rule splicing_all:
    input:
        splicing_targets(),
