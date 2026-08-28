"""The index page over whatever reports this configuration builds.

Included last, so the module target functions it reads are already defined.
"""


def report_index_inputs():
    """Every report html the enabled modules produce."""
    candidates = [
        op.join(RESULTS, "reports", "alignment_qc.html"),
        op.join(RESULTS, "reports", "multiqc.html"),
        op.join(RESULTS, "reports", "splicing_sashimi.html"),
    ]
    for targets in (splicing_targets(), expression_targets(),
                    single_cell_targets(), literature_targets()):
        candidates.extend(targets)
    reports = op.join(RESULTS, "reports")
    return sorted({path for path in candidates
                   if path.endswith(".html") and op.dirname(path) == reports})


rule reports_index:
    """One page linking the reports, grouped as config/reports.tsv says."""
    input:
        reports=report_index_inputs(),
        metadata=config["reports_index"],
        script="workflow/scripts/build_reports_index.py",
    output:
        html=op.join(RESULTS, "reports", "index.html"),
    params:
        commit=report_version("config/reports.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=10,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "reports", "index.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/build_reports_index.py \
            --metadata {input.metadata} \
            --output {output.html} \
            --commit '{params.commit}' \
            {input.reports}
        """
