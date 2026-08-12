"""One trivial job, to see what the SLURM executor plugin actually submits.

Not part of any analysis target. It exists because two claims conflict: Euler
documents that a job should not name a partition because Slurm routes it, while
the plugin falls back to whatever partition `sinfo` marks with an asterisk,
which on Euler is `ultramem.bulk`. Submitting one cheap job and reading back its
partition settles it before a real run commits to it.

The resources deliberately mirror a small analysis rule, including the
`slurm_extra` that requests node local scratch, so the report also confirms that
memory, threads and $TMPDIR arrive as intended.
"""


rule slurm_probe:
    output:
        report=op.join(RESULTS, "probe", "slurm_probe.txt"),
    threads: 2
    resources:
        mem_mb_per_cpu=1000,
        runtime=5,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "probe", "slurm_probe.log"),
    shell:
        """
        exec > {output.report} 2>{log}
        echo "host          $(hostname)"
        echo "job id        ${{SLURM_JOB_ID:-not a slurm job}}"
        echo "partition     ${{SLURM_JOB_PARTITION:-unset}}"
        echo "account       ${{SLURM_JOB_ACCOUNT:-unset}}"
        echo "qos           ${{SLURM_JOB_QOS:-unset}}"
        echo "cpus on node  ${{SLURM_CPUS_ON_NODE:-unset}}"
        echo "cpus per task ${{SLURM_CPUS_PER_TASK:-unset}}"
        echo "mem per cpu   ${{SLURM_MEM_PER_CPU:-unset}} MB"
        echo "TMPDIR        ${{TMPDIR:-unset}}"
        echo
        echo "--- is TMPDIR node local, or inherited from the login shell? ---"
        echo "TMPDIR        ${{TMPDIR:-unset}}"
        df -TP "${{TMPDIR:-$HOME/tmp}}" 2>&1 | tail -1
        echo "filesystem    $(df -TP "${{TMPDIR:-$HOME/tmp}}" 2>/dev/null | tail -1 | awk '{{print $2}}')"
        echo "  a local type (ext4, xfs, tmpfs) means Slurm set it"
        echo "  nfs or lustre means the login shell value came through --export=ALL"
        echo "home is       $(df -TP "$HOME" 2>/dev/null | tail -1 | awk '{{print $2}}')"
        echo
        echo "--- space on it ---"
        df -h "${{TMPDIR:-$HOME/tmp}}" 2>&1 || true
        echo
        echo "--- what slurm recorded for this job ---"
        if [ -n "${{SLURM_JOB_ID:-}}" ]; then
            scontrol show job "$SLURM_JOB_ID" 2>&1 \
              | tr ' ' '\\n' \
              | grep -E '^(Partition|Account|QOS|NumCPUs|MinMemory|MinTmpDisk|TRES)' || true
        fi
        """
