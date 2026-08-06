#!/usr/bin/env bash
# Status of one job, for the generic cluster executor. Snakemake expects one of
# "success", "failed" or "running" on stdout.
#
# sacct is authoritative but lags a few seconds behind submission, so a job it
# has never heard of is reported as running rather than failed.
set -u
jobid="${1%%.*}"
state=$(sacct -j "$jobid" -X -n -o State 2>/dev/null | head -1 | awk '{print $1}')
case "$state" in
    COMPLETED)                                echo success ;;
    FAILED|CANCELLED*|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|PREEMPTED|BOOT_FAIL|DEADLINE)
                                              echo failed  ;;
    "")                                       echo running ;;
    *)                                        echo running ;;
esac
