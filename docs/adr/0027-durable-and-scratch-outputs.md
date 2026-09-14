# ADR 0027: durable and scratch outputs

Status: accepted
Date: 2026-09-04

## Context

Every output lived on scratch, which is purged, and `make publish` copied a hand-maintained list to project storage. The list omitted `results/splicing/`, which holds the rMATS tables every splicing report reads, and was never run. With no BAM and no fastq present, `snakemake -n` for the four main reports plans five jobs, none of them alignment, since Snakemake skips a missing intermediate when the file downstream of it exists. So a purge costs the tables, the largest being the raw rMATS output, and not the BAMs.

## Decision

`paths` has two roots, `results` on scratch and `durable` on project storage, and `durable_paths` lists what goes to the second. `results(*parts)` in the Snakefile resolves every output path against that list on a path boundary. On a laptop both roots are one directory.

The durable subtrees are `expression`, `qc`, `single_cell`, `reports`, `hub`, `splicing/rmats`, `splicing/sashimi` and `structure`, plus two single files. `logs` is on project storage too, since a log cannot be regenerated. `coverage` stays on scratch, regenerable from the BAMs and deployed to a web server when needed. `align` stays on scratch, regenerable from openBIS.

`make publish` and `publish_dir` are removed. There is no migration: the run is repeated from the fastq download.

`tests/test_durable_paths.py` formats the whole plan with a separate durable root. It checks that every output under a durable subtree resolves there, that nothing else does, and that every configured subtree is produced by some rule, since a misspelled entry matches nothing.

## Consequences

Nothing is copied after a run. A report is rebuildable from project storage alone, and a purge takes only what a realignment or an rMATS rerun regenerates. A tree built before this change has its durable subtrees on scratch, where the config no longer looks; a rerun rebuilds them.

A purge also leaves empty directories, and Snakemake counts an existing directory as an existing output. Both STAR indices were empty on 2026-09-04, since 2026-08-29, and every first pass failed on them. The rule now declares `SAindex`, the last file `genomeGenerate` writes, instead of the directory. Three more `directory()` outputs on scratch are read by later rules: the openBIS payload, the rMATS prep directory and the uveal junction downloads. None can carry a fixed marker file without changing its rule. `check_hollow_directories.py` runs in the `07` preflight and stops when a declared directory output exists with no file inside, naming the deletion. `tests/test_directory_outputs.py` keeps its pattern list equal to the `directory()` outputs in the rules.

Array submission is unchanged: the profile requests it and `make euler` still runs `array-check` first. No rule declares anything per job.
