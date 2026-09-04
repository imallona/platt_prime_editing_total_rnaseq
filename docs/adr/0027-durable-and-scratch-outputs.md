# ADR 0027: durable outputs on project storage, the rest on scratch

Status: accepted
Date: 2026-09-04

## Context

Every output lived on scratch, which is purged at 15 days, and `make publish` copied a hand-maintained list to project storage afterwards. The list had drifted: it never included `results/splicing/`, which holds the rMATS tables every splicing report reads, and it was never run. On 2026-09-04 the published directory did not exist and the oldest file on scratch was 26 days old.

A dry run measured what a purge would cost. With no BAM and no fastq present, `snakemake -n` for the four main reports plans five jobs, none of them alignment; Snakemake prunes a missing intermediate as long as the file downstream of it exists. So the exposure was never the BAMs. It was the tables, and the largest of those is the raw rMATS output at 72 GB.

## Decision

Two roots in `paths`, `results` on scratch and `durable` on project storage, and a list `durable_paths` naming what goes to the second. One function in the Snakefile, `results(*parts)`, resolves every output path against that list on a path boundary. On a laptop both roots are one directory.

The durable subtrees are `expression`, `qc`, `single_cell`, `reports`, `hub`, `splicing/rmats`, `splicing/sashimi` and `structure`, plus two single files, 84 GB on the 2026-09-04 tree, almost all of it rMATS. `logs` moves to project storage as well, since a purged log is the one output that cannot be reconstructed. `coverage` stays on scratch: the bigwigs are deployed to a web server when needed and are regenerable from the BAMs. `align` stays on scratch at 1.4 TB, regenerable from openBIS.

`make publish` and `publish_dir` are gone. There is no migration step: the run is repeated from the fastq download, so every output lands where the config says the first time.

`tests/test_durable_paths.py` formats the whole plan with a separate durable root and checks that every output under a durable subtree resolved there, that nothing else did, and that every subtree named in the config is produced by some rule, since a misspelled entry matches nothing and silently keeps nothing.

## Consequences

Nothing is copied after a run. A report is rebuildable from project storage alone, and a purge takes only what a realignment or an rMATS rerun gives back.

A tree produced before this change has its durable subtrees on scratch, where the new config no longer looks, and a rerun against it rebuilds them. That tree is not reused.

The purge also empties a directory and leaves it, and Snakemake counts an existing directory as an existing output. Both STAR indices were found that way on 2026-09-04, empty since 2026-08-29, and every first pass failed on them until the rule was changed to declare `SAindex`, the last file `genomeGenerate` writes, as its output rather than the directory. Three more `directory()` outputs sit on scratch and are read by later rules: the openBIS payload, the rMATS prep directory and the uveal junction downloads. None can carry a fixed marker file without changing its rule, so `check_hollow_directories.py` runs in the `07` preflight and refuses when any declared directory output exists with no file inside, naming the deletion. `tests/test_directory_outputs.py` keeps its pattern list equal to the `directory()` outputs in the rules.

Project storage carries 84 GB more, against about 6 TB of headroom on the share.

Array submission is unchanged: the profile already asks for it and `make euler` still runs `array-check` first. No rule declares anything per job.
