# SF3B1 prime editing, total RNA-seq

Splicing analysis of HAP1 clones carrying prime edits in SF3B1. 54 stranded, rRNA depleted libraries, day 6, 18 conditions in triplicate. The question is whether mutant SF3B1 activates cryptic 3 prime splice sites, and whether those fall in last introns.

`docs/plan.md` holds the design and the to-do list. `docs/adr/` holds the decisions that are expensive to reverse.

## Status

Download, alignment, coverage tracks and QC are written. The splicing callers are still to do; see the list in `docs/plan.md`.

## Inputs

`config/metadata_total_rnaseq.csv` is the wet lab and facility annotation, one row per library. It is a snapshot of a lab Dropbox folder recorded in `docs/plan.md`; nothing reads Dropbox directly.

`config/sf3b1_literature_misspliced_genes.csv` lists genes reported as misspliced in SF3B1 mutants. It is the positive control set. Some symbols predate GENCODE renames, so `resolve_gene_list.py` keeps an alias table and writes unresolved ones to their own file.

`config/samples.tsv` and `config/conditions.tsv` are committed and are what the workflow reads. They are derived from the metadata csv, but only by hand: they are parsed while the Snakefile is being read, so they cannot be produced by a rule.

After editing the metadata csv, regenerate and commit them:

```
make samples
```

Forgetting that would leave the tables describing an experiment that no longer matches, so `make test` regenerates into a temporary directory and fails if the committed copies differ.

## Running it

Local, on a laptop. `make help` lists everything.

```
make test             # pytest, including DAG checks for every target
make dry              # dry run
```

On Euler, in order. Setup and reasoning are in `docs/euler.md`.

```
make openbis-login             # once, saves a token under ~/.pybis
make openbis-check             # read only probe: session, datasets, byte totals
make datasets                  # writes config/datasets.tsv, commit it
make euler-envs                # build the per rule conda envs, on a login node
make euler-probe               # one trivial job: partition, cores, memory, $TMPDIR

make euler-download-prototype  # fetch only the prototype fastq
make euler-prototype           # reference, alignment, coverage, QC for 6 libraries
make publish                   # copy the outputs worth keeping to project storage
```

`make euler` and `make euler-download` do the same for the full library subset rather than the prototype. `make euler-dry` plans without submitting.

Every target runs the priority subset: K700E, T358A, L747W and A1076V against the four controls, 24 of 54 libraries. `FULL=1` runs all 54. The prototype targets narrow further, to one variant and one control:

```
make euler-prototype PROTOTYPE_CONDITIONS=K700E,chr10   # the default
```

Knobs worth knowing:

- `EULER_CORES=N` budget for the `cores_used` resource, default 128. This is the one that binds; `--cores` does not, because snakemake stops enforcing it once jobs go to Slurm.
- `DL_SLOTS=N` concurrent openBIS downloads, default 12.
- `SET_RESOURCES="star_pass2:mem_mb_per_cpu=8000"` per rule overrides. Do not use `--default-resources`, which replaces the profile's whole block and silently drops the account.

## Outputs

- `resources/fastq/<sample>/<pool>_R{1,2}.fastq.gz` one pair per library per sequencing pool. Only the runs within a pool are concatenated, so read length stays uniform per file
- `results/align/pass2/<sample>/<pool>/` per-pool BAMs from multi-sample two-pass STAR
- `results/align/merged/<sample>.bam` one BAM per library, carrying a read group per pool
- `results/coverage/` stranded bigwigs, CPM, 1 bp bins
- `results/hub/` UCSC track hub, composites per condition
- `results/igv/<sample>.bam` the merged BAM cut to the literature loci plus `coverage.igv_flank`, indexed. Built by `make igv` locally and by `make euler`, not by `all`
- `results/reports/` `alignment_qc.html`, `multiqc.html`, `genome_tracks.html` and `splicing_rmats.html`

`genome_tracks.html` draws every competing acceptor event twice, because the introns run from about 100 bases to 7 kb and no single width works: once across the whole intron, where both junctions and the donor they share are visible, and once at the acceptor pair, where a 10 to 30 nt shift is wide enough to read.

## Caveats

Editing efficiency ranges from 3 to 62 percent. These are mixed populations, so effect sizes are diluted by the unedited fraction, by a different amount per condition, and are not comparable until scaled by it.

Eight libraries were topped up in a second pool at 150 bp rather than 125 bp. Longer reads find more junctions, so each pool is aligned separately and pool membership enters the model as a covariate. The per-pool alignment statistics show how large the effect actually is.

`d6_C2_r3` yielded 49.8M clusters against a median of 113.6M. It carries a `low_yield` flag and stays in the analysis, because dropping it would leave a control condition with two replicates.

A passing QC report shows that the libraries aligned comparably and that the K700E signature is present. Whether any particular gene is misspliced needs the differential test.

## Tests

```
make test
```
