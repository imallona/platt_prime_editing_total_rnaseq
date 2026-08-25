# Changelog

## 2026-08-25

### Splicing

- Cryptic 3 prime acceptor rules and report
- Early A3SS events selected by shift
- Sequence logos against canonical and background
- AG rate guards the window coordinates
- getfasta -nameOnly, -name appends coordinates
- An empty sequence join now fails
- Full cstat sweep read on A3SS
- cstat below 0.02 rejected, ADR 0009

### Single cell

- Rules reading the cNMF screen outputs
- Programme usage against sampling noise and fitness
- cNMF demoted to diagnostic, ADR 0011
- Both cell subsets reported, each biased
- Baseline md5 for every external input
- Warns on a changed upstream file

### Published data

- Uveal junctions, Alsafadi 2016 Nat Commun 7:10615
- Reanalysed from ArrayExpress E-MTAB-4097, hg19
- Competing acceptor pairs from TopHat output
- Splice sites lifted singly, spacing verified
- CLL events, Tang 2020 Nat Commun 11:1438
- Read from Supplementary Data 10, hg38
- GENCODE background separated from CLL rows
- Literature comparison report, ADR 0013

### Documentation

- Rules and analysis mermaids cover new arms
- make dry prints every shell command
- make slurm-dry replaces euler-dry, aliased

### Environments

- bedtools needs bioconda in utils.yaml
- Every dependency names its own channel
- Explicit pins for every rule env
- Every env solves with its declared channels

### Continuous integration

- Integration tests named one by one
- Slowest unit tests reported by duration

### Checks

- Static check on rule shell placeholders
- Catches a param renamed without its shell
- Optional arms planned in the suite

### Euler

- New 04 script runs everything
- Single cell paths in config.euler.yaml
- Metadata fetched at a pinned commit
- Metadata over https, ssh unreachable there
- A token is asked only when needed
- Pinned files land under their commit
- Report headers link the exact commit
- No lasting umbrella checkout on scratch
- Rules drop when their inputs are absent
- Array submission on again, ADR 0012
- Slurm plugin pinned at c3f5e584
- array-check now refuses on either defect
- Plugin install procedure documented in euler.md

### Elsewhere

- Metadata provenance stamped into report headers
- Published data cited before any figure
- Four new architecture decision records
