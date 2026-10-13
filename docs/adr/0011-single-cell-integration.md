# ADR 0011: Single cell screen integration

Status: accepted
Date: 2026-08-25

## Context

- The lab's single cell prime editing screen has the same variants in the same cell line, analysed elsewhere: cNMF programs, mixscape perturbation calls, per day differential expression.
- The assay is 10x Flex counted with `cyto workflow gex` (the project README says Cell Ranger), so there is no BAM. The panel is 54580 probes over 19068 genes, one `features.tsv` row per probe. A probe crossing an exon junction measures usage.
- Of the 15 cNMF programs, one each is S phase, G2/M, replication-dependent histones, the integrated stress response, SREBP, mitochondrial content and heat shock.
- Day 6, 83 guides with at least 100 cells: the between-variant spread in mean program usage is 0.9 to 3.7 times the sampling noise, 1.1 to 1.8 for ten of the fifteen. The stress program (3.7) correlates -0.55 with the day 19 fitness log fold change; histone and S phase +0.39 and +0.35.

## Decision

- cNMF program usage is a diagnostic. A clustering on it would reproduce the fitness ranking.
- Both cell subsets are reported. All moi 1 cells include unedited cells. Mixscape perturbed cells are selected on the measured signature. Day 6: K700E is edited in 35 percent of cells and called perturbed in 73; A708V in 54 and 12.
- The two umbrella tables are fetched over https at a fixed commit, with a token until the repository is public. Compute nodes cannot ssh to github.com.
- `config/single_cell_checksums.tsv` has a baseline md5 per file read from that analysis, with a warning on mismatch. The largest object is compared on size.
- Parameters come from the output filenames (k 15, dt 0.35). `conf/cnmf_rm_d4d6d9.yaml` has `density_threshold: 2.0` and a null consensus k.

## Consequences

- The gene level question (called misspliced genes and bulk DEGs in program spectra) needs no usage matrix.
- A splicing change under a probe changes that gene's count, so part of the single cell differential expression is missplicing. Probe ratios could call splicing.
- `5_4_K700E_splicing_signature.ipynb` is a differential expression result: the literature gene list against expression.
- SF3B1 has one probe, so autoregulation is not measurable in the single cell data. ADR 0018 has the rest of that analysis, ADR 0016 the program names and the bulk comparison.

## Open

Whether enough probes cross exon junctions near called events to pursue probe-level splicing.
