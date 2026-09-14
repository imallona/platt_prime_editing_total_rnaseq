# ADR 0011: Single cell screen integration

Status: accepted
Date: 2026-08-25

## Context

The lab's single cell prime editing screen covers the same variants in the same cell line, analysed elsewhere, with cNMF programs, mixscape perturbation calls and per day differential expression. The question was whether variant similarity on those programs can sit beside splicing and expression similarity.

The assay is 10x Flex, counted with `cyto workflow gex`; the project README says Cell Ranger. So there is no alignment and no BAM. The panel is 54580 probes over 19068 genes and `features.tsv` has one row per probe, so the count matrices are probe level and a probe crossing an exon junction measures usage.

Most cNMF programs are general cell states: of the 15, one each is S phase, G2/M, replication-dependent histones, the integrated stress response, SREBP, mitochondrial content and heat shock.

At day 6, over the 83 guides with at least 100 cells, the between-variant spread in mean program usage is 0.9 to 3.7 times the sampling noise, and 1.1 to 1.8 for ten of the fifteen. The stress program, at 3.7, correlates -0.55 with the day 19 fitness log fold change; the histone and S phase programs correlate +0.39 and +0.35.

## Decision

cNMF program usage is a diagnostic. The programs that separate the variants order them as fitness does, so a clustering on them would reproduce the fitness ranking.

Both cell subsets are reported. All moi 1 cells include cells with a guide and no edit, which dilutes the effect. Mixscape perturbed cells are selected on a detectable perturbation signature, the quantity being measured. At day 6 K700E is edited in 35 percent of cells and called perturbed in 73; A708V is edited in 54 and called perturbed in 12. The perturbed and edited subsets differ, and the enrichment differs per variant.

The two umbrella tables are fetched over https at a pinned commit: ssh to github.com is refused from compute nodes and works only from a login node. This needs a token until the repository is public.

A baseline md5 for every file read from that analysis is recorded in `config/single_cell_checksums.tsv`, with a warning on mismatch, since none of those files is produced here or versioned and an upstream rerun replaces them silently. The largest object is compared on size, which detects a replacement and misses an edit of the same length.

Parameters are read off the output filenames: `conf/cnmf_rm_d4d6d9.yaml` carries `density_threshold: 2.0` and a null consensus k, while the outputs carry k 15 at dt 0.35.

## Consequences

The gene level question does not need the usage matrix: whether called misspliced genes and bulk DEGs are enriched in particular program spectra.

A variant that changes splicing under a probe changes that gene's count without changing its expression, so part of the single cell differential expression is missplicing read as lower expression. This confounds the bulk against single cell comparison, and probe ratios could be used to call splicing.

`5_4_K700E_splicing_signature.ipynb` cross-references the literature gene list against expression; it is a differential expression result.

SF3B1 has one probe in the panel, so autoregulation is not measurable in the single cell data. The rest of that analysis is in ADR 0018; the program names and the bulk comparison are in ADR 0016.

## Open

Whether enough probes cross exon junctions near called events. This decides whether probe-level splicing is pursued.
