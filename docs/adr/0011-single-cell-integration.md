# ADR 0011: reading the single cell screen

Status: accepted
Date: 2026-08-25

## Context

The lab's single cell prime editing screen covers the same variants in the same cell line, analysed elsewhere. It offers cNMF programmes, mixscape perturbation calls and per day differential expression. The question put to this project was whether variant similarity on those programmes can stand beside splicing and expression similarity.

Three findings decided how it is used.

The assay is 10x Flex, counted with `cyto workflow gex` rather than Cell Ranger, whatever the project README says. There is no alignment step and no BAM. The panel is 54580 probes over 19068 genes and `features.tsv` has one row per probe, so the count matrices are probe level and a probe crossing an exon junction is a usage measurement.

The cNMF programmes are mostly general cell states. Of the 15, one is S phase, one G2/M, one replication-dependent histones, one the integrated stress response, one SREBP, one mitochondrial content and one heat shock.

Measured at day 6 over the 83 guides with at least 100 cells, the between-variant spread in mean programme usage is 0.9 to 3.7 times the sampling noise and sits between 1.1 and 1.8 for ten of the fifteen. The exception is the stress programme at 3.7, and it correlates -0.55 with the day 19 fitness log fold change. The histone and S phase programmes correlate +0.39 and +0.35 the other way.

## Decision

Treat cNMF programme usage as a diagnostic rather than as a third similarity matrix. The programmes that separate the variants separate them in the order fitness already does, so a clustering built on them would reproduce the fitness ranking rather than add an axis.

Report both cell subsets and neither alone. All moi 1 cells include cells that carry a guide and were not edited, which dilutes the effect. Mixscape perturbed cells are selected on carrying a detectable perturbation signature, which is the quantity being measured. At day 6 K700E is edited in 35 percent of cells and called perturbed in 73, while A708V is edited in 54 percent and called perturbed in 12, so the perturbed subset is not the edited subset and the enrichment differs per variant.

The two umbrella tables are fetched over https at a pinned commit, not cloned. ssh to github.com is refused from a compute node, measured on 2026-08-25 in job 11743346, so the ssh route works only from a login node and cannot be part of a submitted run. That costs a token until the repository is public.

Record a baseline md5 for every file read out of that analysis, in `config/single_cell_checksums.tsv`, and warn rather than fail when one differs. None of those files is produced here or held under version control, so an upstream rerun replaces them with no other sign. The 10.8 GB object is compared on size instead, which catches a replacement and misses an edit of the same length.

Read the parameters off the output filenames, not off the config that produced them: `conf/cnmf_rm_d4d6d9.yaml` carries `density_threshold: 2.0` and a null consensus k while the outputs carry k 15 at dt 0.35.

## Consequences

The gene level question survives and does not need the usage matrix: whether our called misspliced genes and bulk DEGs are enriched in particular programme spectra.

The Flex probe structure cuts both ways. A variant that changes splicing under a probe changes that gene's count without changing its expression, so part of the single cell differential expression is missplicing read as reduced expression. That is a confound for the bulk against single cell comparison and an opportunity for calling splicing from probe ratios.

`5_4_K700E_splicing_signature.ipynb` cross-references the literature gene list against expression, not against splicing. It is a differential expression result with a splicing name and should not be cited as splicing validation.

SF3B1 itself has one probe in the panel, so autoregulation is not measurable on the single cell side.

The rest of that analysis, and who produced it, is in ADR 0018. The programme
names and the bulk comparison built on these tables are in ADR 0016.

## Open

Whether enough probes cross exon junctions near events we call. That is the first rule of the splicing arm and a go or no go for the rest of it.
