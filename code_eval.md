# Code evaluation

Date: 2026-08-06. Scope: the whole tree, which is all uncommitted work from today. Spec: `docs/plan.md` and `docs/adr/0001-euler-software-deployment.md`.

## Commands run

- tests: `python -m pytest tests/ -q` -> 42 passed before the fixes, 52 passed after
- lint: `python -m ruff check --select F,E9,RUF012 workflow/scripts tests` -> all checks passed
- lint (smells): `python -m ruff check --select B,SIM workflow/scripts tests` -> 1 finding (B905), fixed
- dag: `snakemake -s workflow/Snakefile --cores 1 -n` -> 207 jobs, resolves
- dag (full set): `--config priority_only=false` -> 392 jobs, resolves
- ascii: `grep -rnP '[^\x00-\x7F]'` over py, smk, md, yaml, Rmd, Snakefile, Makefile -> clean
- reachability: `curl https://openbis-gfb.ethz.ch/openbis/` -> HTTP 200, `ssl_verify_result=0`

## Findings

1. **`Makefile:openbis-login` could not run.** The target invoked `python workflow/scripts/openbis_login.py` inside the `snakemake` env, which has no `pybis` (`ModuleNotFoundError: No module named 'pybis'`, confirmed). The login is interactive so it cannot be a Snakemake rule and pick up a rule env. This blocked the first step of the download. Fixed: `openbis-env` creates a named `openbis` env from `workflow/envs/openbis.yaml`, and `openbis-login` depends on it.

2. **Seven rules ran with no conda environment declared.** `filter_pass1_junctions`, `ucsc_track_hub`, `collect_star_stats`, `collect_junction_stats`, `literature_gene_intervals`, `download_genome`, `download_annotation`. Three of them run scripts that import pandas (`parse_star_logs.py`, `junction_stats.py`, `build_track_hub.py`) and two run `curl`. They worked only because the `snakemake` env happens to carry pandas, which nothing in the repository states. Under `--software-deployment-method conda` on Euler this is an undeclared dependency, and the ADR's whole argument is that deployment is explicit. Fixed: added `workflow/envs/utils.yaml` (python 3.12, pandas 2.2, curl 8.10) and wired it into all seven. One env rather than several, because the ADR's storage argument is about file counts.

3. **`--config priority_only=false` silently did nothing.** Snakemake passes the string `"false"`, which is truthy in Python, so `if config["priority_only"]:` stayed true and the run kept all 54 libraries restricted to 24. Anyone asking for the full set would have got the subset with no warning. Fixed with `as_bool()` in `common.smk`, which also raises on an unparseable value. Verified: 392 jobs with `priority_only=false`, 182 with the default, `ValueError` on `priority_only=maybe`.

4. **`build_track_hub.py` had no tests.** It is pure logic with no network or file dependencies, and a malformed `trackDb.txt` loads in UCSC as an empty hub with no error, so nothing else would have caught a layout mistake. Fixed: `tests/test_track_hub.py`, 10 tests covering colour assignment, visibility, both strands present per replicate, reverse strand negation, and parent declaration.

5. **`zip()` without `strict=`** at `workflow/scripts/junction_stats.py:80`, pairing consecutive exons. The unequal lengths are intended, so `strict=False` is correct; made explicit and named in a comment.

6. **Caches were not git-ignored.** `.pytest_cache/` and `.ruff_cache/` were untracked and would have entered the first commit. Added to `.gitignore`.

## Passed

- **Every script is reachable.** All 10 scripts under `workflow/scripts/` are invoked from a rule or a Makefile target; no orphans. (`openbis_check.py` was added during this pass and is reached from `make openbis-check`.)
- **Every Makefile target resolves.** `download_all`, `reference_all`, `align_all`, `coverage_all`, `qc_all`, `config/datasets.tsv`, `results/reports/multiqc.html` and `-n --quiet rules` all dry-run clean.
- **The Rmd's column names match what the pipeline produces.** All eight STAR metrics the Rmd reads (`uniquely_mapped_reads_percent`, `percent_of_reads_mapped_to_multiple_loci`, `percent_of_reads_mapped_to_too_many_loci`, `percent_of_reads_unmapped_too_short`, `number_of_input_reads`, `average_mapped_length`, `number_of_splices_total`, `number_of_splices_annotated_sjdb`) were checked against `slug()` applied to the real STAR 2.7 `Log.final.out` labels. All present. Every other file the Rmd reads is a declared output of the rule that feeds it.
- **The R code parses.** `knitr::purl` then `parse()` on the result is clean.
- **The allele convention is verified, not asserted.** The derived K700E genomic allele `chr2:197402110 T>C` matches the ClinVar representation, and a test pins it.

## Remaining gaps

- `openbis_download.py`, `openbis_login.py`, `openbis_resolve_datasets.py` and `openbis_check.py` have no tests. They are network-bound and their pure logic is thin. Testing them needs a pybis fake, which is more scaffolding than the code is worth right now.
- The Rmd is checked for parse and for column names, not executed. It cannot run until there are STAR outputs.
- `results/reports/multiqc.html` is hardcoded in the Makefile while the results directory is config-driven. Harmless today, wrong if `paths.results` ever changes.
- The `literature_gene_signal` join in the Rmd can duplicate rows for a symbol that resolves to more than one locus. The resolver reports those symbols, so it is visible rather than silent.

## Documentation changes

No prose edits were needed. All files were written today under these rules. Verified clean against the vocabulary blacklist (single words, phrases, transitions, extended list) and against em-dash use in prose; no non-ASCII anywhere.

Two documentation files were added rather than edited: `docs/literature/README.md`, indexing the lab slide deck moved in from the repository root, and an rMATS-turbo section in `docs/plan.md` recording the open question rather than a decision.
