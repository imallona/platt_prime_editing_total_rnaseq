.ONESHELL:
SHELL := /bin/bash
.DEFAULT_GOAL := help

CORES ?= 8
JOBS ?= 100
CONDA_BASE ?= $$HOME/miniconda3
CONDA_ENV ?= snakemake
ACTIVATE := source $(CONDA_BASE)/bin/activate && conda activate $(CONDA_ENV)
SMK := snakemake --software-deployment-method conda -s workflow/Snakefile

# Every target runs the first analysis pass only: the four variants the lab
# picked plus all controls, 24 of the 54 libraries. FULL=1 runs all 54.
ifdef FULL
EXTRA := --config priority_only=false
RESOLVE_ALL := --all
endif

POOL_1507 := /BSSE_PLATT/POOL-1507
POOL_1532 := /BSSE_PLATT/POOL-1532

.PHONY: help samples openbis-env openbis-login openbis-check datasets download \
        reference align coverage multiqc qc report prototype all dry euler \
        euler-dry euler-envs dag test clean

help:
	@echo "targets"
	@echo "  make samples        build config/samples.tsv and conditions.tsv from the metadata csv"
	@echo "  make openbis-login  save an openBIS session token, once, interactively"
	@echo "  make openbis-check  probe openBIS: session, pools, datasets, file sizes"
	@echo "  make datasets       resolve openBIS dataset permIds for every library (network)"
	@echo "  make download       fetch fastq from openBIS and merge the topped up libraries"
	@echo "  make reference      fetch genome and annotation, build the first pass STAR index"
	@echo "  make align          STAR two pass alignment, pooled junctions between passes"
	@echo "  make coverage       stranded bigwigs and the UCSC track hub"
	@echo "  make multiqc        FastQC and MultiQC over the current library subset"
	@echo "  make qc             alignment and junction QC report"
	@echo "  make prototype      first pass end to end: 24 libraries, both QC reports"
	@echo "  make all            everything above"
	@echo "  make dry            dry run of all"
	@echo "  make euler          submit through the Euler slurm profile"
	@echo "  make euler-dry      dry run against the Euler profile"
	@echo "  make euler-envs     build the conda environments on a login node, before submitting"
	@echo "  make dag            job counts for all"
	@echo "  make test           pytest suite"
	@echo "  make clean          remove results and logs, keep resources"
	@echo ""
	@echo "  FULL=1 runs all 54 libraries instead of the 24 library first pass"
	@echo "  override with CORES=N JOBS=N"

samples:
	$(ACTIVATE) && python workflow/scripts/build_sample_tables.py \
	    --metadata config/metadata_total_rnaseq.csv \
	    --samples config/samples.tsv \
	    --conditions config/conditions.tsv \
	    --pool-read-length '$(POOL_1507)=125' \
	    --pool-read-length '$(POOL_1532)=150'

# pybis is not in the snakemake env, and the login is interactive so it cannot
# run as a Snakemake rule. The stamp keeps conda from re-solving on every call;
# it is remade only when openbis.yaml changes.
.openbis-env.stamp: workflow/envs/openbis.yaml
	source $(CONDA_BASE)/bin/activate && \
	  if conda env list | grep -qE '^openbis\s'; then \
	    conda env update -n openbis -f $<; \
	  else \
	    conda env create -n openbis -f $<; \
	  fi
	touch $@

openbis-env: .openbis-env.stamp

openbis-login: openbis-env
	source $(CONDA_BASE)/bin/activate && conda activate openbis && \
	  python workflow/scripts/openbis_login.py

# Reachability and credential check, before committing to a full download.
# The script reads config/config.yaml itself.
openbis-check: openbis-env
	source $(CONDA_BASE)/bin/activate && conda activate openbis && \
	  python workflow/scripts/openbis_check.py

datasets: openbis-env
	source $(CONDA_BASE)/bin/activate && conda activate openbis && \
	  python workflow/scripts/openbis_resolve_datasets.py \
	    --samples config/samples.tsv --output config/datasets.tsv $(RESOLVE_ALL)

download:
	$(ACTIVATE) && $(SMK) --cores 4 $(EXTRA) download_all

reference:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) reference_all

align:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) align_all

coverage:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) coverage_all

multiqc:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) results/reports/multiqc.html

qc report:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) qc_all

# The prototype run. FULL is deliberately not honoured here: the point is to
# check the pipeline on the four priority variants and the controls before
# committing compute to all 54 libraries.
prototype:
	$(ACTIVATE) && $(SMK) --cores $(CORES) align_all coverage_all qc_all

all:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA)

dry:
	$(ACTIVATE) && $(SMK) -n --cores $(CORES) $(EXTRA)

euler:
	$(ACTIVATE) && $(SMK) --profile profiles/euler --jobs $(JOBS) $(EXTRA)

euler-dry:
	$(ACTIVATE) && $(SMK) --profile profiles/euler --jobs $(JOBS) $(EXTRA) -n

# Compute nodes reach the internet only through a shared, rate limited proxy, so
# the environments are built once here rather than by the jobs themselves.
euler-envs:
	$(ACTIVATE) && module load eth_proxy && \
	    $(SMK) --profile profiles/euler --conda-create-envs-only $(EXTRA)

dag:
	$(ACTIVATE) && $(SMK) -n --quiet rules $(EXTRA)

test:
	$(ACTIVATE) && pytest tests/ -q

clean:
	rm -rf results logs .snakemake/log
