.ONESHELL:
SHELL := /bin/bash
.DEFAULT_GOAL := help

# Local execution: total cores on this machine.
CORES ?= 8

# Cluster execution. --cores does not cap anything once jobs go to Slurm:
# snakemake raises the core limit to maxsize as soon as --jobs is set, and then
# counts each job as one unit whatever its thread count. So the cap is carried
# by a cores_used resource instead, declared as `threads` in the Euler profile
# and budgeted here. At 156 a 12 thread STAR job runs 13 at a time, a single
# core rule 156.
#
# The es_platt share is 208 cores, so this takes 75% of it. Drop it back if
# others in the group are queueing behind this workflow.
EULER_CORES ?= 156

# Concurrently queued jobs. Only a backstop against flooding the scheduler with
# tiny jobs now that cores_used does the real capping, so it is not tied to
# EULER_CORES.
JOBS ?= 64

# Cores for the rules that stay on the login node, which are resolve_datasets
# and rmats_manifest. Passed on the command line, because the profile's
# local-cores is ignored when --cores is also given.
LOCAL_DL ?= 4

# Concurrent openBIS downloads. These are Slurm jobs, so the constraint is the
# openBIS datastore and the link to it rather than one shared machine. 12 is a
# starting point, not a measured limit: raise it and watch whether the transfers
# go faster, lower it if openBIS starts refusing connections. download_dataset
# declares openbis_slots=1, so this is how many run together.
DL_SLOTS ?= 12

# One --resources flag for the whole run. A second one replaces the first rather
# than adding to it, so both budgets live here.
CLUSTER_RES := --resources openbis_slots=$(DL_SLOTS) cores_used=$(EULER_CORES)

# Per rule overrides, for example:
#   make euler SET_RESOURCES="star_pass2:mem_mb_per_cpu=8000 bigwig:runtime=300"
# Use this rather than --default-resources: that flag replaces the profile's
# whole block, silently dropping slurm_account and runtime.
SET_RESOURCES ?=
RES_FLAG := $(if $(SET_RESOURCES),--set-resources $(SET_RESOURCES),)

# EXTRA carries the --config that FULL and RMATS build, so assigning it on the
# command line replaces that config rather than adding to it. To plan without
# submitting, use euler-dry; to add flags, put them in SET_RESOURCES or FORCE.

DRY ?=
DRY_FLAG := $(if $(DRY),-n,)
# Conda base, taken from whatever conda is on PATH. The laptop has miniconda in
# $HOME, Euler has miniforge under /cluster/project, and neither is a safe
# default for the other.
CONDA_EXE_PATH := $(shell command -v conda 2>/dev/null)
CONDA_BASE ?= $(if $(CONDA_EXE_PATH),$(patsubst %/condabin/conda,%,$(patsubst %/bin/conda,%,$(CONDA_EXE_PATH))),$(HOME)/miniconda3)

# The environment already active, unless that is base. Activating a named env
# would be wrong on Euler, where the env is created at a prefix.
#
# SNAKEMAKE_ENV overrides both and is the same variable slurm/02_full_run.sh
# takes, so a target run by hand on a login node needs no more setup than the
# batch script does. Without it, sourcing miniforge's base and calling a make
# target leaves CONDA_PREFIX at the base, and the fallback name does not exist
# on the cluster.
CONDA_ENV ?= $(if $(SNAKEMAKE_ENV),$(SNAKEMAKE_ENV),$(if $(filter-out $(CONDA_BASE),$(CONDA_PREFIX)),$(CONDA_PREFIX),snakemake))

ACTIVATE := source $(CONDA_BASE)/etc/profile.d/conda.sh && conda activate $(CONDA_ENV)
SMK := snakemake --software-deployment-method conda -s workflow/Snakefile
# Group share and conda prefix, derived from the account running make so no
# username is stored in the repository. Override on the command line if needed.
EULER_GROUP ?= platt
EULER_PREFIX ?= /cluster/project/$(EULER_GROUP)/$(USER)
EULER_FILES := --configfile config/config.yaml --configfile config/config.euler.yaml
EULER_CFG := $(EULER_FILES) --conda-prefix $(EULER_PREFIX)/conda-envs

# Snakemake's default rerun triggers include code and params, so editing one
# script or adding one rule parameter marks every downstream job out of date.
# In this workflow that reaches back to STAR: a one line change in a report
# would requeue 28 alignments and the two indices. mtime alone restores the
# make-like behaviour, where only a newer input reruns a job.
#
# The cost is that a real code change no longer reruns anything by itself, so
# name the rules that have to rerun:
#
#   make euler FORCE="collect_junction_stats qc_report"
#
# FORCE reruns the named rules and everything downstream of them, never
# anything upstream, so it cannot reach the alignments either.
TRIGGERS ?= --rerun-triggers mtime
FORCE ?=
FORCE_FLAG := $(if $(strip $(FORCE)),--forcerun $(FORCE),)


# Config overrides. They share one --config, because a second one replaces the
# first rather than adding to it, and --config consumes every token after it so
# it always goes last on a command line. Snakemake merges a nested value into
# the config file recursively, so naming splicing.rmats.enabled leaves the other
# rmats keys alone.
#
# Every target runs the first analysis pass only: the four variants the lab
# picked plus all controls, 24 of the 54 libraries. FULL=1 runs all 54.
# RMATS=0 turns off the differential splicing module, which is on by default.
CONFIG_ARGS :=
ifdef FULL
CONFIG_ARGS += priority_only=false
RESOLVE_ALL := --all
endif
ifeq ($(RMATS),0)
CONFIG_ARGS += 'splicing={"rmats":{"enabled":false}}'
endif
EXTRA := $(if $(CONFIG_ARGS),--config $(CONFIG_ARGS),)

POOL_1507 := /BSSE_PLATT/POOL-1507
POOL_1532 := /BSSE_PLATT/POOL-1532

.PHONY: help samples openbis-env openbis-login openbis-check datasets download \
        reference align coverage igv serve-hub deploy-hub multiqc qc report expression \
        splicing sashimi \
        prototype euler-prototype \
        euler-download euler-download-prototype euler-download-verify \
        publish all dry euler test-integration \
        slurm-dry euler-dry euler-unlock euler-envs euler-probe array-check dag \
        test clean

help:
	@echo "targets"
	@echo "  make samples        regenerate the sample tables after editing the metadata csv"
	@echo "  make openbis-login  save an openBIS session token, once, interactively"
	@echo "  make openbis-check  probe openBIS: session, pools, datasets, file sizes"
	@echo "  make datasets       resolve openBIS dataset permIds for every library (network)"
	@echo "  make download       fetch fastq from openBIS and merge the topped up libraries"
	@echo "  make reference      fetch genome and annotation, build the first pass STAR index"
	@echo "  make align          STAR two pass alignment, pooled junctions between passes"
	@echo "  make coverage       stranded bigwigs and the UCSC track hub"
	@echo "  make igv            BAMs sliced to the literature loci, for browsing"
	@echo "  make serve-hub      serve results/ over http for a local track hub check"
	@echo "  make deploy-hub     rsync the hub and its bigwigs to the web host in config.yaml"
	@echo "  make multiqc        FastQC and MultiQC over the current library subset"
	@echo "  make qc             alignment and junction QC report"
	@echo "  make prototype      one variant against one control, 6 libraries, locally"
	@echo "  make euler-prototype  the same 6 libraries on the cluster"
	@echo "  make euler-download-prototype  fetch just the prototype fastq"
	@echo "  make euler-download   fetch every fastq for the current subset"
	@echo "  make euler-download-verify  re-check downloaded sizes against openBIS"
	@echo "  make publish        copy results from scratch to project storage (Euler)"
	@echo "  make all            everything above"
	@echo "  make dry            plan locally, printing every shell command"
	@echo "  make expression     edgeR differential expression and the integration report"
	@echo "  make splicing       rMATS and its reports"
	@echo "  make sashimi        sashimi figures of the rMATS calls"
	@echo "  make euler          submit through the Euler slurm profile"
	@echo "  make array-check    verify the slurm plugin dispatches array tasks correctly"
	@echo "  make slurm-dry      plan through the Euler profile, on the cluster"
	@echo "  make euler-unlock   clear the lock a killed run left behind"
	@echo "                      needs the env: conda activate <prefix>, or"
	@echo "                      SNAKEMAKE_ENV=<prefix> make euler-unlock"
	@echo "  make euler-envs     build the conda environments on a login node, before submitting"
	@echo "  make euler-probe    submit one trivial job and report its partition, cores, memory"
	@echo "  make dag            job counts for all"
	@echo "  make test           pytest suite, without the integration test"
	@echo "  make test-integration  end to end run on a synthetic genome, needs STAR"
	@echo "  make clean          remove results and logs, keep resources"
	@echo ""
	@echo "  FULL=1 runs all 54 libraries instead of the 24 library first pass"
	@echo "  TARGETS=\"a b\" builds those targets instead of everything"
	@echo "  RMATS=0 turns off rMATS differential splicing, on by default"
	@echo "  EULER_CORES=N budget for the cores_used resource (default 156, share is 208)"
	@echo "  JOBS=N caps concurrently queued jobs (default 64)"
	@echo "  SET_RESOURCES=\"rule:key=value ...\" overrides resources per rule"
	@echo "  DL_SLOTS=N concurrent openBIS downloads (default 12, they are cluster jobs)"
	@echo "  DRY=1 makes any euler-download target a dry run"
	@echo "  FORCE=\"rule ...\" reruns those rules and everything downstream"
	@echo "  TRIGGERS=... rerun triggers; mtime by default, so editing a script"
	@echo "               does not requeue the alignments. Use FORCE instead."
	@echo "  override with CORES=N JOBS=N"
	@echo ""
	@echo "whole thing on Euler, in this order"
	@echo "  make openbis-login             once, interactive, saves a session token"
	@echo "  make datasets                  resolve openBIS permIds (network, login node)"
	@echo "  make euler-download            fetch the fastq; the long pole, start it first"
	@echo "  make euler                     align, coverage, QC, rMATS, reports"
	@echo ""
	@echo "  euler-download is optional: make euler fetches whatever is missing."
	@echo "  Running it first only lets the download finish while you do other work."
	@echo "  Both default to the 24 library first pass; add FULL=1 for all 54."
	@echo "  One at a time. Snakemake locks the working directory, so a second"
	@echo "  invocation refuses to start while the first is running."

# Maintenance only. config/samples.tsv and config/conditions.tsv are committed
# and are read while the Snakefile is parsed, so no rule can produce them. Run
# this after editing the metadata csv and commit the result; `make test` fails
# if the committed tables no longer match.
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

igv:
	$(ACTIVATE) && $(SMK) --cores $(CORES) igv_all $(EXTRA)

# The web root is results/, not results/hub/: bigDataUrl walks out of the hub
# directory into its sibling coverage/. UCSC needs a URL it can reach itself, so
# this is for reading the hub with a local browser or a mirror, not for
# genome.ucsc.edu. HUB_PORT overrides the port.
HUB_PORT ?= 8000
serve-hub:
	@test -f results/hub/hub.txt || { echo "no results/hub/hub.txt; run make coverage"; exit 1; }
	@echo "hub at http://localhost:$(HUB_PORT)/hub/hub.txt"
	cd results && python -m http.server $(HUB_PORT)

# hub/ and coverage/ go together and keep their relative position, because the
# bigDataUrl entries walk from one into the other. docs/track_hub.md has the
# server settings the bigwigs need.
deploy-hub:
	$(ACTIVATE) && python -c "import yaml;c=yaml.safe_load(open('config/config.yaml'))['hub'];print(c['rsync_target']);print(c['base_url'])" \
	  | { read TARGET; read URL; \
	      test -n "$$TARGET" || { echo "set hub.rsync_target in config/config.yaml"; exit 1; }; \
	      test -f results/hub/hub.txt || { echo "no results/hub/hub.txt; run make coverage"; exit 1; }; \
	      rsync -a --info=progress2 results/hub/ $$TARGET/hub/; \
	      rsync -a --info=progress2 results/coverage/ $$TARGET/coverage/; \
	      echo "give UCSC: $$URL/hub/hub.txt"; }

multiqc:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) results/reports/multiqc.html

qc report:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) qc_all

splicing:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) splicing_all

sashimi:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) sashimi_all

expression:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA) expression_all

# The prototype: one variant against one control, six libraries. Enough to see
# whether the K700E cryptic acceptor signal appears at all, at about a quarter
# of the compute of the priority subset. FULL is deliberately not honoured.
PROTOTYPE_CONDITIONS ?= K700E,chr10
# --config consumes every token after it, so it always goes last on a command
# line, after the targets.
PROTOTYPE_CFG := --config only_conditions='$(PROTOTYPE_CONDITIONS)'

# Empty widens euler-download-verify from the prototype to the current subset.
VERIFY_SCOPE ?= $(PROTOTYPE_CFG)

prototype:
	$(ACTIVATE) && $(SMK) --cores $(CORES) align_all coverage_all qc_all $(PROTOTYPE_CFG)

# Downloads are submitted to Slurm like everything else, so these carry the
# profile. Without it Snakemake has no executor and runs every job locally,
# which is what put dozens of openBIS transfers on the login node.
# LOCAL_DL is how many datasets are fetched at once, on the login node. Each one
# is a Python process holding pybis and pandas, around 250 MB resident, and the
# login node is shared with everyone else's editing and compiling. Six is polite
# and still saturates a normal link; the transfer is bandwidth bound well before
# it is concurrency bound, so raising this mostly buys memory pressure.


euler-download:
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    $(EXTRA) $(RES_FLAG) $(DRY_FLAG) download_all $(CLUSTER_RES)

euler-download-prototype:
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    $(RES_FLAG) $(DRY_FLAG) download_all $(CLUSTER_RES) $(PROTOTYPE_CFG)

# A plain rerun of the targets above stops at the manifests and never looks at
# the files. --forcerun makes every job run already_complete(), which compares
# each file against the size openBIS reports and refetches only the bad ones.
euler-download-verify:
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    --forcerun download_dataset \
	    $(RES_FLAG) $(DRY_FLAG) download_all $(CLUSTER_RES) $(VERIFY_SCOPE)

euler-prototype:
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    align_all coverage_all qc_all $(RES_FLAG) $(CLUSTER_RES) $(EXTRA) \
	    $(PROTOTYPE_CFG)

all:
	$(ACTIVATE) && $(SMK) --cores $(CORES) $(EXTRA)

# Plan locally. No profile, so the slurm executor plugin is not needed, and -p
# formats every shell command: a params entry renamed without its shell block
# fails here rather than on the cluster.
dry:
	$(ACTIVATE) && $(SMK) -n -p --cores $(CORES) $(TARGETS) $(EXTRA)

# The profile asks for array submission, and the released plugin misdispatches
# array tasks without saying so, so this runs before every submission.
array-check:
	$(ACTIVATE) && python workflow/scripts/check_array_dispatch.py

# TARGETS names what to build, empty for everything. EXTRA is not the place for
# it: EXTRA carries the --config that FULL and RMATS build, and assigning it on
# the command line would replace that and plan the wrong library set.
#
# It expands before --config and --resources. Those take one or more values and
# read any following token that does not start with a dash as another value, so
# a target after them is swallowed; tests/test_makefile_commands.py checks it.
TARGETS ?=

euler: array-check
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    $(TARGETS) $(TRIGGERS) $(FORCE_FLAG) $(EXTRA) $(RES_FLAG) $(CLUSTER_RES)

# Plan the way a submitted run would, through the Euler profile. Needs the slurm
# executor plugin, since the profile names it, and a writable EULER_PREFIX,
# since --conda-prefix is created eagerly. `make dry` needs neither.
slurm-dry:
	$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) \
	    --jobs $(JOBS) --cores $(EULER_CORES) --local-cores $(LOCAL_DL) \
	    $(TARGETS) $(TRIGGERS) $(FORCE_FLAG) $(EXTRA) $(RES_FLAG) $(CLUSTER_RES) -n

# The name the slurm scripts and docs used before slurm-dry existed.
euler-dry: slurm-dry

# A run killed rather than stopped leaves its lock, and the next one refuses to
# start. Only run this when nothing of yours is in squeue. No profile, so the
# executor plugin is not needed to clear a lock.
euler-unlock:
	$(ACTIVATE) && $(SMK) $(EULER_FILES) --unlock

# Compute nodes reach the internet only through a shared, rate limited proxy, so
# the environments are built once here rather than by the jobs themselves.
# Optional. Any run builds its environments on the login node before submitting
# anything, because snakemake creates them while postprocessing the DAG in the
# driver process. This target only front-loads that, so a broken environment
# file surfaces before a queue full of jobs depends on it.
#
# The Euler profile is deliberately left out: --conda-create-envs-only skips
# execute_workflow, so execution_settings stays None, and with a remote executor
# the DAG postprocess dereferences it and dies. Environment creation needs no
# executor.
euler-envs:
	$(ACTIVATE) && module load eth_proxy && \
	    $(SMK) $(EULER_CFG) --conda-frontend mamba --cores 1 \
	    --conda-create-envs-only $(EXTRA)

# Copy the outputs worth keeping from personal scratch, which is purged after 15
# days, to project storage, which is backed up. The fastq stay in openBIS and are
# not copied; the merged BAMs carry their unmapped reads and stand in for them.
publish:
	$(ACTIVATE) && python -c "import yaml;print(yaml.safe_load(open('config/config.euler.yaml'))['publish_dir'])" \
	  | { read DEST; \
	      RES=$$(python -c "import yaml;print(yaml.safe_load(open('config/config.euler.yaml'))['paths']['results'])"); \
	      LOGS=$$(python -c "import yaml;print(yaml.safe_load(open('config/config.euler.yaml'))['paths']['logs'])"); \
	      mkdir -p $$DEST; \
	      rsync -a --info=progress2 $$RES/coverage/ $$DEST/coverage/; \
	      rsync -a --info=progress2 $$RES/reports/ $$DEST/reports/; \
	      rsync -a --info=progress2 $$RES/qc/ $$DEST/qc/; \
	      rsync -a $$RES/hub/ $$DEST/hub/; \
	      rsync -a --info=progress2 $$RES/align/merged/ $$DEST/align/merged/; \
	      rsync -a --info=progress2 $$RES/igv/ $$DEST/igv/; \
	      rsync -a $$RES/align/pooled_junctions.summary.tsv $$DEST/; \
	      rsync -a $$RES/fastq/ $$DEST/merged_from/ 2>/dev/null || true; \
	      rsync -a $$LOGS/ $$DEST/logs/; \
	      echo "published to $$DEST"; }

# One trivial job through the Euler profile, to see which partition the SLURM
# plugin actually submits to and whether cores, memory and $TMPDIR arrive.

PROBE_OUT := /cluster/scratch/$(USER)/sf3b1/results/probe/slurm_probe.txt

# One trivial job through the Euler profile. The leading '-' lets the diagnosis
# run even when the job fails, which is the case worth diagnosing.
#
# -f forces the rule. Without it an existing report makes snakemake do nothing
# and the cat below prints an old run as if it were this one, which is the
# opposite of what a probe is for.
euler-probe:
	-$(ACTIVATE) && $(SMK) --profile profiles/euler $(EULER_CFG) --jobs 1 -f \
	    --slurm-keep-successful-logs -p $(PROBE_OUT)
	@echo
	@echo "=================== probe report ==================="
	@if [ -f $(PROBE_OUT) ]; then \
	    echo "written $$(stat -c %y $(PROBE_OUT) 2>/dev/null)"; \
	    echo; cat $(PROBE_OUT); \
	  else echo "no report: the job did not produce output"; fi
	@echo
	@echo "=================== slurm accounting ==================="
	@sacct -X --starttime=now-30minutes \
	   --format=JobID,JobName%22,Partition%18,State,Elapsed,AllocCPUS,ReqMem,ExitCode 2>/dev/null \
	   || echo "sacct unavailable"
	@echo
	@echo "=================== slurm job logs ==================="
	@find .snakemake/slurm_logs -name '*.log' -mmin -30 2>/dev/null \
	   | while read -r f; do echo "--- $$f"; tail -30 "$$f"; done \
	   || echo "no slurm logs under .snakemake/slurm_logs"
	@echo
	@echo "If the job never started, it is queued. Check from another shell:"
	@echo "  squeue -u $(USER) -o \"%.12i %.24j %.18P %.9T %.10M %R\""

dag:
	$(ACTIVATE) && $(SMK) -n --quiet rules $(EXTRA)

test:
	$(ACTIVATE) && pytest tests/ -q -m "not integration"

# The end to end run on a synthetic genome. Needs STAR and samtools on PATH,
# which the default env does not carry, so it is not part of `make test`.
test-integration:
	$(ACTIVATE) && pytest tests/ -q -m integration

clean:
	rm -rf results logs .snakemake/log
