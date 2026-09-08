# openBIS

The fastq come from an openBIS instance. `make openbis-login` stores a session token that batch jobs read without logging in again. `make datasets` resolves the libraries in `config/metadata_total_rnaseq.csv` to openBIS datasets and writes `config/datasets.tsv`; one dataset is one run and one lane, holding two fastq. The scripts under `workflow/scripts/openbis_*.py` use pybis directly, because the lab's obis workflow needs an initialised data directory and a hand edited csv, which does not fit a Snakemake rule.

All 54 libraries were sequenced in the first pool over four runs and two lanes, so eight datasets per library. Eight libraries were topped up in a second pool at 150 bp rather than 125 bp, which adds two datasets each. Nothing on a dataset names its pool, so `openbis_resolve_datasets.py` derives the run to pool mapping from the fastq filenames and checks the per library read totals against the facility's cluster counts.
