# openBIS

Server `https://openbis-gfb.ethz.ch`. Access is requested from vincenzo.capece@id.ethz.ch. Lab instructions, using obis, are on the D-BSSE wiki: https://wiki-bsse.ethz.ch/spaces/DBSSEPlatt/pages/478363855/MG+-+NGS+How+to+download+OpenBis+data

## Identifier levels

openBIS identifiers say what kind of object they name by how many levels they have.

- `/SPACE/PROJECT/EXPERIMENT`, for example `/BSSE_PLATT/PLATT/P3718_MELANIE`. This is the experiment, and it is what obis searches with `-experiment`. Every RAW_DATA dataset for this project sits here.
- `/SPACE/CODE`, for example `/BSSE_PLATT/POOL-1507`. Two levels, so a sample (object) at space level rather than an experiment.

The metadata csv column headers are the second kind. They are sequencing pools recorded as sample objects, not experiments, which is why filtering datasets on the experiment identifier finds nothing for them.

## This project

Experiment `/BSSE_PLATT/PLATT/P3718_MELANIE`. Libraries are samples named `/BSSE_PLATT/GFB-<n>`, carrying `sample_name` (the facility name in the metadata), the i5 and i7 indices, the kit, and `total_reads`.

Pools are samples of type `POOL` with the libraries as children:

- `/BSSE_PLATT/POOL-1507`, `pool_name` Pool_P3718-Melanie, 54 children, `percentage_lane` 100
- `/BSSE_PLATT/POOL-1532`, `pool_name` Pool3_P3718_Melanie, 8 children, `percentage_lane` 30, notes "pool of 8 libraries"

A library names its pools in `parents`, which is where the metadata's pool columns come from.

## Datasets and the pool

Nothing on a dataset names the pool. A dataset's experiment is `P3718_MELANIE` for every pool, and its sample is the library. One dataset is one run and one lane, holding two fastq plus FastQC output, so the fastq filter is what reduces it to two files.

The run is in the filename: `GFB-73247_2545619123_1_MG-B1-d6-B1-r1_S1_L001_R1_001.fastq.gz` is library GFB-73247, run 2545619123, lane 1. Runs map to pools:

- POOL-1507: runs 2545574033, 254558165, 2545619123, 2547432795, so 4 runs by 2 lanes, 8 datasets per library
- POOL-1532: run 2545638340, 2 more datasets for each of its 8 libraries

`openbis_resolve_datasets.py` derives that mapping rather than hardcoding it, and checks the per library read totals against `Total_PF_clusters`. All 24 priority libraries match exactly.

## Why pybis rather than obis

The lab documentation uses obis, which needs an initialised data directory, a saved csv, and a hand edit of that csv to drop unwanted rows. None of that fits a Snakemake rule. `workflow/scripts/openbis_*.py` call pybis directly and derive the file list from `config/samples.tsv` instead.

## Sessions

`openbis_login.py` saves a token under `~/.pybis/<host>.token`. Two things about it:

Constructing `Openbis(url)` does not load that token. It has to be applied with `set_token`, which is what `connect()` does.

`logout()` invalidates the token for every later run. `disconnect()` only logs out when this process created the session, so a session reached through the saved token is left open.
