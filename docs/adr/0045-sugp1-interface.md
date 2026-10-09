# ADR 0045: Edits against the predicted SF3B1-SUGP1 interface

Status: accepted
Date: 2026-10-09

## Context

SUGP1 is the one splicing regulator whose bulk logFC follows the splicing-led MOFA factor (ADR 0044). Zhang et al. 2023 (Genes Dev 37:968, PMID 37977822) model the SF3B1-SUGP1 complex with AlphaFold-Multimer and show that hotspot and interface mutations weaken the interaction and reproduce the cryptic 3' splice sites of the SF3B1 hotspot mutants. The model is on ModelArchive as ma-cojyq: SF3B1 residues 453 to 1304 in UniProt numbering, and SUGP1.

## Decision

- `structure.entries` pins ma-cojyq by the checksum of the decompressed file, fetched by `fetch_pdb_entry` like the PDB entries.
- `sf3b1_sugp1_interface.py`, rule `sf3b1_sugp1_interface`: least heavy atom distance from every SF3B1 residue to SUGP1, the nearest SUGP1 residue and the pLDDT; one row per residue and one per edit. Contact is at most 4 A and neighbouring 4 to 6 A (`structure.sugp1`), the second being the paper's term. The run fails when an edit's wild type differs from the model or when a contact the paper reports (K700, H662, K741, R739, R775, Q778) is beyond the contact distance.
- `mofa.html`, section SUGP1: cryptic upstream A3SS events, the splicing-led factor score and SUGP1 logFC against the distance; Spearman over the modelled missense edits against the distance to SUGP1 and to the pre-mRNA; the events inside the SUGP1 gene.
- `mofa_report` declares this table and the all-days cNMF usage as inputs when their arm is on, so one run builds them before the report.

## Consequences

One small download and a rule of seconds. Three edits before residue 453 have no distance.

Limits: the complex is a prediction made without RNA; a contact does not measure binding; 12 missense edits; the SUGP1 and pre-mRNA distances are correlated (rho 0.49). On the 2026-09-29 tables: 37 SF3B1 residues in contact; N626D, K700E, R739G and K741E in contact, W658C and K666R neighbouring; distance against cryptic upstream A3SS rho = -0.79, against the pre-mRNA distance -0.47.
