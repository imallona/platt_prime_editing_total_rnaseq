"""One wide row per edited condition, joined from the result tables. ADR 0036.

Every readout keeps its own NA: an item absent from a source table gets NA
in that source's columns, never 0. The calls that compare against the
control against control contrast use its value as the threshold.
"""

import argparse
import os.path as op
import re
import sys

import pandas as pd

EVENT_CLASSES = ["SE", "A5SS", "A3SS", "MXE", "RI"]
SCREEN_DAYS = [4, 6, 9, 12, 16, 19]
# MSigDB collection by gene set name prefix, as camera writes them.
GENE_SET_PREFIXES = {"gene_sets_h": "HALLMARK_", "gene_sets_go_bp": "GOBP_",
                     "gene_sets_reactome": "REACTOME_"}
COHORT_KIND = "edit against cohort"

FIXED_COLUMNS = (
    ["edit", "residue", "consequence", "editing_gdna_pct", "rna_allele_fraction"]
    + [f"fitness_score_d{day}" for day in SCREEN_DAYS]
    + ["fitness_first_day", "fitness_slope", "fitness_slope_fdr", "fitness_called",
       "fitness_slope_only", "de_up", "de_down", "de_total", "de_called",
       "gene_sets_h", "gene_sets_go_bp", "gene_sets_reactome"]
    + [f"events_{cls.lower()}" for cls in EVENT_CLASSES]
    + ["events_total", "events_called", "a3ss_upstream_share",
       "cryptic_window_upstream", "cryptic_called", "screen_rho", "screen_called",
       "cohort_share_max"])
TRAILING_COLUMNS = [
    "structure_branch_point_a", "structure_pre_mrna_a", "structure_u2_snrna_a",
    "structure_burial_percentile", "cnmf_program", "cnmf_program_label",
    "cnmf_shift", "splicing_dominant_class", "splicing_profile", "category"]


def screen_name(variant):
    """The screen writes a stop as *, the conditions table as ter."""
    return variant.replace("*", "ter")


def cohort_column(label):
    """K666, UVM (Alsafadi) becomes cohort_k666_uvm_alsafadi."""
    slug = re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")
    return f"cohort_{slug}"


def contrast_of(path):
    """The contrast a per contrast table is named after."""
    return re.sub(r"^(edger_dge_results|camera_gsa_results)_", "",
                  op.basename(path)[: -len(".tsv")])


def is_na(value):
    return value is None or pd.isna(value)


def read_items(conditions_path, items=None):
    """Edited conditions, in the order of the conditions table."""
    conditions = pd.read_table(conditions_path, dtype=str)
    duplicated = conditions.loc[conditions["condition_id"].duplicated(),
                                "condition_id"].tolist()
    if duplicated:
        raise ValueError(f"duplicate condition ids: {duplicated}")
    edited = conditions[conditions["group"] == "edited"]
    if items is not None:
        unknown = sorted(set(items) - set(edited["condition_id"]))
        if unknown:
            raise ValueError(f"not edited conditions: {unknown}")
        edited = edited[edited["condition_id"].isin(items)]
    rows = {}
    for record in edited.itertuples(index=False):
        digits = re.search(r"\d+", record.protein_change or "")
        rows[record.condition_id] = {
            "edit": record.condition_id,
            "residue": int(digits.group()) if digits else pd.NA,
            "consequence": record.consequence}
    return rows


def editing_efficiency(samples_path, amplicons_path=None, day="d6",
                       min_aligned=3000):
    """Mean gDNA editing per condition over the libraries without a qc flag.

    With the CRISPResso2 table of the amplicons, a library of an edited
    condition takes the `percent_editing` of its amplicon sample of that day,
    matched on condition and replicate: correct edits over the classified
    reads, none under `min_aligned` aligned reads.
    """
    samples = pd.read_table(samples_path, dtype=str, keep_default_na=False)
    kept = samples[samples["qc_flag"].str.strip() == ""].copy()
    kept["editing_eff"] = pd.to_numeric(kept["editing_eff"]).astype(float)
    if amplicons_path:
        amplicons = pd.read_table(amplicons_path)
        passing = amplicons[
            (amplicons["day"] == day)
            & (amplicons["condition"] != "intergenic")
            & (amplicons["Reference_Reads_aligned_all_amplicons"] >= min_aligned)]
        measured = passing.set_index(["variant", "replicate"])["percent_editing"]
        edited = kept["condition_id"].isin(
            amplicons.loc[amplicons["condition"] != "intergenic", "variant"])
        libraries = kept.loc[edited]
        kept.loc[edited, "editing_eff"] = [
            measured.get(key, float("nan")) for key in
            zip(libraries["condition_id"], libraries["replicate"], strict=True)]
    return kept.groupby("condition_id")["editing_eff"].mean().to_dict()


def allele_fraction(path):
    fractions = pd.read_table(path, dtype={"own_site": str})
    own = fractions[fractions["own_site"].str.lower() == "true"]
    return own.groupby("sample_condition")["alt_fraction"].mean().to_dict()


def fitness(effects_path, rates_path, slope_fdr):
    effects = pd.read_table(effects_path)
    effects["item"] = effects["variant"].map(screen_name)
    effects["depleted"] = effects["depleted"].astype(str).str.upper() == "TRUE"
    rates = pd.read_table(rates_path)
    rates["item"] = rates["variant"].map(screen_name)
    slopes = rates.set_index("item")
    out = {}
    for item, group in effects.groupby("item"):
        by_day = group.set_index("day")
        row = {f"fitness_score_d{day}": by_day["function_score"].get(day, pd.NA)
               for day in SCREEN_DAYS}
        depleted_days = sorted(by_day.index[by_day["depleted"]])
        row["fitness_called"] = bool(depleted_days)
        row["fitness_first_day"] = depleted_days[0] if depleted_days else pd.NA
        slope = slopes["effect"].get(item, pd.NA)
        fdr = slopes["fdr"].get(item, pd.NA)
        row["fitness_slope"] = slope
        row["fitness_slope_fdr"] = fdr
        row["fitness_slope_only"] = (not row["fitness_called"]
                                     and not is_na(fdr) and fdr < slope_fdr)
        out[item] = row
    return out


def de_counts(paths, fdr):
    """Genes at or under the FDR per contrast, split by the sign of the fold
    change, the rule every report counts them by."""
    out = {}
    for path in paths:
        table = pd.read_table(path, usecols=["logFC", "FDR"])
        significant = table[table["FDR"] <= fdr]
        up = int((significant["logFC"] > 0).sum())
        down = int((significant["logFC"] < 0).sum())
        out[contrast_of(path)] = {"de_up": up, "de_down": down,
                                  "de_total": up + down}
    return out


def gene_set_counts(paths, fdr):
    out = {}
    for path in paths:
        table = pd.read_table(path, usecols=["GeneSet", "FDR"])
        significant = table.loc[table["FDR"] <= fdr, "GeneSet"]
        out[contrast_of(path)] = {
            column: int(significant.str.startswith(prefix).sum())
            for column, prefix in GENE_SET_PREFIXES.items()}
    return out


def event_counts(summary_path, read_set):
    summary = pd.read_table(summary_path)
    summary = summary[summary["read_set"] == read_set]
    out = {}
    for contrast, group in summary.groupby("contrast"):
        per_class = group.set_index("event")["n_significant"]
        row = {f"events_{cls.lower()}": per_class.get(cls, pd.NA)
               for cls in EVENT_CLASSES}
        known = [row[f"events_{cls.lower()}"] for cls in EVENT_CLASSES]
        row["events_total"] = (pd.NA if all(is_na(v) for v in known)
                               else int(sum(v for v in known if not is_na(v))))
        out[contrast] = row
    return out


def acceptor_direction(path):
    table = pd.read_table(path)
    out = {}
    for record in table.itertuples(index=False):
        moved = record.upstream + record.downstream
        out[record.contrast] = {
            "a3ss_upstream_share": record.upstream / moved if moved else pd.NA,
            "cryptic_window_upstream": record.window_upstream}
    return out


def concordance(path, gene_set):
    """The call of panel 3c: the matched rho beats every mismatched pairing."""
    pairs = pd.read_table(path)
    pairs = pairs[pairs["gene_set"] == gene_set]
    matched = pairs[pairs["pair"] == "matched"].set_index("screen_edit")["rho"]
    best_mismatch = (pairs[pairs["pair"] == "mismatched"]
                     .groupby("screen_edit")["rho"].max())
    out = {}
    for item, rho in matched.items():
        if item in best_mismatch.index:
            out[item] = {"screen_rho": rho,
                         "screen_called": bool(rho > best_mismatch[item])}
    return out


def cnmf_shift(usage_path, labels_path, subset, control_prefix):
    """The program whose usage moves most against the intergenic controls."""
    usage = pd.read_table(usage_path)
    usage = usage[usage["subset"] == subset]
    labels = pd.read_table(labels_path).set_index("program")["label"]
    wide = usage.pivot_table(index="variant", columns="program",
                             values="mean_usage")
    controls = wide[wide.index.str.startswith(control_prefix)]
    if controls.empty:
        raise ValueError(f"no cnmf variants start with {control_prefix}")
    shifts = wide.sub(controls.mean())
    out = {}
    for variant, row in shifts.iterrows():
        row = row.dropna()
        if row.empty:
            continue
        program = row.abs().idxmax()
        out[screen_name(variant)] = {
            "cnmf_program": program,
            "cnmf_program_label": labels.get(program, pd.NA),
            "cnmf_shift": row[program]}
    return out


def cohort_share(path, event_class, items):
    """Share of each cohort's splicing events the edit also calls, whichever
    side the edit sits on: the measure figure 3i colours."""
    pairs = pd.read_table(path)
    pairs = pairs[(pairs["class"] == event_class) & (pairs["kind"] == COHORT_KIND)]
    out = {item: {} for item in items}
    for record in pairs.itertuples(index=False):
        if record.a in items and record.b not in items:
            item, cohort, cohort_events = record.a, record.b, record.n_b
        elif record.b in items and record.a not in items:
            item, cohort, cohort_events = record.b, record.a, record.n_a
        else:
            continue
        out[item][cohort_column(cohort)] = \
            record.n_shared / cohort_events if cohort_events > 0 else pd.NA
    columns = sorted({column for row in out.values() for column in row})
    for row in out.values():
        values = [row[column] for column in columns if not is_na(row.get(column))]
        row["cohort_share_max"] = max(values) if values else pd.NA
    return out, columns


def structure(path):
    table = pd.read_table(path)
    names = {"branch_point_A": "structure_branch_point_a",
             "pre_mrna_A": "structure_pre_mrna_a",
             "u2_snrna_A": "structure_u2_snrna_a",
             "burial_percentile": "structure_burial_percentile"}
    return {record["condition_id"]: {new: record[old] for old, new in names.items()}
            for record in table.to_dict("records")}


def exceeds(value, threshold):
    if is_na(value) or is_na(threshold):
        return pd.NA
    return bool(value > threshold)


def splicing_profile(row, upstream_cut):
    counts = {cls: row.get(f"events_{cls.lower()}", pd.NA) for cls in EVENT_CLASSES}
    known = {cls: int(n) for cls, n in counts.items() if not is_na(n)}
    if not known or sum(known.values()) == 0:
        return pd.NA, pd.NA
    # Ties fall to the first class in EVENT_CLASSES order.
    dominant = max(EVENT_CLASSES, key=lambda cls: (known.get(cls, -1),
                                                   -EVENT_CLASSES.index(cls)))
    if dominant != "A3SS":
        return dominant, dominant
    share = row.get("a3ss_upstream_share", pd.NA)
    if is_na(share):
        return dominant, "A3SS"
    return dominant, "A3SS upstream" if share > upstream_cut else "A3SS downstream"


def category(row):
    if row["consequence"] == "synonymous":
        return "synonymous"
    flags = [row.get(key, pd.NA) for key in ("fitness_called", "de_called",
                                              "events_called")]
    if any(is_na(flag) for flag in flags):
        return pd.NA
    fitness_called, de_called, events_called = flags
    transcriptome = de_called or events_called
    if fitness_called and transcriptome:
        return "fitness and transcriptome"
    if transcriptome:
        return "transcriptome only"
    if fitness_called:
        return "fitness only"
    return "neither"


def background_value(table, contrast, key, label):
    """The threshold a call is measured against; 0 when the contrast was not run."""
    if contrast in table and not is_na(table[contrast].get(key, pd.NA)):
        return table[contrast][key]
    print(f"{label}: no {contrast} row, calling against 0", file=sys.stderr)
    return 0


def build(args):
    rows = read_items(args.conditions, args.items)
    items = set(rows)
    suffix = args.contrast_suffix

    def per_contrast(table, item):
        return table.get(item + suffix, {})

    gdna = editing_efficiency(args.samples, args.amplicons, args.amplicon_day,
                              args.min_amplicon_reads)
    rna = allele_fraction(args.allele_fraction)
    fit = fitness(args.variant_effects, args.depletion_rates, args.slope_fdr)
    de = de_counts(args.dge, args.fdr)
    sets = gene_set_counts(args.camera, args.gene_set_fdr)
    events = event_counts(args.rmats_summary, args.read_set)
    direction = acceptor_direction(args.acceptor_direction) \
        if args.acceptor_direction else {}
    screen = concordance(args.concordance, args.concordance_gene_set) \
        if args.concordance else {}
    programs = cnmf_shift(args.cnmf_usage, args.cnmf_labels, args.cnmf_subset,
                          args.cnmf_control_prefix) if args.cnmf_usage else {}
    cohorts, cohort_columns = cohort_share(args.cohort_pairs, args.cohort_class,
                                           items) if args.cohort_pairs else \
        ({}, [])
    placement = structure(args.placement) if args.placement else {}

    background = args.background_contrast
    de_cut = background_value(de, background, "de_total", "de_called")
    events_cut = background_value(events, background, "events_total",
                                  "events_called")
    cryptic_cut = background_value(direction, background, "cryptic_window_upstream",
                                   "cryptic_called") if direction else pd.NA

    for item, row in rows.items():
        row["editing_gdna_pct"] = gdna.get(item, pd.NA)
        row["rna_allele_fraction"] = rna.get(item, pd.NA)
        row.update(fit.get(item, {}))
        row.update(per_contrast(de, item))
        row["de_called"] = exceeds(row.get("de_total", pd.NA), de_cut)
        row.update(per_contrast(sets, item))
        row.update(per_contrast(events, item))
        row["events_called"] = exceeds(row.get("events_total", pd.NA), events_cut)
        row.update(per_contrast(direction, item))
        row["cryptic_called"] = exceeds(row.get("cryptic_window_upstream", pd.NA),
                                        cryptic_cut)
        row.update(screen.get(item, {}))
        row.update(cohorts.get(item, {}))
        row.update(placement.get(item, {}))
        row.update(programs.get(item, {}))
        dominant, profile = splicing_profile(row, args.a3ss_upstream_share)
        row["splicing_dominant_class"] = dominant
        row["splicing_profile"] = profile
        row["category"] = category(row)

    columns = FIXED_COLUMNS + cohort_columns + TRAILING_COLUMNS
    table = pd.DataFrame(list(rows.values()), columns=columns)
    return table.astype(object).where(table.notna(), pd.NA)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    add = parser.add_argument
    add("--conditions", required=True)
    add("--samples", required=True)
    add("--allele-fraction", required=True)
    add("--amplicons", default=None,
        help="CRISPResso2 table of the gDNA amplicons, for the gDNA editing")
    add("--amplicon-day", default="d6")
    add("--min-amplicon-reads", type=int, default=3000)
    add("--variant-effects", required=True)
    add("--depletion-rates", required=True)
    add("--dge", nargs="+", required=True)
    add("--camera", nargs="*", default=[],
        help="camera tables; the gene set columns stay NA without them")
    add("--rmats-summary", required=True)
    add("--acceptor-direction", default=None)
    add("--concordance", default=None)
    add("--cnmf-usage", default=None)
    add("--cnmf-labels", default=None)
    add("--cohort-pairs", default=None)
    add("--placement", default=None)
    add("--output", required=True)
    add("--items", default=None,
        help="comma separated subset of the edited conditions")
    add("--contrast-suffix", default="_vs_intergenic")
    add("--background-contrast", default="chr10_vs_chr6a")
    add("--read-set", default="all_reads")
    add("--fdr", type=float, default=0.05)
    add("--gene-set-fdr", type=float, default=0.05)
    add("--slope-fdr", type=float, default=0.05)
    add("--a3ss-upstream-share", type=float, default=0.5)
    add("--concordance-gene-set", default="responsive")
    add("--cnmf-subset", default="all_moi1")
    add("--cnmf-control-prefix", default="inter_")
    add("--cohort-class", default="A3SS")
    args = parser.parse_args(argv)
    args.items = [item for item in args.items.split(",") if item] \
        if args.items else None
    if bool(args.cnmf_usage) != bool(args.cnmf_labels):
        parser.error("--cnmf-usage and --cnmf-labels go together")
    return args


def main(argv=None):
    args = parse_args(argv)
    table = build(args)
    table.to_csv(args.output, sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
