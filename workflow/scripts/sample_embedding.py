"""Every sample on the splicing events this project's edits move. ADR 0035.

Each TCGA tumour, uveal tumour, CLL sample and prime editing library is one vector of
PSI deviations over a shared event universe: the events any edit calls, minus
the control against control calls, that SplAdder also quantifies. Deviation
is PSI minus the median of the source's own wild type samples per event,
divided by their standard deviation with a floor.

Events are matched on exact splice site coordinates after liftover. rMATS and
the SplAdder segments share 0-based starts and 1-based ends on both strands;
the uveal acceptors on the minus strand sit one base below and are shifted.
Every convention is re-measured at run time against the tested rMATS events.

Outputs: an uncentred PCA fitted on every sample, on the tumours and on the
prime editing libraries; per sample and edit the rank correlation and the cosine to the
edit's mean vector and a signature score over the edit's called events; and
per TCGA mutation group and edit the AUC of carriers against wild type with a
label permutation null and a sign flip null. A guard that fails stops the run
and every guard writes a row to the checks table.
"""

import argparse
import csv
import gzip
import math
import re
from collections import defaultdict

import numpy as np
import pandas as pd

import rmats_tables as rt

CLASSES = ["A3SS", "A5SS", "SE", "RI"]
JOINT = "joint"
FITS = ["joint", "tumours", "edits"]
SIGNATURE = "signature score"
COSINE = "cosine to edit"
SPEARMAN = "rank correlation to edit"
STATISTICS = [SIGNATURE, COSINE, SPEARMAN]

OURS = "prime editing"
TCGA = "TCGA"
UVEAL = "UVM (Alsafadi)"
CLL = "CLL (Tang)"
HAP1 = "prime editing"

WILD_TYPE = "wild type"
CARRIER = "carrier"
OTHER = "other SF3B1"
EDIT = "edit"
CONTROL = "control"
BASELINE_STATUSES = {WILD_TYPE, CONTROL}

CLL_CLASSES = {"alternative 3' SS": "A3SS", "alternative 5' SS": "A5SS",
               "exon_skipping": "SE", "intron retention": "RI"}
TUMOUR_CODES = {f"{code:02d}" for code in range(1, 10)}

SAMPLE_COLUMNS = ["sample_id", "source", "cohort", "patient", "status", "change",
                  "residue", "group"]
EVENT_COLUMNS = ["class", "key", "gene", "spladder_event", "share_ours", "share_tcga",
                 "kept", "n_edits", "edits"]
SIGNATURE_COLUMNS = ["class", "key", "edit", "delta_psi"]
EMBEDDING_COLUMNS = ["class", "fit", "sample_id", "in_fit", "fraction_quantified",
                     "pc1", "pc2", "pc3"]
VARIANCE_COLUMNS = ["class", "fit", "pc", "variance_fraction", "n_samples",
                    "n_events"]
LOADING_COLUMNS = ["class", "fit", "key", "pc", "loading"]
SCORE_COLUMNS = ["class", "statistic", "sample_id", "edit", "score", "n_events"]
TEST_COLUMNS = ["class", "statistic", "cohort", "grouping", "change", "edit",
                "n_carriers", "n_wild_type",
                "n_events", "auc", "p_mann_whitney", "p_label_permutation",
                "null_label_q95", "p_sign_flip", "null_sign_q95"]
CHECK_COLUMNS = ["check", "class", "source", "value", "threshold", "passed"]


# Event keys


def key_strings(klass, chrom, strand, sites):
    parts = [pd.Series(klass, index=chrom.index), chrom.astype(str),
             strand.astype(str)] + [s.astype(int).astype(str) for s in sites]
    return pd.Series([":".join(v) for v in zip(*parts, strict=True)],
                     index=chrom.index)


def representative(table, klass):
    """One row per class key.

    Two rMATS events share a class key when only a flanking exon differs. The
    row with the most control reads stands for the key, ties broken on the full
    rMATS coordinates, so every contrast picks the same row.
    """
    counts = pd.Series(0, index=table.index, dtype=float)
    for column in ("IJC_SAMPLE_2", "SJC_SAMPLE_2"):
        counts += table[column].astype(str).map(
            lambda v: sum(float(x) for x in v.split(",") if x not in ("", "NA")))
    ordered = table.assign(key=rmats_keys(table, klass), control_reads=counts,
                           full_key=rt.event_key(table))
    ordered = ordered.sort_values(["key", "control_reads", "full_key"],
                                  ascending=[True, False, True])
    return ordered.drop_duplicates("key").drop(columns=["control_reads", "full_key"])


def rmats_keys(table, klass):
    """The class key of every row of one MATS table.

    Competing acceptors are exon starts on the plus strand and exon ends on the
    minus strand, donors the other way round. A skipped exon carries the exon
    and the two flanking boundaries, a retained intron the intron alone.
    """
    plus = table["strand"] == "+"
    if klass == "A3SS":
        a = table["longExonStart_0base"].where(plus, table["longExonEnd"])
        b = table["shortES"].where(plus, table["shortEE"])
        sites = [np.minimum(a, b), np.maximum(a, b)]
    elif klass == "A5SS":
        a = table["longExonEnd"].where(plus, table["longExonStart_0base"])
        b = table["shortEE"].where(plus, table["shortES"])
        sites = [np.minimum(a, b), np.maximum(a, b)]
    elif klass == "SE":
        sites = [table["upstreamEE"], table["exonStart_0base"], table["exonEnd"],
                 table["downstreamES"]]
    elif klass == "RI":
        sites = [table["upstreamEE"], table["downstreamES"]]
    else:
        raise ValueError(f"no key rule for {klass}")
    return key_strings(klass, table["chr"], table["strand"], sites)


def shifted(keys, offset):
    """The same keys with every site moved by offset, for the offset guard."""
    out = []
    for key in keys:
        parts = key.split(":")
        head, sites = parts[:3], [str(int(s) + offset) for s in parts[3:]]
        out.append(":".join(head + sites))
    return out


def strandless(key):
    parts = key.split(":")
    return ":".join(parts[:2] + parts[3:])


def spladder_keys(catalogue, lifted_bed):
    """One key per SplAdder event whose six boundaries lifted to one contig
    and strand, in order, with the shape the class is read with."""
    bed = pd.read_table(lifted_bed, header=None,
                        names=["chrom", "start", "end", "name", "score", "strand"])
    parts = bed["name"].str.rsplit("|", n=1, expand=True)
    bed["event"], bed["index"] = parts[0], parts[1].astype(int)
    wide = bed.pivot_table(index="event", columns="index", values="end",
                           aggfunc="first")
    contigs = bed.groupby("event")["chrom"].nunique()
    strands = bed.groupby("event")["strand"].nunique()
    complete = wide.dropna()
    complete = complete[(contigs.reindex(complete.index) == 1)
                        & (strands.reindex(complete.index) == 1)]
    chrom = bed.groupby("event")["chrom"].first().reindex(complete.index)
    table = catalogue.set_index("event").reindex(complete.index)
    frame = complete.astype(int)
    frame.columns = ["start_0", "end_0", "start_1", "end_1", "start_2", "end_2"]
    ordered = (frame["start_0"] < frame["end_0"]) & (frame["end_0"] <= frame["start_1"]) \
        & (frame["start_1"] < frame["end_1"]) & (frame["end_1"] <= frame["start_2"]) \
        & (frame["start_2"] < frame["end_2"])
    frame = frame[ordered]
    table = table.loc[frame.index]
    chrom = chrom.loc[frame.index]
    rows = []
    for klass, sub in frame.groupby(table["class"]):
        strand = table.loc[sub.index, "strand"]
        touches_first = sub["end_0"] == sub["start_1"]
        touches_last = sub["end_1"] == sub["start_2"]
        if klass in ("A3SS", "A5SS"):
            shape = touches_first != touches_last
            sites = [sub["start_1"], sub["end_1"]]
        elif klass == "SE":
            shape = ~touches_first & ~touches_last
            sites = [sub["end_0"], sub["start_1"], sub["end_1"], sub["start_2"]]
        else:
            shape = touches_first & touches_last
            sites = [sub["end_0"], sub["start_2"]]
        keys = key_strings(klass, chrom.loc[sub.index], strand, sites)[shape]
        rows.append(pd.DataFrame({"event": keys.index, "class": klass,
                                  "key": keys.values,
                                  "gene": table.loc[keys.index, "gene"].values}))
    out = pd.concat(rows, ignore_index=True)
    lifted = len(out)
    out = out.drop_duplicates("key")
    print(f"SplAdder catalogue: {lifted} of {len(catalogue)} events lifted whole, "
          f"{lifted - len(out)} sharing a key with another")
    return out


# This project


def read_contrasts(path, background):
    """Test and control libraries per edit, and the shared control set."""
    table = pd.read_table(path)
    edits, controls = {}, None
    for contrast, rows in table.groupby("contrast", sort=True):
        test = rows.loc[rows["role"] == "test", "sample_id"].tolist()
        control = rows.loc[rows["role"] == "control", "sample_id"].tolist()
        if contrast == background:
            continue
        edits[contrast.split("_vs_")[0]] = (contrast, test)
        if controls is None:
            controls = control
        elif controls != control:
            raise SystemExit(f"{contrast} has its own control libraries; every "
                             "edit is expected against the same pool")
    if not edits or controls is None:
        raise SystemExit(f"no edit contrast with controls in {path}")
    return edits, controls


def split_psi(column):
    return [np.nan if v in ("NA", "") else float(v) for v in str(column).split(",")]


def our_calls(paths, thresholds, keys_filter, background):
    """Called keys per class and edit, the tested keys, and the signed dPSI."""
    called = defaultdict(lambda: defaultdict(dict))
    tested = defaultdict(set)
    for path in paths:
        parsed = rt.parse_path(path)
        klass = parsed["event"]
        if klass not in CLASSES:
            continue
        table = representative(rt.read_mats(path), klass)
        edit = parsed["contrast"].split("_vs_")[0] \
            if parsed["contrast"] != background else background
        hits = rt.called(table, thresholds["fdr"], thresholds["min_delta_psi"],
                         thresholds["min_reads"], keys_filter)
        tested[klass] |= set(table["key"])
        for key, delta in zip(hits["key"], hits["IncLevelDifference"], strict=True):
            called[klass][edit][key] = float(delta)
    return called, tested


def our_psi(paths, universe, edits, controls, background):
    """PSI per library over the universe, from the IncLevel columns.

    The control libraries appear in every contrast; the largest gap between
    their PSI values across contrasts is returned for the checks table.
    """
    frames = {klass: {} for klass in CLASSES}
    control_gap = 0.0
    for path in paths:
        parsed = rt.parse_path(path)
        klass, contrast = parsed["event"], parsed["contrast"]
        if klass not in CLASSES or contrast == background:
            continue
        edit = contrast.split("_vs_")[0]
        table = representative(rt.read_mats(path), klass)
        table = table[table["key"].isin(universe[klass])]
        test_libs = edits[edit][1]
        for key, inc1, inc2 in zip(table["key"], table["IncLevel1"],
                                   table["IncLevel2"], strict=True):
            test_values, control_values = split_psi(inc1), split_psi(inc2)
            if len(test_values) != len(test_libs) or len(control_values) != len(controls):
                raise SystemExit(f"{path}: replicate count differs from contrasts.tsv")
            row = frames[klass].setdefault(key, {})
            row.update(zip(test_libs, test_values, strict=True))
            for library, value in zip(controls, control_values, strict=True):
                if library in row:
                    control_gap = max(control_gap, psi_gap(row[library], value))
                row.setdefault(library, value)
    out = {klass: pd.DataFrame.from_dict(rows, orient="index")
           for klass, rows in frames.items() if rows}
    return out, control_gap


def psi_gap(first, second):
    """Absolute difference, with one missing value counted as a full gap."""
    if np.isnan(first) and np.isnan(second):
        return 0.0
    if np.isnan(first) or np.isnan(second):
        return 1.0
    return abs(first - second)


# TCGA


def barcode_fields(column):
    return column.split(".")[0].split("-")


def tcga_sample_table(columns, cohort, calls, residues):
    """One tumour sample per patient, with the patient's SF3B1 status.

    Normals are dropped by the sample type code; a patient with several tumour
    samples keeps the lowest code, then the first barcode. Absent from the
    mutation catalogue is wild type; a single missense call is a carrier of
    that change, at any residue when residues is empty; a truncation or a
    second call is other SF3B1.
    """
    rows = []
    for column in columns:
        fields = barcode_fields(column)
        if len(fields) < 4 or fields[0] != "TCGA":
            continue
        code = fields[3][:2]
        if code not in TUMOUR_CODES:
            continue
        rows.append({"column": column, "sample_id": "-".join(fields[:4]),
                     "patient": "-".join(fields[:3]), "code": code})
    table = pd.DataFrame(rows, columns=["column", "sample_id", "patient", "code"])
    duplicates = 0
    if not table.empty:
        table = table.sort_values(["patient", "code", "sample_id"])
        duplicates = int(table.duplicated("patient").sum())
        table = table.drop_duplicates("patient")
    status = {}
    for _, call in calls[calls["cohort"] == cohort].iterrows():
        patient = call["patient"]
        wanted = not residues or str(call["position"]) in residues
        missense = str(call["variant_classification"]) == "Missense_Mutation"
        if bool(call["single_mutator"]) and missense and wanted:
            status[patient] = (CARRIER, protein_change(call))
        elif patient not in status or status[patient][0] != CARRIER:
            status[patient] = (OTHER, "")
    table["status"] = [status.get(p, (WILD_TYPE, ""))[0] for p in table["patient"]]
    table["change"] = [status.get(p, (WILD_TYPE, ""))[1] for p in table["patient"]]
    table["residue"] = [residue_of(c) for c in table["change"]]
    table["source"], table["cohort"] = TCGA, cohort
    table["group"] = [f"{c}, {cohort}" if s == CARRIER else f"{s}, {cohort}"
                      for s, c in zip(table["status"], table["change"], strict=True)]
    missing = {p for p, (s, _) in status.items() if s == CARRIER} - set(table["patient"])
    return table, duplicates, len(missing)


def residue_of(change):
    """K700 from K700E; empty when the change is not written that way."""
    match = re.match(r"^([A-Z]\d+)", str(change))
    return match.group(1) if match else ""


def protein_change(call):
    amino = str(call["amino_acids"])
    if "/" in amino:
        ref, alt = amino.split("/", 1)
        return f"{ref}{call['position']}{alt}"
    return amino


def tcga_psi(path, wanted, sample_table):
    """PSI over the wanted SplAdder events, one column per kept sample."""
    columns = {row.column: row.sample_id for row in sample_table.itertuples()}
    pieces = []
    for chunk in pd.read_table(path, chunksize=20000, low_memory=False):
        chunk.columns = [c.strip('"') for c in chunk.columns]
        ids = chunk["SpliceEvent"].astype(str).str.strip('"')
        hit = chunk[ids.isin(wanted)]
        if hit.empty:
            continue
        values = hit[list(columns)].apply(pd.to_numeric, errors="coerce")
        values.columns = [columns[c] for c in values.columns]
        values.index = ids[hit.index]
        pieces.append(values)
    if not pieces:
        return pd.DataFrame(columns=list(columns.values()))
    return pd.concat(pieces)


# Uveal melanoma and CLL


def uveal_genotypes(sdrf_path, wild_type_label):
    table = pd.read_table(sdrf_path)
    files = [c for c in table.columns if c.startswith("Derived Array Data File")]
    genotype = table["Characteristics[genotype]"].astype(str)
    out = {}
    for column in files:
        for name, value in zip(table[column].astype(str), genotype, strict=True):
            if name.endswith("junctions.bed"):
                out[name.split(".")[0]] = value
    return {sample: (WILD_TYPE if g == wild_type_label else CARRIER, g)
            for sample, g in out.items()}, wild_type_label


def uveal_psi(pairs_path, usage_path, sdrf_path, wild_type_label, min_reads):
    """Long form inclusion per uveal tumour and competing acceptor pair.

    The usage table reports the minor acceptor and the long form is the
    upstream one, so the value is flipped where the minor acceptor is
    downstream. A pair under min_reads in a tumour is NA there.
    """
    pairs = pd.read_table(pairs_path)
    offset = np.where(pairs["strand"] == "-", 1, 0)
    a = pairs["acceptor_major"] + offset
    b = pairs["acceptor_minor"] + offset
    pairs["key"] = key_strings("A3SS", pairs["chrom"], pairs["strand"],
                               [np.minimum(a, b), np.maximum(a, b)])
    usage = pd.read_table(usage_path)
    usage = usage.merge(pairs[["pair_id", "key", "minor_upstream"]], on="pair_id")
    depth = usage["reads_major"] + usage["reads_minor"]
    usage = usage[depth >= min_reads]
    long_form = usage["psi_minor"].where(usage["minor_upstream"].astype(bool),
                                         1 - usage["psi_minor"])
    psi = usage.assign(psi=long_form).pivot_table(index="key", columns="sample",
                                                  values="psi", aggfunc="first")
    genotypes, _ = uveal_genotypes(sdrf_path, wild_type_label)
    rows = []
    for sample in psi.columns:
        status, genotype = genotypes.get(sample, (OTHER, "unknown"))
        change = genotype if status == CARRIER else ""
        rows.append({"sample_id": sample, "source": UVEAL, "cohort": UVEAL,
                     "patient": sample, "status": status, "change": change,
                     "residue": residue_of(change),
                     "group": f"{genotype}, UVM (Alsafadi)" if status == CARRIER
                     else f"{status}, UVM (Alsafadi)"})
    return {"A3SS": psi}, pd.DataFrame(rows, columns=SAMPLE_COLUMNS)


def cll_event_keys(table, universe):
    """(row, class, key) for every CLL event that resolves to one key.

    Acceptor and donor events carry a strand and both sites. Skipped exons
    and retained introns carry no strand and no flanking exon and resolve
    only when their coordinates match one event of the universe.
    """
    by_strandless = defaultdict(list)
    for klass in ("SE", "RI"):
        for key in universe.get(klass, ()):
            parts = key.split(":")
            sites = parts[3:]
            partial = [parts[1]] + ([sites[1], sites[2]] if klass == "SE" else sites)
            by_strandless[(klass, ":".join(partial))].append(key)
    for row in table.itertuples(index=False):
        klass = CLL_CLASSES.get(row.event_type)
        if klass is None:
            continue
        if klass in ("A3SS", "A5SS"):
            if pd.isna(row.site_alt) or pd.isna(row.strand):
                continue
            lo, hi = sorted([int(row.site), int(row.site_alt)])
            yield row, klass, f"{klass}:{row.chrom}:{row.strand}:{lo}:{hi}"
        else:
            lo, hi = sorted([int(row.anchor), int(row.site)])
            matches = by_strandless.get((klass, f"{row.chrom}:{lo}:{hi}"), [])
            if len(matches) == 1:
                yield row, klass, matches[0]


def cll_psi(events_path, universe):
    """PSI per CLL sample over the published events matched to the universe.

    The PSI belongs to the site nearer the shared coordinate, which is the
    long form. Values are percentages.
    """
    table = pd.read_table(events_path)
    psi_columns = [c for c in table.columns if c.startswith("psi_")]
    if table[psi_columns].max().max() <= 1:
        raise SystemExit(f"{events_path}: PSI is expected in percent")
    frames = defaultdict(dict)
    for row, klass, key in cll_event_keys(table, universe):
        frames[klass][key] = {c.replace("psi_", "cll_"): getattr(row, c) / 100
                              for c in psi_columns}
    psi = {klass: pd.DataFrame.from_dict(rows, orient="index")
           for klass, rows in frames.items()}
    samples = [c.replace("psi_", "cll_") for c in psi_columns]
    rows = []
    for sample in samples:
        carrier = "k700e" in sample
        rows.append({"sample_id": sample, "source": CLL, "cohort": CLL,
                     "patient": sample, "status": CARRIER if carrier else WILD_TYPE,
                     "change": "K700E" if carrier else "",
                     "residue": "K700" if carrier else "",
                     "group": "K700E, CLL" if carrier else f"{WILD_TYPE}, CLL"})
    return psi, pd.DataFrame(rows, columns=SAMPLE_COLUMNS)


# Deviations, embedding, scores


def deviations(psi, samples, min_wild_type):
    """PSI minus the wild type median of the same source and cohort, per event.

    An event needs min_wild_type baseline values in a cohort, or all of them
    where the cohort has fewer: six control libraries here, three wild type
    samples in CLL.
    """
    out = []
    for _cohort, members in samples.groupby("cohort"):
        columns = [s for s in members["sample_id"] if s in psi.columns]
        if not columns:
            continue
        baseline_ids = members.loc[members["status"].isin(BASELINE_STATUSES),
                                   "sample_id"]
        baseline_columns = [s for s in baseline_ids if s in psi.columns]
        block = psi[columns]
        baseline = psi[baseline_columns]
        needed = min(min_wild_type, len(baseline_columns))
        enough = baseline.notna().sum(axis=1) >= max(needed, 1)
        median = baseline.median(axis=1).where(enough)
        out.append(block.sub(median, axis=0))
    if not out:
        return pd.DataFrame(index=psi.index)
    return pd.concat(out, axis=1)


def pca(matrix, n_components):
    """Uncentred principal components: scores, loadings, variance fractions."""
    filled = np.nan_to_num(matrix, nan=0.0)
    u, s, vt = np.linalg.svd(filled, full_matrices=False)
    k = min(n_components, len(s))
    loadings = vt[:k].T
    variance = (s[:k] ** 2) / np.sum(s ** 2) if np.sum(s ** 2) > 0 else np.zeros(k)
    return loadings, variance


def project(matrix, loadings):
    return np.nan_to_num(matrix, nan=0.0) @ loadings


def standardize(deviation, samples, sd_floor):
    """Deviation over the wild type standard deviation of the same cohort.

    The floor bounds the ratio for an event that does not vary in the wild
    type. The spread comes from the baseline samples only.
    """
    out = []
    for _cohort, members in samples.groupby("cohort"):
        columns = [c for c in members["sample_id"] if c in deviation.columns]
        if not columns:
            continue
        baseline = [c for c in members.loc[members["status"].isin(BASELINE_STATUSES),
                                            "sample_id"] if c in deviation.columns]
        spread = deviation[baseline].std(axis=1, ddof=1).clip(lower=sd_floor)
        out.append(deviation[columns].div(spread, axis=0))
    return pd.concat(out, axis=1)


def directed_scores(block, weights, kind, min_events):
    """Each sample against a direction over the events, one row per weight
    vector.

    block is events by samples with gaps. Signature score: the weights are
    signs and the score is the mean signed deviation over the events the
    sample carries. Cosine: the weights are an edit's centroid, over the same
    events. Rank correlation: Pearson correlation of the ranks, with the
    weights ranked over every event and the sample over the events it
    carries, which is exact when the sample carries them all. The sign flip
    null passes many weight rows at once.
    """
    values = block.to_numpy(dtype=float)
    present = ~np.isnan(values)
    counts = present.sum(axis=0)
    rows = np.atleast_2d(np.asarray(weights, dtype=float))
    if kind == SPEARMAN:
        values = block.rank(axis=0).to_numpy(dtype=float)
        rows = pd.DataFrame(rows).rank(axis=1).to_numpy(dtype=float)
    filled = np.nan_to_num(values, nan=0.0)
    numerator = rows @ filled
    if kind == SIGNATURE:
        scores = numerator / np.maximum(counts, 1)[None, :]
    elif kind == COSINE:
        weight_norm = np.sqrt((rows ** 2) @ present)
        sample_norm = np.sqrt((filled ** 2).sum(axis=0))[None, :]
        denominator = weight_norm * sample_norm
        scores = np.divide(numerator, denominator, out=np.full_like(numerator, np.nan),
                           where=denominator > 0)
    else:
        n = np.maximum(counts, 1)[None, :]
        mean_sample = filled.sum(axis=0)[None, :] / n
        mean_weight = (rows @ present) / n
        covariance = numerator / n - mean_weight * mean_sample
        var_sample = (filled ** 2).sum(axis=0)[None, :] / n - mean_sample ** 2
        var_weight = (rows ** 2) @ present / n - mean_weight ** 2
        denominator = np.sqrt(np.clip(var_sample * var_weight, 0, None))
        scores = np.divide(covariance, denominator, out=np.full_like(covariance, np.nan),
                           where=denominator > 0)
    scores[:, counts < min_events] = np.nan
    return scores, counts


def edit_centroids(scaled, edits, min_libraries=2):
    """The mean standardized deviation of each edit's libraries, per event."""
    out = {}
    for edit, (_, libraries) in edits.items():
        columns = [c for c in libraries if c in scaled.columns]
        block = scaled[columns]
        enough = block.notna().sum(axis=1) >= min(min_libraries, len(columns))
        out[edit] = block.mean(axis=1).where(enough)
    return out


def ranks(values):
    return pd.Series(values).rank(method="average").to_numpy()


def auc_from_ranks(rank_values, is_carrier):
    n1, n2 = int(is_carrier.sum()), int((~is_carrier).sum())
    if n1 == 0 or n2 == 0:
        return float("nan")
    u = rank_values[is_carrier].sum() - n1 * (n1 + 1) / 2
    return float(u / (n1 * n2))


def mann_whitney_p(values, is_carrier):
    """Two sided p from the normal approximation with tie correction."""
    r = ranks(values)
    n1, n2 = int(is_carrier.sum()), int((~is_carrier).sum())
    n = n1 + n2
    u = r[is_carrier].sum() - n1 * (n1 + 1) / 2
    _, tie_counts = np.unique(values, return_counts=True)
    tie_term = np.sum(tie_counts ** 3 - tie_counts) / (n * (n - 1)) if n > 1 else 0
    variance = n1 * n2 / 12 * ((n + 1) - tie_term)
    if variance <= 0:
        return 1.0
    z = (u - n1 * n2 / 2) / math.sqrt(variance)
    return math.erfc(abs(z) / math.sqrt(2))


def label_permutation(values, is_carrier, draws, rng):
    """AUCs when the carrier labels are reassigned at random."""
    r = ranks(values)
    n1 = int(is_carrier.sum())
    n2 = len(values) - n1
    out = np.empty(draws)
    for i in range(draws):
        picked = rng.choice(len(values), size=n1, replace=False)
        out[i] = (r[picked].sum() - n1 * (n1 + 1) / 2) / (n1 * n2)
    return out


def sign_flip(block, weights, kind, is_carrier, min_events, draws, rng):
    """AUCs when the direction's signs are drawn at random.

    The event set, the weight sizes and the sample labels stay; only the sign
    of each event moves.
    """
    random_signs = rng.choice([-1.0, 1.0], size=(draws, len(weights)))
    scores, counts = directed_scores(block, random_signs * np.asarray(weights),
                                     kind, min_events)
    usable = counts >= min_events
    out = np.full(draws, np.nan)
    if usable.sum() == 0 or is_carrier[usable].sum() == 0 \
            or (~is_carrier[usable]).sum() == 0:
        return out
    for i in range(draws):
        out[i] = auc_from_ranks(ranks(scores[i, usable]), is_carrier[usable])
    return out


def empirical_p(null, observed):
    null = null[~np.isnan(null)]
    if len(null) == 0 or np.isnan(observed):
        return float("nan")
    return float((np.sum(null >= observed) + 1) / (len(null) + 1))


def quantile(null, q):
    null = null[~np.isnan(null)]
    return float(np.quantile(null, q)) if len(null) else float("nan")


def spearman(a, b):
    mask = ~(np.isnan(a) | np.isnan(b))
    if mask.sum() < 3:
        return float("nan"), int(mask.sum())
    ra, rb = ranks(a[mask]), ranks(b[mask])
    if ra.std() == 0 or rb.std() == 0:
        return float("nan"), int(mask.sum())
    return float(np.corrcoef(ra, rb)[0, 1]), int(mask.sum())


# Guards


class Checks:
    def __init__(self):
        self.rows = []

    def add(self, check, klass, source, value, threshold, passed):
        self.rows.append({"check": check, "class": klass, "source": source,
                          "value": value, "threshold": threshold,
                          "passed": passed})

    def failures(self):
        return [r for r in self.rows if r["passed"] is False]


def offset_guard(checks, source, klass, keys, tested, ratio):
    """Exact matches against the tested rMATS events must exceed the matches
    one base either side by the ratio, per strand: a convention slip moves one
    strand and not the other."""
    for strand in ("+", "-"):
        on_strand = [k for k in keys if k.split(":")[2] == strand]
        if not on_strand:
            continue
        exact = sum(k in tested for k in on_strand)
        beside = max(sum(k in tested for k in shifted(on_strand, off))
                     for off in (-1, 1))
        passed = exact >= 1 and exact >= ratio * beside
        checks.add("coordinate offset", klass, f"{source} {strand}",
                   f"{exact} exact, {beside} one base off", f"ratio >= {ratio}",
                   passed)


def baseline_guard(checks, klass, ours_baseline, cohort_baseline, cohort,
                   floor, min_events):
    """The wild type PSI of a cohort has to rank like the control PSI here;
    a negative correlation means one side reports the other isoform."""
    shared = ours_baseline.index.intersection(cohort_baseline.index)
    rho, n = spearman(ours_baseline.loc[shared].to_numpy(dtype=float),
                      cohort_baseline.loc[shared].to_numpy(dtype=float))
    if n < min_events:
        checks.add("baseline PSI correlation", klass, cohort,
                   f"rho {rho:.3f} over {n} events", f"rho >= {floor}", None)
        return
    checks.add("baseline PSI correlation", klass, cohort,
               f"rho {rho:.3f} over {n} events", f"rho >= {floor}",
               bool(rho >= floor))


# Output


def write_rows(path, rows, columns):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_matrix(path, blocks):
    """The deviation matrix, events by samples, with the class and key first."""
    frames = []
    for klass, frame in blocks.items():
        frames.append(frame.assign(**{"class": klass, "key": frame.index}))
    wide = pd.concat(frames, ignore_index=True)
    columns = ["class", "key"] + [c for c in wide.columns if c not in ("class", "key")]
    wide[columns].to_csv(path, sep="\t", index=False, float_format="%.4f",
                         compression="gzip" if path.endswith(".gz") else None)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mats", nargs="+", required=True)
    parser.add_argument("--contrasts", required=True,
                        help="the rMATS manifest, one library per row")
    parser.add_argument("--event-stats", default="")
    parser.add_argument("--fdr", type=float, required=True)
    parser.add_argument("--min-delta-psi", type=float, required=True)
    parser.add_argument("--min-reads-per-replicate", type=int, required=True)
    parser.add_argument("--psi-floor", type=float, default=0.0)
    parser.add_argument("--min-mean-reads", type=float, default=0.0)
    parser.add_argument("--background", required=True,
                        help="the control against control contrast")
    parser.add_argument("--spladder-catalogue", required=True)
    parser.add_argument("--spladder-lifted", required=True)
    parser.add_argument("--spladder-psi", nargs="+", required=True)
    parser.add_argument("--cohorts", nargs="+", required=True,
                        help="one cohort name per PSI matrix, in order")
    parser.add_argument("--mutations", required=True)
    parser.add_argument("--residues", default="",
                        help="comma separated; empty takes every residue")
    parser.add_argument("--uveal-pairs", required=True)
    parser.add_argument("--uveal-usage", required=True)
    parser.add_argument("--sdrf", required=True)
    parser.add_argument("--wild-type", required=True)
    parser.add_argument("--uveal-min-reads", type=int, default=10)
    parser.add_argument("--cll-events", required=True)
    parser.add_argument("--classes", default=",".join(CLASSES))
    parser.add_argument("--min-events", type=int, default=10,
                        help="a class with a smaller universe is skipped")
    parser.add_argument("--min-quantified-fraction", type=float, default=0.8)
    parser.add_argument("--max-fill-fraction", type=float, default=0.5)
    parser.add_argument("--min-wild-type", type=int, default=10)
    parser.add_argument("--min-carriers", type=int, default=3)
    parser.add_argument("--min-signature-events", type=int, default=5)
    parser.add_argument("--sd-floor", type=float, default=0.02,
                        help="smallest wild type standard deviation an event "
                             "is standardized by")
    parser.add_argument("--components", type=int, default=3)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--sign-draws", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--offset-ratio", type=float, default=10.0)
    parser.add_argument("--baseline-rho-floor", type=float, default=0.3)
    parser.add_argument("--samples-output", required=True)
    parser.add_argument("--events-output", required=True)
    parser.add_argument("--signatures-output", required=True)
    parser.add_argument("--deviations-output", required=True)
    parser.add_argument("--standardized-output", required=True)
    parser.add_argument("--embedding-output", required=True)
    parser.add_argument("--variance-output", required=True)
    parser.add_argument("--loadings-output", required=True)
    parser.add_argument("--scores-output", required=True)
    parser.add_argument("--tests-output", required=True)
    parser.add_argument("--checks-output", required=True)
    return parser.parse_args(argv)


def build_universe(called, background, spladder, classes, min_events):
    """Called in any edit, not in the control contrast, in the SplAdder catalogue."""
    universe, spladder_of = {}, {}
    by_key = spladder.set_index("key")
    for klass in classes:
        by_edit = called.get(klass, {})
        any_edit = set()
        for edit, keys in by_edit.items():
            if edit != background:
                any_edit |= set(keys)
        any_edit -= set(by_edit.get(background, {}))
        matched = any_edit & set(by_key.index[by_key["class"] == klass])
        print(f"{klass}: {len(any_edit)} called in an edit, {len(matched)} in SplAdder")
        if len(matched) < min_events:
            print(f"{klass}: under {min_events} events, skipped")
            continue
        universe[klass] = matched
        spladder_of[klass] = {k: by_key.loc[k, "event"] for k in matched}
    return universe, spladder_of


def quantified_share(frame, samples):
    """Share of the given samples carrying a value, per event."""
    columns = [s for s in samples if s in frame.columns]
    if not columns:
        return pd.Series(0.0, index=frame.index)
    return frame[columns].notna().mean(axis=1)


def main(argv=None):
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    classes = [c for c in args.classes.split(",") if c]
    checks = Checks()
    thresholds = {"fdr": args.fdr, "min_delta_psi": args.min_delta_psi,
                  "min_reads": args.min_reads_per_replicate}
    stats = rt.read_event_stats(args.event_stats)
    # variable_events returns rMATS event keys, which rmats_tables applies
    # to the raw table before the class keys are built.
    keys_filter = None if stats is None else rt.variable_events(
        stats, args.psi_floor, args.min_mean_reads)

    edits, controls = read_contrasts(args.contrasts, args.background)
    called, tested = our_calls(args.mats, thresholds, keys_filter, args.background)

    catalogue = pd.read_table(args.spladder_catalogue)
    spladder = spladder_keys(catalogue, args.spladder_lifted)
    for klass in classes:
        offset_guard(checks, "SplAdder", klass,
                     spladder.loc[spladder["class"] == klass, "key"].tolist(),
                     tested[klass], args.offset_ratio)
    stop_on_failure(checks)

    universe, spladder_of = build_universe(called, args.background, spladder,
                                           classes, args.min_events)
    if not universe:
        raise SystemExit("no class has a universe")
    classes = [c for c in classes if c in universe]

    psi_ours, control_gap = our_psi(args.mats, universe, edits, controls,
                                    args.background)
    checks.add("control PSI identical across contrasts", "all", OURS,
               f"largest gap {control_gap:.2e}", "<= 1e-6", bool(control_gap <= 1e-6))

    samples = [our_sample_rows(edits, controls)]
    psi = {klass: [psi_ours.get(klass, pd.DataFrame())] for klass in classes}

    calls = pd.read_table(args.mutations)
    residues = {r.strip() for r in args.residues.split(",") if r.strip()}
    if len(args.cohorts) != len(args.spladder_psi):
        raise SystemExit("one cohort name per PSI matrix")
    event_of = {}
    for klass in classes:
        for key, event in spladder_of[klass].items():
            event_of[event] = (klass, key)
    for cohort, path in zip(args.cohorts, args.spladder_psi, strict=True):
        header = pd.read_table(path, nrows=0).columns
        header = [c.strip('"') for c in header]
        table, duplicates, without_rna = tcga_sample_table(header, cohort, calls,
                                                           residues)
        checks.add("one tumour per patient", "all", cohort,
                   f"{duplicates} extra samples dropped", "informational", True)
        n_carriers = int((table["status"] == CARRIER).sum())
        checks.add("carriers with RNA", "all", cohort,
                   f"{n_carriers} carriers, {without_rna} without a sample",
                   "informational", True)
        values = tcga_psi(path, set(event_of), table)
        for klass in classes:
            rows = [e for e in values.index if event_of[e][0] == klass]
            block = values.loc[rows]
            block.index = [event_of[e][1] for e in rows]
            psi[klass].append(block)
        samples.append(table[SAMPLE_COLUMNS])
        print(f"{cohort}: {len(table)} tumours, {n_carriers} carriers, "
              f"{len(values)} universe events quantified")

    uveal_frames, uveal_samples = uveal_psi(args.uveal_pairs, args.uveal_usage,
                                            args.sdrf, args.wild_type,
                                            args.uveal_min_reads)
    if "A3SS" in classes:
        offset_guard(checks, UVEAL, "A3SS", uveal_frames["A3SS"].index.tolist(),
                     tested["A3SS"], args.offset_ratio)
        psi["A3SS"].append(uveal_frames["A3SS"].loc[
            uveal_frames["A3SS"].index.intersection(universe["A3SS"])])
    samples.append(uveal_samples)

    cll_frames, cll_samples = cll_psi(args.cll_events, universe)
    for klass, frame in cll_frames.items():
        if klass in ("A3SS", "A5SS"):
            offset_guard(checks, CLL, klass, frame.index.tolist(), tested[klass],
                         args.offset_ratio)
        if klass in classes:
            psi[klass].append(frame.loc[frame.index.intersection(universe[klass])])
    samples.append(cll_samples)
    stop_on_failure(checks)

    sample_table = pd.concat(samples, ignore_index=True)
    if sample_table["sample_id"].duplicated().any():
        raise SystemExit("a sample id appears twice across sources")

    # Events under the quantification floor in this project or in the TCGA
    # tumours pooled are dropped from the class.
    deviation, coverage = {}, {}
    ours_ids = sample_table.loc[sample_table["source"] == OURS, "sample_id"]
    tcga_ids = sample_table.loc[sample_table["source"] == TCGA, "sample_id"]
    for klass in classes:
        merged = pd.concat(psi[klass], axis=1)
        merged = merged.loc[[k for k in universe[klass] if k in merged.index]]
        shares = pd.DataFrame({"share_ours": quantified_share(merged, ours_ids),
                               "share_tcga": quantified_share(merged, tcga_ids)})
        shares["kept"] = (shares["share_ours"] >= args.min_quantified_fraction) \
            & (shares["share_tcga"] >= args.min_quantified_fraction)
        coverage[klass] = shares
        merged = merged.loc[shares.index[shares["kept"]]]
        print(f"{klass}: {len(merged)} of {len(shares)} events quantified widely enough")
        if len(merged) < args.min_events:
            print(f"{klass}: skipped")
            continue
        ours_baseline = merged[[c for c in controls if c in merged.columns]].median(axis=1)
        for cohort, members in sample_table.groupby("cohort"):
            if cohort == HAP1:
                continue
            baseline_ids = members.loc[members["status"] == WILD_TYPE, "sample_id"]
            columns = [s for s in baseline_ids if s in merged.columns]
            if not columns:
                continue
            baseline_guard(checks, klass, ours_baseline, merged[columns].median(axis=1),
                           cohort, args.baseline_rho_floor, args.min_events)
        deviation[klass] = deviations(merged, sample_table, args.min_wild_type)
    stop_on_failure(checks)
    classes = [c for c in classes if c in deviation]
    if not classes:
        raise SystemExit("no class survives the quantification filter")

    for klass, frame in deviation.items():
        baseline_ids = sample_table.loc[sample_table["status"].isin(BASELINE_STATUSES),
                                        "sample_id"]
        wt = frame[[c for c in baseline_ids if c in frame.columns]]
        largest = float(np.nanmax(np.abs(wt.median(axis=1).to_numpy()))) if len(wt) else 0.0
        checks.add("wild type median deviation is zero", klass, "all",
                   f"{largest:.2e}", "<= 1e-9", bool(largest <= 1e-9))

    scaled = {klass: standardize(frame, sample_table, args.sd_floor)
              for klass, frame in deviation.items()}
    # Each class weighs the same in the joint block whatever its event count.
    blocks = dict(scaled)
    blocks[JOINT] = pd.concat([scaled[k] / math.sqrt(len(scaled[k])) for k in classes])
    signatures = {}
    for klass in classes:
        for edit in edits:
            keys = called.get(klass, {}).get(edit, {})
            signatures[(klass, edit)] = {k: d for k, d in keys.items()
                                         if k in deviation[klass].index}
    for edit in edits:
        signatures[(JOINT, edit)] = {}
        for klass in classes:
            signatures[(JOINT, edit)].update(signatures[(klass, edit)])

    embedding_rows, variance_rows, loading_rows = [], [], []
    score_rows, test_rows = [], []
    source_of = dict(zip(sample_table["sample_id"], sample_table["source"],
                         strict=True))
    for klass, frame in blocks.items():
        matrix = frame.T
        fraction = matrix.notna().mean(axis=1)
        for fit in FITS:
            eligible = fraction >= 1 - args.max_fill_fraction
            sources = {"joint": [OURS, TCGA], "tumours": [TCGA], "edits": [OURS]}[fit]
            eligible &= matrix.index.map(source_of).isin(sources)
            fitted = matrix[eligible]
            if len(fitted) < 3:
                continue
            loadings, variance = pca(fitted.to_numpy(dtype=float), args.components)
            scores = project(matrix.to_numpy(dtype=float), loadings)
            for i, sample in enumerate(matrix.index):
                row = {"class": klass, "fit": fit, "sample_id": sample,
                       "in_fit": bool(eligible.loc[sample]),
                       "fraction_quantified": round(float(fraction.loc[sample]), 4)}
                for c in range(3):
                    row[f"pc{c + 1}"] = round(float(scores[i, c]), 5) \
                        if c < scores.shape[1] else float("nan")
                embedding_rows.append(row)
            for c in range(loadings.shape[1]):
                variance_rows.append({"class": klass, "fit": fit, "pc": c + 1,
                                      "variance_fraction": round(float(variance[c]), 5),
                                      "n_samples": len(fitted),
                                      "n_events": matrix.shape[1]})
                for key, value in zip(matrix.columns, loadings[:, c], strict=True):
                    loading_rows.append({"class": klass, "fit": fit, "key": key,
                                         "pc": c + 1, "loading": round(float(value), 6)})

        centroids = edit_centroids(frame, edits)
        for edit in edits:
            signature = signatures[(klass, edit)]
            centroid = centroids[edit].dropna()
            directions = []
            if len(signature) >= args.min_signature_events:
                keys = list(signature)
                directions.append((SIGNATURE, keys, np.sign([signature[k] for k in keys])))
            if len(centroid) >= args.min_signature_events:
                directions.append((COSINE, list(centroid.index), centroid.to_numpy()))
                directions.append((SPEARMAN, list(centroid.index), centroid.to_numpy()))
            for statistic, keys, weights in directions:
                block = frame.loc[keys]
                values, counts = directed_scores(block, weights, statistic,
                                                 args.min_signature_events)
                scores = pd.Series(values[0], index=block.columns)
                for sample in scores.index:
                    score_rows.append({"class": klass, "statistic": statistic,
                                       "sample_id": sample, "edit": edit,
                                       "score": round(float(scores.loc[sample]), 5)
                                       if not np.isnan(scores.loc[sample]) else float("nan"),
                                       "n_events": int(counts[list(scores.index).index(sample)])})
                own = [s for s in edits[edit][1] if s in scores.index]
                own_scores = scores.loc[own].dropna()
                if len(own_scores):
                    checks.add(f"own libraries above zero, {statistic}", klass, edit,
                               f"min {own_scores.min():.3f} over {len(own_scores)}",
                               "> 0", bool(own_scores.min() > 0))
                test_rows.extend(group_tests(klass, edit, statistic, block, weights,
                                             scores, sample_table, args, rng))

    write_rows(args.samples_output, sample_table.to_dict("records"), SAMPLE_COLUMNS)
    event_rows = []
    gene_of = dict(zip(spladder["key"], spladder["gene"], strict=True))
    for klass in classes:
        for key, share in coverage[klass].iterrows():
            edits_called = sorted(e for e in edits
                                  if key in called.get(klass, {}).get(e, {}))
            event_rows.append({"class": klass, "key": key,
                               "gene": gene_of.get(key, ""),
                               "spladder_event": spladder_of[klass].get(key, ""),
                               "share_ours": round(float(share["share_ours"]), 3),
                               "share_tcga": round(float(share["share_tcga"]), 3),
                               "kept": bool(share["kept"]),
                               "n_edits": len(edits_called),
                               "edits": ",".join(edits_called)})
    write_rows(args.events_output, event_rows, EVENT_COLUMNS)
    write_rows(args.signatures_output,
               [{"class": klass, "key": key, "edit": edit, "delta_psi": delta}
                for (klass, edit), keys in signatures.items() if klass != JOINT
                for key, delta in keys.items()], SIGNATURE_COLUMNS)
    write_matrix(args.deviations_output, deviation)
    write_matrix(args.standardized_output, scaled)
    write_rows(args.embedding_output, embedding_rows, EMBEDDING_COLUMNS)
    write_rows(args.variance_output, variance_rows, VARIANCE_COLUMNS)
    write_rows(args.loadings_output, loading_rows, LOADING_COLUMNS)
    write_rows(args.scores_output, score_rows, SCORE_COLUMNS)
    write_rows(args.tests_output, test_rows, TEST_COLUMNS)
    write_rows(args.checks_output, checks.rows, CHECK_COLUMNS)
    stop_on_failure(checks)
    print(f"{len(sample_table)} samples, {sum(len(v) for v in deviation.values())} "
          f"events, {len(test_rows)} group tests")


def stop_on_failure(checks):
    failures = checks.failures()
    if failures:
        for row in failures:
            print(f"failed: {row['check']} {row['class']} {row['source']}: "
                  f"{row['value']} against {row['threshold']}")
        raise SystemExit(f"{len(failures)} guard(s) failed")


def our_sample_rows(edits, controls):
    rows = []
    for edit, (_, libraries) in edits.items():
        for library in libraries:
            rows.append({"sample_id": library, "source": OURS, "cohort": HAP1,
                         "patient": library, "status": EDIT, "change": edit,
                         "residue": residue_of(edit), "group": edit})
    for library in controls:
        rows.append({"sample_id": library, "source": OURS, "cohort": HAP1,
                     "patient": library, "status": CONTROL, "change": "",
                     "residue": "", "group": CONTROL})
    return pd.DataFrame(rows, columns=SAMPLE_COLUMNS)


def carrier_groups(members):
    """Carriers of one cohort grouped by change, by residue, and all together,
    plus the other SF3B1 calls as a reference group."""
    carriers = members[members["status"] == CARRIER]
    for change, rows in carriers.groupby("change"):
        yield "change", change, rows
    for residue, rows in carriers.groupby("residue"):
        if residue and rows["change"].nunique() > 1:
            yield "residue", residue, rows
    if carriers["change"].nunique() > 1:
        yield "any", "any single missense", carriers
    others = members[members["status"] == OTHER]
    if len(others):
        yield "other", OTHER, others


def group_tests(klass, edit, statistic, block, weights, scores, sample_table,
                args, rng):
    """Carriers against wild type on one edit's statistic, per cohort and group."""
    rows = []
    for cohort, members in sample_table.groupby("cohort"):
        if cohort == HAP1:
            continue
        wild = members.loc[members["status"] == WILD_TYPE, "sample_id"]
        wild = [s for s in wild if s in scores.index and not np.isnan(scores.loc[s])]
        for grouping, change, carriers in carrier_groups(members):
            ids = [s for s in carriers["sample_id"]
                   if s in scores.index and not np.isnan(scores.loc[s])]
            if len(ids) < args.min_carriers or len(wild) < args.min_wild_type:
                continue
            values = scores.loc[ids + wild].to_numpy(dtype=float)
            is_carrier = np.array([True] * len(ids) + [False] * len(wild))
            observed = auc_from_ranks(ranks(values), is_carrier)
            null_labels = label_permutation(values, is_carrier, args.draws, rng)
            null_signs = sign_flip(block[ids + wild], weights, statistic, is_carrier,
                                   args.min_signature_events, args.sign_draws, rng)
            rows.append({"class": klass, "statistic": statistic, "cohort": cohort,
                         "grouping": grouping, "change": change, "edit": edit,
                         "n_carriers": len(ids), "n_wild_type": len(wild),
                         "n_events": len(block),
                         "auc": round(observed, 4),
                         "p_mann_whitney": mann_whitney_p(values, is_carrier),
                         "p_label_permutation": empirical_p(null_labels, observed),
                         "null_label_q95": round(quantile(null_labels, 0.95), 4),
                         "p_sign_flip": empirical_p(null_signs, observed),
                         "null_sign_q95": round(quantile(null_signs, 0.95), 4)})
    return rows


if __name__ == "__main__":
    main()
