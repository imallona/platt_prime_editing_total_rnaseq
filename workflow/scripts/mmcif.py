"""Atoms and chains out of an mmCIF file, with no structure library.

Three loops are read: `_entity` and `_struct_asym`, which say what each chain
is, `_atom_site`, which holds the atoms, and `_struct_conf`, the helices. Author numbering is used for
residues, since that is what matches UniProt in the human entries this reads.
Alternate locations keep the first one seen. Hydrogens are dropped. The B
factor comes along when the file has one, since a distance to a poorly ordered
atom is a weaker statement than the number alone suggests.

mmCIF quotes values with spaces in single or double quotes and folds long
values into lines starting with a semicolon; the loops read here use neither
inside `_atom_site`, and the two description loops are read with a tokenizer
that honours quotes.
"""

import gzip
import shlex

import numpy as np
import pandas as pd

ATOM_COLUMNS = ["chain", "entity", "resname", "resnum", "atom", "element",
                "x", "y", "z", "b_factor"]


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _loop(lines, prefix):
    """Rows of the loop whose field names start with `prefix`, as dicts."""
    fields, rows, buffer, inside = [], [], [], False
    for line in lines:
        if not inside:
            if line.startswith(prefix):
                inside = True
                fields.append(line.split()[0])
            continue
        if line.startswith(prefix):
            fields.append(line.split()[0])
            continue
        if line.startswith(("#", "loop_", "_")):
            break
        if line.startswith(";"):
            continue
        buffer += shlex.split(line) if ("'" in line or '"' in line) \
            else line.split()
        while len(buffer) >= len(fields):
            rows.append(dict(zip(fields, buffer[:len(fields)], strict=True)))
            buffer = buffer[len(fields):]
    return rows


def chains(path):
    """One row per chain: id, entity and the entity's description."""
    with _open(path) as handle:
        lines = handle.read().splitlines()
    descriptions = {row["_entity.id"]: row.get("_entity.pdbx_description", "")
                    for row in _loop(lines, "_entity.")}
    kinds = {row["_entity_poly.entity_id"]: row.get("_entity_poly.type", "")
             for row in _loop(lines, "_entity_poly.")}
    rows = [{"chain": row["_struct_asym.id"],
             "entity": row["_struct_asym.entity_id"],
             "kind": kinds.get(row["_struct_asym.entity_id"], ""),
             "description": descriptions.get(row["_struct_asym.entity_id"], "")}
            for row in _loop(lines, "_struct_asym.")]
    return pd.DataFrame(rows, columns=["chain", "entity", "kind", "description"])


def helices(path):
    """One row per helix of `_struct_conf`: chain and author residue range."""
    with _open(path) as handle:
        lines = handle.read().splitlines()
    rows = [{"chain": row["_struct_conf.beg_label_asym_id"],
             "start": int(row["_struct_conf.beg_auth_seq_id"]),
             "end": int(row["_struct_conf.end_auth_seq_id"])}
            for row in _loop(lines, "_struct_conf.")
            if row.get("_struct_conf.conf_type_id", "").startswith("HELX")]
    return pd.DataFrame(rows, columns=["chain", "start", "end"]).sort_values(
        ["chain", "start", "end"], ignore_index=True)


def atoms(path):
    """Heavy atoms as a table, one row each, coordinates in angstrom."""
    with _open(path) as handle:
        lines = handle.read().splitlines()
    rows = _loop(lines, "_atom_site.")
    if not rows:
        raise SystemExit(f"{path} has no _atom_site loop")
    table = pd.DataFrame(rows)
    wanted = {"_atom_site.label_asym_id": "chain",
              "_atom_site.label_entity_id": "entity",
              "_atom_site.auth_comp_id": "resname",
              "_atom_site.auth_seq_id": "resnum",
              "_atom_site.label_atom_id": "atom",
              "_atom_site.type_symbol": "element",
              "_atom_site.Cartn_x": "x", "_atom_site.Cartn_y": "y",
              "_atom_site.Cartn_z": "z"}
    missing = set(wanted) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}")
    table = table.rename(columns=wanted)
    # Optional: a fixture written by hand need not carry it, and nothing that
    # reads coordinates depends on it.
    table["b_factor"] = pd.to_numeric(table.get("_atom_site.B_iso_or_equiv"),
                                      errors="coerce")
    table = table[table["element"] != "H"]
    if "_atom_site.label_alt_id" in table.columns:
        table = table[table["_atom_site.label_alt_id"].isin([".", "A"])]
    table = table[list(wanted.values()) + ["b_factor"]].copy()
    table["resnum"] = pd.to_numeric(table["resnum"], errors="coerce")
    table = table.dropna(subset=["resnum"])
    table["resnum"] = table["resnum"].astype(int)
    for axis in ("x", "y", "z"):
        table[axis] = table[axis].astype(float)
    return table.reset_index(drop=True)[ATOM_COLUMNS]


def coordinates(table):
    return table[["x", "y", "z"]].to_numpy(dtype=float)


def nearest(points, targets):
    """For each point, the distance to the closest target, in angstrom."""
    if len(targets) == 0:
        return np.full(len(points), np.nan)
    out = np.empty(len(points))
    # Chunked so a 50k atom chain against 300k target atoms stays in memory.
    for start in range(0, len(points), 512):
        block = points[start:start + 512]
        delta = block[:, None, :] - targets[None, :, :]
        out[start:start + 512] = np.sqrt((delta ** 2).sum(axis=2)).min(axis=1)
    return out


def superposition(mobile, reference):
    """Rotation and translation that fit `mobile` onto `reference`, Kabsch.

    Both are n by 3 arrays of paired points. Returns a function applying the fit
    to any m by 3 array, and the RMSD of the paired points after it.
    """
    mobile = np.asarray(mobile, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if mobile.shape != reference.shape or len(mobile) < 3:
        raise SystemExit("superposition needs at least three paired points")
    mobile_centre, reference_centre = mobile.mean(axis=0), reference.mean(axis=0)
    covariance = (mobile - mobile_centre).T @ (reference - reference_centre)
    u, _, vt = np.linalg.svd(covariance)
    # A reflection would fit a mirror image; force a proper rotation.
    handedness = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1.0, 1.0, handedness]) @ u.T

    def apply(points):
        points = np.asarray(points, dtype=float)
        return (points - mobile_centre) @ rotation.T + reference_centre

    residual = apply(mobile) - reference
    return apply, float(np.sqrt((residual ** 2).sum(axis=1).mean()))
