"""Per-credible-set cell-type activity for SuSiE and CAFEH (cell-type-FDP panel).

Shared by the full driver (sim_pheno_celltype_membership.py) and the X/Y-only
rerun script (ctact_cs_from_xy.py) so both emit identical tables.

Unit of "credible set" per method (MASTER.md §9.1 "Active-cell-type FDP is
per credible set", 2026-09-23):
  - susie : one independent finemap per cell type; each CS it returns is a
            credible set whose active set is exactly that one cell type.
  - cafeh : each purity-retained (> 0.5) component is a credible set; its active
            set is the cell types with cafeh.active[t, comp] > 0.5.
Gene-level activity (per-gene power) is the union over a method's credible sets.

Table layout (long, one row per cs x cell_type):
  <meta columns> method cs_id cell_type active
"""
import numpy as np
import pandas as pd
import jax.numpy as jnp

from scfm.infer import finemap
from cafeh.cafeh_genotype import fit_cafeh_genotype


def _split_cols(matrix):
    return [jnp.array(col)[:, jnp.newaxis] for col in zip(*matrix)]


def susie_cs_activity(pheno, X, L, k):
    """Return list of (cs_id, active_vec) for per-cell-type SuSiE credible sets.

    cs_id = "<ct>_<CSIndex>" (1-based cell type, CSIndex as returned).
    """
    out = []
    for j, Y_j in enumerate(_split_cols(pheno)):
        res_j = finemap(Y_j, X, L)
        if res_j.cs is None or res_j.cs.empty:
            continue
        for cs_idx in sorted(res_j.cs["CSIndex"].astype(int).unique()):
            vec = np.zeros(k, dtype=int)
            vec[j] = 1
            out.append((f"{j + 1}_{cs_idx}", vec))
    return out


def cafeh_cs_activity(X, pheno, L, k):
    """Return list of (cs_id, active_vec) for purity-retained CAFEH components.

    cs_id = "<component>" (0-based CAFEH component index).
    """
    pheno_array = np.array(pheno)
    cafeh = fit_cafeh_genotype(np.array(X).T, pheno_array.T, K=L)
    credible_sets = cafeh.get_credible_sets(0.90)
    cred_idx, cred_val = [], []
    for key_i, items in credible_sets.items():
        for item in items:
            cred_idx.append(key_i)
            cred_val.append(item)
    credible_sets_df = pd.DataFrame({"Index": cred_idx, "Values": cred_val})
    cs_size_cafeh = (
        credible_sets_df.rename(columns={"Index": "CSIndex", "Values": "SNPIndex"})
        .groupby("CSIndex")["SNPIndex"].count().reset_index()
    )
    cs_size_cafeh["purity"] = cafeh.get_purity(0.9)
    retained_comps = (
        cs_size_cafeh[cs_size_cafeh.purity > 0.5]["CSIndex"].astype(int).tolist()
    )
    active_mat = np.array(cafeh.active)  # (T = k cell types, K = L components)
    out = []
    for comp in retained_comps:
        vec = (active_mat[:, comp] > 0.5).astype(int)
        out.append((str(comp), vec))
    return out


def union_activity(cs_list, k):
    vec = np.zeros(k, dtype=int)
    for _, v in cs_list:
        vec = np.maximum(vec, np.asarray(v, dtype=int))
    return vec


def activity_rows(meta, method, cs_list, k):
    """Long rows (one per cs x cell_type) for the per-CS table."""
    rows = []
    for cs_id, vec in cs_list:
        for i in range(k):
            r = dict(meta)
            r["method"] = method
            r["cs_id"] = cs_id
            r["cell_type"] = i + 1
            r["active"] = int(vec[i])
            rows.append(r)
    return rows


def gene_rows(meta, method, vec, k):
    """Long rows (one per cell_type) for the gene-level union table."""
    rows = []
    for i in range(k):
        r = dict(meta)
        r["method"] = method
        r["cell_type"] = i + 1
        r["active"] = int(vec[i])
        rows.append(r)
    return rows


CS_COLS = ["Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g",
           "seed", "Line", "method", "cs_id", "cell_type", "active"]


def write_cs_table(path, rows):
    """Write the per-CS table with a fixed column order (empty-safe)."""
    pd.DataFrame(rows, columns=CS_COLS).to_csv(path, sep="\t", index=False)
