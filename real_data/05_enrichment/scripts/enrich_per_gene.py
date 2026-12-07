"""Per-gene enrichment: for one gene, run logistic regression of pip_all on
annotation membership for each (method, annotation) pair.

Methods (4): scfm, mvsusie, susie, case  (CAFEH dropped 2026-07-16; CASE added 2026-09-29)
Annotations (17): every .bed under ANNO_DIR except CTCF_Hoffman (dropped per
                  legacy convention, different genome build).

Output: <out_dir>/<gene>.enrichment.tsv with columns
  gene, method, anno, est, se, or, ci_lower, ci_upper, converged, reg,
  n_snps, n_anno

Optimizations vs legacy enrich_calc_susie.py:
- Loads each annotation BED once and reuses across methods.
- One Python process per gene (vs one per (gene, anno, method) in legacy)
  → ~68× fewer process spawns and CSV-loads.
"""

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm

warnings.filterwarnings("ignore")

GENOTYPE_DIR    = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
# scFM per-SNP PIP: column `pip_all` of the unified rerun (2026-11-09) = 1 - prod
# over the effects that form a credible set (sum of PIP = number of credible
# sets; confirmed by the user 2026-11-10). Do NOT use `pip_L10` of the same
# file or scfm_nopcf_all/s0/*.pip.all.tsv: those are 1 - prod over ALL 10
# effects, so the null effects add a uniform ~1/M floor to every SNP (sum of
# PIP ~ 10) and the enrichment odds ratios collapse toward 1 (found
# 2026-09-30, docs/real_data_stage01_case.md).
# SuSiE per-SNP PIP: `pip_all` of the unified rerun = maximum PIP across cell
# types (user decision 2026-11-09).
SCFM_PIP_DIR    = os.environ.get("SCFM_PIP_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
SUSIE_DIR       = os.environ.get("SUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/susie")
MVSUSIE_DIR     = os.environ.get("MVSUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/mvsusie")
CASE_DIR        = os.environ.get("CASE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/case")
ANNO_DIR        = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/LDSC/baseline_annotation"
DROP_ANNOS      = {"CTCF_Hoffman"}  # different genome build

PIP_PATHS = {
    "scfm":    f"{SCFM_PIP_DIR}/{{gene}}.scfm.checknull.pip.all.tsv",
    "mvsusie": f"{MVSUSIE_DIR}/{{gene}}.mvsusie.pip.all.tsv",
    "susie":   f"{SUSIE_DIR}/{{gene}}.susie.pip.all.tsv",
    "case":    f"{CASE_DIR}/{{gene}}.case.pip.all.tsv",
}


def parse_snpid(snpid):
    """chr20_12345_A_C_b37 → ('20', 12345)."""
    parts = snpid.split("_")
    if len(parts) >= 2:
        chrom = parts[0].replace("chr", "")
        try:
            return chrom, int(parts[1])
        except ValueError:
            return None, None
    return None, None


def load_annotations():
    """Return {anno_name: DataFrame[chrom, start, end]} for the 17 retained."""
    out = {}
    for fn in sorted(os.listdir(ANNO_DIR)):
        if not fn.endswith(".bed"):
            continue
        name = fn[:-4]
        if name in DROP_ANNOS:
            continue
        df = pd.read_csv(os.path.join(ANNO_DIR, fn), sep="\t", header=None,
                         names=["chrom", "start", "end"])
        df["chrom"] = df["chrom"].astype(str).str.replace("chr", "", regex=False)
        out[name] = df
    return out


def load_pip(path):
    """Return DataFrame with SNPID + pip_all columns, or None if unreadable."""
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, sep="\t")
    snp_col = "SNPID" if "SNPID" in df.columns else ("snp" if "snp" in df.columns else None)
    if snp_col is None:
        return None
    pip_col = "pip_all" if "pip_all" in df.columns else (
              "pip"     if "pip"     in df.columns else None)
    if pip_col is None:
        return None
    df = df[[snp_col, pip_col]].rename(columns={snp_col: "SNPID", pip_col: "pip_all"})
    df["pip_all"] = np.clip(df["pip_all"].astype(float), 0.0, 1.0)
    return df


def annotate_snps(snp_df, anno_df):
    """Return a 0/1 array of length len(snp_df) indicating SNPs that fall
    inside any annotation interval."""
    pos = snp_df[["chrom_num", "pos"]].copy()
    pos["idx"] = np.arange(len(pos))
    y = np.zeros(len(pos), dtype=np.int8)

    anno_by_chrom = anno_df.groupby("chrom")
    for chrom, sub in pos.groupby("chrom_num"):
        if chrom not in anno_by_chrom.groups:
            continue
        regions = anno_by_chrom.get_group(chrom)
        starts = regions["start"].to_numpy()
        ends   = regions["end"].to_numpy()
        for _, row in sub.iterrows():
            if pd.isna(row["pos"]):
                continue
            if np.any((row["pos"] >= starts) & (row["pos"] <= ends)):
                y[int(row["idx"])] = 1
    return y


def fit_enrichment(pip_vec, y):
    """Logistic regression: pip ~ 1 + y. Return (est, se, converged, reg)
    where reg=1 if regularized fit was used."""
    X = sm.add_constant(y.astype(float))
    model = sm.Logit(pip_vec, X)
    try:
        res = model.fit(disp=False, warn_convergence=False)
        reg = 0
    except Exception:
        res = model.fit_regularized(disp=False, warn_convergence=False)
        reg = 1
    est = float(res.params[1])
    se  = float(res.bse[1]) if hasattr(res, "bse") else np.nan
    converged = int(res.mle_retvals.get("converged", 1)) if hasattr(res, "mle_retvals") else 1
    return est, se, converged, reg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", required=True)
    ap.add_argument("--out",  required=True, help="Output TSV path")
    args = ap.parse_args()
    gene = args.gene

    annos = load_annotations()
    print(f"Loaded {len(annos)} annotations")

    rows = []
    for method, path_tpl in PIP_PATHS.items():
        path = path_tpl.format(gene=gene)
        df = load_pip(path)
        if df is None:
            print(f"  [{method}] pip file missing or malformed at {path}; skipping all annos")
            for anno in annos:
                rows.append({"gene": gene, "method": method, "anno": anno,
                             "est": np.nan, "se": np.nan, "or": np.nan,
                             "ci_lower": np.nan, "ci_upper": np.nan,
                             "converged": 0, "reg": 0, "n_snps": 0, "n_anno": 0})
            continue

        positions = df["SNPID"].apply(parse_snpid)
        df["chrom_num"] = [p[0] for p in positions]
        df["pos"]       = [p[1] for p in positions]
        pip_vec = df["pip_all"].to_numpy()

        for anno_name, anno_df in annos.items():
            y = annotate_snps(df, anno_df)
            n_anno = int(y.sum())
            n_snps = len(df)

            if n_anno == 0 or n_anno == n_snps:
                rows.append({"gene": gene, "method": method, "anno": anno_name,
                             "est": np.nan, "se": np.nan, "or": np.nan,
                             "ci_lower": np.nan, "ci_upper": np.nan,
                             "converged": 0, "reg": 0, "n_snps": n_snps, "n_anno": n_anno})
                continue

            try:
                est, se, conv, reg = fit_enrichment(pip_vec, y)
            except Exception as exc:
                print(f"  [{method}/{anno_name}] fit failed: {exc}")
                rows.append({"gene": gene, "method": method, "anno": anno_name,
                             "est": np.nan, "se": np.nan, "or": np.nan,
                             "ci_lower": np.nan, "ci_upper": np.nan,
                             "converged": 0, "reg": 0, "n_snps": n_snps, "n_anno": n_anno})
                continue

            if not np.isnan(se):
                or_val = float(np.exp(est))
                lo = float(np.exp(est - 1.96 * se))
                hi = float(np.exp(est + 1.96 * se))
            else:
                or_val = lo = hi = np.nan
            rows.append({"gene": gene, "method": method, "anno": anno_name,
                         "est": round(est, 4),
                         "se":  round(se,  4) if not np.isnan(se) else np.nan,
                         "or":  round(or_val, 4) if not np.isnan(or_val) else np.nan,
                         "ci_lower": round(lo, 4) if not np.isnan(lo) else np.nan,
                         "ci_upper": round(hi, 4) if not np.isnan(hi) else np.nan,
                         "converged": conv, "reg": reg,
                         "n_snps": n_snps, "n_anno": n_anno})

    out_df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    out_df.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out}  rows={len(out_df)}")


if __name__ == "__main__":
    main()
