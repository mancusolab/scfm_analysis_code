"""Meta-analyze per-gene enrichment results across the 4-method consensus
gene set, using inverse-variance weighting per (method, annotation).

Inputs : per-gene TSVs in <root>/output/per_gene/<gene>.enrichment.tsv
Outputs: <root>/output/all_genes_enrichment_master.tsv  (concat of inputs)
         <root>/output/meta_enrichment_by_method_anno.tsv  (one row per
            (method, anno) with meta OR + 95% CI + p-value + heterogeneity).
"""

import os
import glob
import math
import pandas as pd
import numpy as np
from scipy import stats

ROOT       = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment"
# ENRICH_OUT overridable for side-by-side runs (CASE draft 2026-09-29:
# ENRICH_OUT=<root>/output/with_case); defaults = canonical.
OUT_BASE   = os.environ.get("ENRICH_OUT", f"{ROOT}/output")
PER_GENE   = f"{OUT_BASE}/per_gene"
MASTER_OUT = f"{OUT_BASE}/all_genes_enrichment_master.tsv"
META_OUT   = f"{OUT_BASE}/meta_enrichment_by_method_anno.tsv"


def main():
    files = sorted(glob.glob(f"{PER_GENE}/*.enrichment.tsv"))
    print(f"Concatenating {len(files)} per-gene files…")
    df = pd.concat((pd.read_csv(f, sep="\t") for f in files), ignore_index=True)
    df.to_csv(MASTER_OUT, sep="\t", index=False)
    print(f"  wrote {MASTER_OUT}  rows={len(df)}")

    # Filter to converged, finite SE, non-extreme rows.
    valid = df.dropna(subset=["est", "se"])
    valid = valid[(valid["converged"] == 1) & (valid["se"] > 0) & (valid["se"] <= 10000)]
    print(f"  valid rows for meta-analysis: {len(valid)}/{len(df)}")

    # Inverse-variance weighted average per (method, anno).
    rows = []
    for (method, anno), sub in valid.groupby(["method", "anno"]):
        w = 1.0 / sub["se"].pow(2)
        omega = float((w * sub["est"]).sum() / w.sum())
        se    = float(1.0 / math.sqrt(w.sum()))
        z     = omega / se if se > 0 else np.nan
        p     = float(2 * (1 - stats.norm.cdf(abs(z)))) if not np.isnan(z) else np.nan
        Q     = float((w * (sub["est"] - omega).pow(2)).sum())
        df_q  = max(len(sub) - 1, 0)
        I2    = max(0.0, (Q - df_q) / Q * 100) if Q > 0 else 0.0
        rows.append({
            "method":     method,
            "anno":       anno,
            "n_genes":    len(sub),
            "meta_est":   round(omega, 4),
            "meta_se":    round(se,    4),
            "meta_or":    round(math.exp(omega), 4),
            "ci_lower":   round(math.exp(omega - 1.96 * se), 4),
            "ci_upper":   round(math.exp(omega + 1.96 * se), 4),
            "z":          round(z, 4),
            "p":          p,
            "Q":          round(Q,  4),
            "I2_percent": round(I2, 2),
        })

    out = pd.DataFrame(rows).sort_values(["anno", "method"])
    out.to_csv(META_OUT, sep="\t", index=False)
    print(f"  wrote {META_OUT}  rows={len(out)}")

    print("\nTop 10 by p-value (any method, any anno):")
    print(out.sort_values("p").head(10).to_string(index=False))


if __name__ == "__main__":
    main()
