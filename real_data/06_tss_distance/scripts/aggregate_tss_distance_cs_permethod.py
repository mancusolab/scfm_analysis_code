"""Per-method CS-member TSS-distance aggregator.

Universe = each method's own pruned eGene set (NOT the 4-way consensus).
Within-method fractions are the right denominator: restricting to the
consensus throws away each method's unique discoveries.

Sources (per gene), keyed by method-specific eGene list:
  scfm    : <v2>/01_run_methods/output/scfm/{gene}.check_null.cs.tsv
            (header: gene_id SNPIndex alpha c_alpha CSIndex pip_all pip_cs)
            eGene list: 04_egenes/output/egenes_scfm.txt
  mvsusie : <v2>/01_run_methods/output/mvsusie/{gene}.mvsusie.res.cs.pip.tsv
            (no header: gene CS SNPIndex PIP; SNPIndex is 1-based)
            eGene list: 04_egenes/output/egenes_mvsusie.txt
  cafeh   : <v2>/01_run_methods/output/cafeh/{gene}.cafeh.cs.tsv
            (header: gene CSIndex SNPIndex pip purity)
            eGene list: 04_egenes/output/egenes_cafeh.txt (skipped when absent)
  susie   : <v2>/01_run_methods/output/susie/{gene}.susie.res.cs.pip.tsv
            eGene list: 04_egenes/output/egenes_susie.txt
SNPIndex is written 0-based in the output for every method.

Output: <root>/output/all_cs_pip_with_tss_distance_permethod.tsv
        columns: gene method CS SNPIndex SNPID chrom pos strand
                 distance_to_tss pip
"""

import os
import re
import pandas as pd
import numpy as np

# Fits on the corrected expression residuals (docs/real_data_resid_fix_rerun.md).
# EGENES_DIR / SCFM_CS_DIR / SUSIE_DIR / MVSUSIE_DIR / CAFEH_DIR / OUT_FILE
# overridable from the environment; a method whose eGene list is absent is skipped.
ROOT       = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/06_tss_distance"
EGENES_DIR = os.environ.get("EGENES_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/output")
GENE_INFO  = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/gene_info_grch37_genecode_with_strand.tsv"
SCFM_CS    = os.environ.get("SCFM_CS_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
SUSIE_DIR  = os.environ.get("SUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/susie")
MVSUSIE_DIR = os.environ.get("MVSUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/mvsusie")
CAFEH_DIR  = os.environ.get("CAFEH_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/cafeh")
GENO_DIR   = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
OUT_FILE   = os.environ.get("OUT_FILE", f"{ROOT}/output/all_cs_pip_with_tss_distance_permethod.tsv")

# (cs_path_template, has_header, cs_col, snp_col, pip_col, egene_list_path)
# GENO_DIR is read for the .bim files only (genotype inputs).
METHOD_CONFIG = {
    "scfm":    (f"{SCFM_CS}/{{gene}}.check_null.cs.tsv",                                   True,  4, 1, 5, f"{EGENES_DIR}/egenes_scfm.txt"),
    "mvsusie": (f"{MVSUSIE_DIR}/{{gene}}.mvsusie.res.cs.pip.tsv",                          False, 1, 2, 3, f"{EGENES_DIR}/egenes_mvsusie.txt"),
    "cafeh":   (f"{CAFEH_DIR}/{{gene}}.cafeh.cs.tsv",                                      True,  1, 2, 3, f"{EGENES_DIR}/egenes_cafeh.txt"),
    "susie":   (f"{SUSIE_DIR}/{{gene}}.susie.res.cs.pip.tsv",                              False, 1, 2, 5, f"{EGENES_DIR}/egenes_susie.txt"),
}
METHOD_CONFIG = {m: c for m, c in METHOD_CONFIG.items() if os.path.exists(c[-1])}
SNP_INDEX_BASE = {"mvsusie": 1}   # index of the first SNP in the method's file; 0 otherwise
for _p in (SCFM_CS, SUSIE_DIR, MVSUSIE_DIR, CAFEH_DIR):
    if "_archive" in _p or _p.startswith(GENO_DIR):
        raise SystemExit(f"result folder not allowed: {_p}")

SNPID_RE = re.compile(r"^chr([0-9XYM]+)_(\d+)_[ACGT]+_[ACGT]+_b37$")


def load_gene_info(path):
    info = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            gene_id = p[0]
            chrom   = p[1]
            strand  = p[5]
            start   = int(p[6])
            end     = int(p[7])
            tss = start if strand == "+" else end
            info[gene_id] = (chrom, strand, tss)
    return info


def load_bim_snpids(path):
    snpids = []
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                snpids.append(parts[1])
    return snpids


def parse_snpid(snpid):
    m = SNPID_RE.match(snpid)
    if not m:
        return None, None
    return m.group(1), int(m.group(2))


def load_genes(path):
    with open(path) as f:
        return [g.strip() for g in f if g.strip()]


def main():
    os.makedirs(os.path.dirname(OUT_FILE), exist_ok=True)
    print(f"Loading gene info: {GENE_INFO}")
    gene_info = load_gene_info(GENE_INFO)
    print(f"  {len(gene_info)} genes loaded")

    miss_info = miss_cs_file = miss_bim = bad_snp = 0
    method_counts = {m: 0 for m in METHOD_CONFIG}
    method_genes  = {m: 0 for m in METHOD_CONFIG}
    total = 0

    with open(OUT_FILE, "w") as outf:
        outf.write("gene\tmethod\tCS\tSNPIndex\tSNPID\tchrom\tpos\tstrand\tdistance_to_tss\tpip\n")

        for method, (tpl, has_header, cs_col, snp_col, pip_col, egenes_path) in METHOD_CONFIG.items():
            genes = load_genes(egenes_path)
            print(f"\n=== {method} : {len(genes)} eGenes ===")

            for i, gene in enumerate(genes, 1):
                if gene not in gene_info:
                    miss_info += 1
                    continue
                chrom_g, strand, tss = gene_info[gene]
                sign = 1 if strand == "+" else -1

                bim = f"{GENO_DIR}/{gene}/{gene}.bim"
                if not os.path.exists(bim):
                    miss_bim += 1
                    continue
                snpids = load_bim_snpids(bim)

                path = tpl.format(gene=gene)
                if not os.path.exists(path) or os.path.getsize(path) == 0:
                    miss_cs_file += 1
                    continue
                df = pd.read_csv(path, sep="\t", header=None, skiprows=1 if has_header else 0)
                if df.shape[1] < 4:
                    miss_cs_file += 1
                    continue
                snp_num = pd.to_numeric(df.iloc[:, snp_col], errors="coerce")
                pip_num = pd.to_numeric(df.iloc[:, pip_col], errors="coerce")
                ok_rows = snp_num.notna() & pip_num.notna()
                bad_in_file = int((~ok_rows).sum())
                if bad_in_file:
                    bad_snp += bad_in_file
                df = df.loc[ok_rows].reset_index(drop=True)
                if len(df) == 0:
                    continue
                cs_idx   = df.iloc[:, cs_col].astype(str).str.replace("L", "", regex=False)
                snp_idxs = pd.to_numeric(df.iloc[:, snp_col]).astype(int).to_numpy() - SNP_INDEX_BASE.get(method, 0)
                pips     = pd.to_numeric(df.iloc[:, pip_col]).astype(float).to_numpy()

                ok = (snp_idxs >= 0) & (snp_idxs < len(snpids))

                rows = []
                for k in range(len(df)):
                    if not ok[k]:
                        bad_snp += 1
                        continue
                    sid = snpids[snp_idxs[k]]
                    ch, pos = parse_snpid(sid)
                    if ch is None:
                        bad_snp += 1
                        continue
                    d = sign * (pos - tss)
                    rows.append((gene, method, cs_idx.iloc[k], int(snp_idxs[k]),
                                 sid, ch, pos, strand, d, float(pips[k])))
                if rows:
                    sub = pd.DataFrame(rows, columns=[
                        "gene","method","CS","SNPIndex","SNPID","chrom","pos",
                        "strand","distance_to_tss","pip",
                    ])
                    sub.to_csv(outf, sep="\t", header=False, index=False)
                    method_counts[method] += len(sub)
                    method_genes[method]  += 1
                    total += len(sub)
                if i % 500 == 0:
                    print(f"  {method}: {i}/{len(genes)}  rows so far={method_counts[method]}")

    print(f"\nWrote {OUT_FILE}  total rows={total}")
    print(f"  miss_info_genes={miss_info}  miss_bim={miss_bim}  miss_cs_file={miss_cs_file}  bad_snp={bad_snp}")
    print("Per-method (rows | genes contributing):")
    for m in METHOD_CONFIG:
        print(f"  {m:10s}  rows={method_counts[m]:>8d}  genes={method_genes[m]:>5d}")


if __name__ == "__main__":
    main()
