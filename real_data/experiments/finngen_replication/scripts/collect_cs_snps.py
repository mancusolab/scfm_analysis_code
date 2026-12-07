#!/usr/bin/env python3
"""Collect the credible set SNPs of scFM, SuSiE, mvSuSiE and CASE into one table.

One row per (method, gene, credible set, SNP). Positions and alleles come from
the per-gene plink .bim (b37). The counted allele is the allele the genotype
dosage counts: the first allele of the SNP ID, column 6 of the .bim.

Outputs (in --out-dir):
  cs_snps.tsv         method gene cell_type cs_id signal snp_index snp_id chrom
                      pos_b37 counted_allele other_allele weight is_lead
  cs_snps.b37.bed     unique SNPs, BED6, input of liftOver
  collect_summary.tsv genes, credible sets and SNP rows per method
"""
import argparse
import csv
import os
from collections import defaultdict


def read_rows(path, header):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r]
    return rows[1:] if header else rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-list", required=True)
    ap.add_argument("--geno-dir", required=True)
    ap.add_argument("--scfm-dir", required=True)
    ap.add_argument("--susie-dir", required=True)
    ap.add_argument("--mvsusie-dir", required=True)
    ap.add_argument("--case-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    genes = [l.strip() for l in open(a.gene_list) if l.strip()]
    n_cs = defaultdict(int)
    n_rows = defaultdict(int)
    n_genes = defaultdict(int)
    n_allele_mismatch = 0
    bed = {}

    out = open(os.path.join(a.out_dir, "cs_snps.tsv"), "w")
    out.write("method\tgene\tcell_type\tcs_id\tsignal\tsnp_index\tsnp_id\tchrom\t"
              "pos_b37\tcounted_allele\tother_allele\tweight\tis_lead\n")

    for g in genes:
        gd = os.path.join(a.geno_dir, g)
        # (method, cell_type, cs_id) -> list of (snp_index, weight, signal)
        sets = defaultdict(list)

        # scFM: header; SNPIndex 0-based; weight = alpha of the effect
        for r in read_rows(os.path.join(a.scfm_dir, f"{g}.check_null.cs.tsv"), True):
            sets[("scFM", "NA", r[4])].append((int(r[1]), float(r[2]), "NA"))

        # SuSiE: one file per cell type, no header; SNPIndex 0-based
        ct_file = os.path.join(gd, f"{g}.cell_types.txt")
        cts = open(ct_file).read().split() if os.path.exists(ct_file) else []
        for j, ct in enumerate(cts):
            f = os.path.join(a.susie_dir, f"{g}.susie.res.cs.celltype{j}.tsv")
            for r in read_rows(f, False):
                sets[("SuSiE", ct, r[1])].append((int(r[2]), float(r[3]), "NA"))

        # mvSuSiE: no header; SNP index 1-based in the file, 0-based here
        for r in read_rows(os.path.join(a.mvsusie_dir, f"{g}.mvsusie.res.cs.pip.tsv"), False):
            sets[("mvSuSiE", "NA", r[1])].append((int(r[2]) - 1, float(r[3]), "NA"))

        # CASE: per cell type credible sets; signal = merged signal across cell types
        for r in read_rows(os.path.join(a.case_dir, f"{g}.case.cs_ct.tsv"), True):
            sets[("CASE", r[0], r[1])].append((int(r[2]), float(r[3]), r[4]))

        if not sets:
            continue
        bim = [l.split() for l in open(os.path.join(gd, f"{g}.bim"))]
        for m in {k[0] for k in sets}:
            n_genes[m] += 1
        for (method, ct, cs), snps in sets.items():
            n_cs[method] += 1
            lead = max(snps, key=lambda s: s[1])[0]
            for idx, w, sig in snps:
                chrom, snp_id, _, pos, a1, a2 = bim[idx]
                if snp_id.split("_")[2] != a2:
                    n_allele_mismatch += 1
                chrom = "chr" + chrom.replace("chr", "")
                out.write(f"{method}\t{g}\t{ct}\t{cs}\t{sig}\t{idx}\t{snp_id}\t{chrom}\t"
                          f"{pos}\t{a2}\t{a1}\t{w:.6g}\t{int(idx == lead)}\n")
                n_rows[method] += 1
                bed[snp_id] = (chrom, int(pos))
    out.close()

    with open(os.path.join(a.out_dir, "cs_snps.b37.bed"), "w") as fh:
        for snp_id, (chrom, pos) in sorted(bed.items(), key=lambda kv: kv[1]):
            fh.write(f"{chrom}\t{pos - 1}\t{pos}\t{snp_id}\t0\t+\n")

    with open(os.path.join(a.out_dir, "collect_summary.tsv"), "w") as fh:
        fh.write("method\tn_genes_with_cs\tn_cs\tn_snp_rows\n")
        for m in ("SuSiE", "mvSuSiE", "CASE", "scFM"):
            fh.write(f"{m}\t{n_genes[m]}\t{n_cs[m]}\t{n_rows[m]}\n")
        fh.write(f"# genes scanned: {len(genes)}; unique SNPs: {len(bed)}; "
                 f"rows where SNP ID first allele != bim column 6: {n_allele_mismatch}\n")
    print(open(os.path.join(a.out_dir, "collect_summary.tsv")).read())


if __name__ == "__main__":
    main()
