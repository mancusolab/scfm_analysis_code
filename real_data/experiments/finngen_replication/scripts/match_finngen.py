#!/usr/bin/env python3
"""Match lifted credible set SNPs to the FinnGen level 1 cis-nominal eQTL files.

A SNP matches when FinnGen has the same gene, GRCh38 position and allele pair.
FinnGen effects are for the ALT allele; BETA and the allele frequency are
re-oriented to the counted allele of the OneK1K dosage (sign = -1 when the
counted allele is the FinnGen REF). No strand-flip rescue is attempted: a
position that is present with a different allele pair is not a match.

Outputs (in --out-dir):
  snp_lift.tsv         snp_id chrom pos_b37 pos_hg38 lift_status
  finngen_matched.tsv  gene snp_id finngen_cell_type marker_id sign af_counted
                       beta_counted se pval
  cs_match.tsv         one row per credible set and FinnGen cell type
  match_summary.tsv    per method and FinnGen cell type
"""
import argparse
import csv
import gzip
import os
import subprocess
from collections import defaultdict
from multiprocessing import Pool

CELL_TYPES = ["B", "CD4_T", "CD8_T", "DC", "Mono", "NK", "PBMC"]
COMP = str.maketrans("ACGT", "TGCA")
A = None      # parsed arguments
KEYS = None   # (gene, chrom, pos_hg38) -> list of (snp_id, counted, other)


def query_cell_type(ct):
    """Stream every FinnGen row at a credible set position, keep the gene matches."""
    f = os.path.join(A.finngen_dir, f"finngen_multiome_v1.eQTL.l1.{ct}.cis_nominal.tsv.gz")
    proc = subprocess.Popen([A.tabix, "-R", A.regions, f], stdout=subprocess.PIPE, text=True)
    hits = []
    for line in proc.stdout:
        chrom, pos, _, gene, marker, af, beta, se, p = line.rstrip("\n").split("\t")
        cands = KEYS.get((gene, chrom, int(pos)))
        if not cands:
            continue
        ref, alt = marker.split("_")[2:4]
        for snp_id, counted, other in cands:
            if (counted, other) == (alt, ref):
                sign = 1
            elif (counted, other) == (ref, alt):
                sign = -1
            else:
                continue
            af, beta = float(af), float(beta)
            hits.append((gene, snp_id, ct, marker, sign,
                         af if sign == 1 else 1 - af, sign * beta, se, p))
    if proc.wait() != 0:
        raise RuntimeError(f"tabix failed for {ct}")
    return hits


def main():
    global A, KEYS
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs-snps", required=True)
    ap.add_argument("--lifted", required=True)
    ap.add_argument("--finngen-dir", required=True)
    ap.add_argument("--finngen-cis-dir", required=True)
    ap.add_argument("--tabix", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=7)
    A = ap.parse_args()

    rows = list(csv.DictReader(open(A.cs_snps), delimiter="\t"))

    # liftOver result: GRCh38 position = BED end; drop SNPs that change chromosome
    hg38 = {}
    for l in open(A.lifted):
        chrom, _, end, snp_id, _, strand = l.split()
        hg38[snp_id] = (chrom, int(end), strand)
    b37 = {r["snp_id"]: (r["chrom"], r["pos_b37"]) for r in rows}
    status = {}
    with open(os.path.join(A.out_dir, "snp_lift.tsv"), "w") as fh:
        fh.write("snp_id\tchrom\tpos_b37\tpos_hg38\tlift_status\n")
        for snp_id, (chrom, pos) in b37.items():
            if snp_id not in hg38:
                st, p38 = "unmapped", "NA"
            elif hg38[snp_id][0] != chrom:
                st, p38 = "other_chrom", "NA"
            else:
                st = "ok" if hg38[snp_id][2] == "+" else "ok_minus_strand"
                p38 = hg38[snp_id][1]
            status[snp_id] = st
            fh.write(f"{snp_id}\t{chrom}\t{pos}\t{p38}\t{st}\n")

    KEYS = defaultdict(list)
    positions = set()
    seen = set()
    for r in rows:
        k = (r["gene"], r["snp_id"])
        if k in seen or not status[r["snp_id"]].startswith("ok"):
            continue
        seen.add(k)
        chrom, pos, strand = hg38[r["snp_id"]]
        c, o = r["counted_allele"], r["other_allele"]
        if strand == "-":
            c, o = c.translate(COMP)[::-1], o.translate(COMP)[::-1]
        KEYS[(r["gene"], chrom, pos)].append((r["snp_id"], c, o))
        positions.add((chrom, pos))

    A.regions = os.path.join(A.out_dir, "cs_snps.hg38.regions.tsv")
    with open(A.regions, "w") as fh:
        for chrom, pos in sorted(positions, key=lambda x: (int(x[0][3:]) if x[0][3:].isdigit() else 99, x[1])):
            fh.write(f"{chrom}\t{pos}\t{pos}\n")

    with Pool(min(A.threads, len(CELL_TYPES))) as pool:
        res = pool.map(query_cell_type, CELL_TYPES)

    matched = defaultdict(dict)   # ct -> (gene, snp_id) -> p value
    with open(os.path.join(A.out_dir, "finngen_matched.tsv"), "w") as fh:
        fh.write("gene\tsnp_id\tfinngen_cell_type\tmarker_id\tsign\taf_counted\t"
                 "beta_counted\tse\tpval\n")
        for hits in res:
            for h in hits:
                fh.write("\t".join(str(x) for x in h[:5]) + f"\t{h[5]:.6g}\t{h[6]:.6g}\t{h[7]}\t{h[8]}\n")
                matched[h[2]][(h[0], h[1])] = float(h[8])

    # genes FinnGen tested in each cell type (gene-level ACAT files list every tested gene)
    tested = {}
    for ct in CELL_TYPES:
        f = os.path.join(A.finngen_cis_dir, f"finngen_multiome_v1.eQTL.l1.{ct}.cis_acat.tsv.gz")
        with gzip.open(f, "rt") as fh:
            next(fh)
            tested[ct] = {l.split("\t", 1)[0] for l in fh}

    cs = defaultdict(list)
    for r in rows:
        cs[(r["method"], r["gene"], r["cell_type"], r["cs_id"])].append(r)

    summ = defaultdict(lambda: defaultdict(int))
    with open(os.path.join(A.out_dir, "cs_match.tsv"), "w") as fh:
        fh.write("method\tgene\tcell_type\tcs_id\tcs_size\tn_lifted\tlead_snp\tfinngen_cell_type\t"
                 "gene_tested\tlead_matched\tn_matched\tbest_snp\tbest_pval\n")
        for (method, gene, ct0, cs_id), snps in cs.items():
            lead = next(s["snp_id"] for s in snps if s["is_lead"] == "1")
            ids = {s["snp_id"] for s in snps}
            n_lift = sum(status[i].startswith("ok") for i in ids)
            for ct in CELL_TYPES:
                m = matched[ct]
                hit = {i: m[(gene, i)] for i in ids if (gene, i) in m}
                best = min(hit, key=hit.get) if hit else "NA"
                gt = int(gene in tested[ct])
                fh.write(f"{method}\t{gene}\t{ct0}\t{cs_id}\t{len(ids)}\t{n_lift}\t{lead}\t{ct}\t{gt}\t"
                         f"{int(lead in hit)}\t{len(hit)}\t{best}\t{hit.get(best, 'NA')}\n")
                s = summ[(method, ct)]
                s["n_cs"] += 1
                s["n_cs_gene_tested"] += gt
                s["n_cs_lead_matched"] += int(lead in hit)
                s["n_cs_any_matched"] += int(bool(hit))
                s["n_snps"] += len(ids)
                s["n_snps_lifted"] += n_lift
                s["n_snps_matched"] += len(hit)

    cols = ["n_cs", "n_cs_gene_tested", "n_cs_lead_matched", "n_cs_any_matched",
            "n_snps", "n_snps_lifted", "n_snps_matched"]
    with open(os.path.join(A.out_dir, "match_summary.tsv"), "w") as fh:
        fh.write("method\tfinngen_cell_type\t" + "\t".join(cols) + "\n")
        for method in ("SuSiE", "mvSuSiE", "CASE", "scFM"):
            for ct in CELL_TYPES:
                fh.write(f"{method}\t{ct}\t" + "\t".join(str(summ[(method, ct)][c]) for c in cols) + "\n")
    n_ok = sum(v.startswith("ok") for v in status.values())
    print(f"unique SNPs {len(status)}, lifted {n_ok}, "
          f"minus strand {sum(v == 'ok_minus_strand' for v in status.values())}")
    print(open(os.path.join(A.out_dir, "match_summary.tsv")).read())


if __name__ == "__main__":
    main()
