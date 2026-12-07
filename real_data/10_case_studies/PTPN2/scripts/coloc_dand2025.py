#!/usr/bin/env python3
"""PTPN2 case study: conditional analysis and colocalisation of the OneK1K
PTPN2 eQTL with the Dand 2025 psoriasis GWAS (GCST90472771, European,
36,466 cases / 458,078 controls, GRCh37).

The GWAS file gives beta and standard error, so z = beta / se and the
variance of the log odds ratio is se^2 (no approximation from sample size).

Inputs
  PTPN2/data/dand2025_GCST90472771_chr18_12200k_13500k_b37.tsv
  <GENO>/ENSG00000175354.{geno.resid.tsv,pheno.resid.m.tsv,bim,bed,fam,scfm.pip.all.tsv}
  01_run_methods/output/scfm_unified/ENSG00000175354.scfm.checknull.pip.all.tsv

Outputs (PTPN2/output/)
  dand2025_summary.txt   everything printed below
  dand2025_merged.tsv    per-SNP GWAS z, conditional z, PIPs, eQTL z, LD
  dand2025_coloc.tsv     coloc posteriors per cell type
  dand2025_gwas_plot.tsv chrom / pos / p for the locus figure (all GWAS variants)

Notes
  * LD is the correlation of the residualised OneK1K genotypes (n = 740):
    in-sample for the eQTL, a reference panel for the GWAS.
  * GWAS variants are matched to ours on position and alleles. Indels and
    other variants absent from the eQTL SNP set are dropped from the joint
    analysis; the strongest of them are listed in the summary.
  * Colocalisation is the coloc.abf model (Giambartolomei 2014) re-implemented
    with the package defaults: p1 = p2 = 1e-4, p12 = 1e-5, prior sd 0.2 for
    case-control and 0.15 * sd(Y) for expression.
"""
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp

GENE = "ENSG00000175354"
ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data"
GENO = f"/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype/{GENE}"
GWAS = f"{ROOT}/10_case_studies/PTPN2/data/dand2025_GCST90472771_chr18_12200k_13500k_b37.tsv"
SCFM = f"{ROOT}/01_run_methods/output/scfm_unified/{GENE}.scfm.checknull.pip.all.tsv"
OUT = f"{ROOT}/10_case_studies/PTPN2/output"
CTS = ["BIN", "BMem", "DC", "MonoC", "MonoNC", "NK", "Plasma", "T4", "T8"]
ACTIVE = ["T4", "T8", "NK", "BMem", "DC"]
LEAD = "rs559406 scFM lead"
OTHER = "rs1893217 IBD/T1D signal"
KEY = {LEAD: 12857002, OTHER: 12809340, "rs2542151 Crohn's signal": 12779947}

os.makedirs(OUT, exist_ok=True)
_log = open(f"{OUT}/dand2025_summary.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _log.write(s + "\n")


def a1_freq_from_bed(prefix, n_snp, n_sample):
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8)
    assert raw[0] == 0x6C and raw[1] == 0x1B and raw[2] == 1, "not SNP-major bed"
    g = raw[3:].reshape(n_snp, (n_sample + 3) // 4)
    codes = np.stack([(g >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(n_snp, -1)[:, :n_sample]
    a1 = np.where(codes == 0, 2, np.where(codes == 2, 1, 0)).astype(float)
    ok = codes != 1
    return (a1 * ok).sum(1) / (2 * ok.sum(1))


def log_abf(z, V, W):
    r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z * z)


def coloc_abf(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    h = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                  np.log(p1) + np.log(p2) + np.log(np.exp(s1 + s2 - s12) - 1) + s12
                  if s1 + s2 > s12 else -np.inf,
                  np.log(p12) + s12])
    return np.exp(h - logsumexp(h))


# ---------------------------------------------------------------- load
bim = pd.read_csv(f"{GENO}/{GENE}.bim", sep="\t", header=None,
                  names=["chr", "id", "cm", "pos", "a1", "a2"])
n_fam = sum(1 for _ in open(f"{GENO}/{GENE}.fam"))
snp = pd.read_csv(f"{GENO}/{GENE}.scfm.pip.all.tsv", sep="\t")
X = pd.read_csv(f"{GENO}/{GENE}.geno.resid.tsv", sep="\t", header=None).to_numpy(float)
Y = pd.read_csv(f"{GENO}/{GENE}.pheno.resid.m.tsv", sep="\t", header=None).to_numpy(float)
assert X.shape[1] == len(bim) == len(snp) and (bim.id.values == snp.SNPID.values).all()
assert Y.shape[1] == len(CTS)
assert open(f"{GENO}/{GENE}.cell_types.txt").read().split() == CTS
bim["f_a1"] = a1_freq_from_bed(f"{GENO}/{GENE}", len(bim), n_fam)
X = X - X.mean(0)
Xs = X / X.std(0)

skew = stats.skew(Xs, axis=0)
informative = np.abs(bim.f_a1 - 0.5) > 0.15
agree_a1 = np.mean(np.sign(skew[informative]) == np.sign(0.5 - bim.f_a1[informative]))
counts_a1 = agree_a1 > 0.5
say(f"genotype columns: {X.shape[1]} SNPs, {X.shape[0]} donors; bed donors {n_fam}")
say(f"counted allele = bim {'A1' if counts_a1 else 'A2'} "
    f"(skew agrees with A1-counted in {agree_a1:.1%} of {informative.sum()} SNPs)")
assert agree_a1 > 0.95 or agree_a1 < 0.05, "allele convention is not uniform"
bim["counted"] = bim.a1 if counts_a1 else bim.a2
bim["other"] = bim.a2 if counts_a1 else bim.a1
bim["f_counted"] = bim.f_a1 if counts_a1 else 1 - bim.f_a1
bim["col"] = np.arange(len(bim))
scfm = pd.read_csv(SCFM, sep="\t")[["SNPID", "pip_all"]].rename(
    columns={"SNPID": "id", "pip_all": "scfm_pip"})
bim = bim.merge(scfm, on="id", how="left")

gw = pd.read_csv(GWAS, sep="\t").rename(columns={
    "base_pair_location": "pos", "standard_error": "se", "p_value": "p"})
gw = gw[(gw.se > 0) & gw.beta.notna()].copy()
gw["z_raw"] = gw.beta / gw.se
gw[["chromosome", "pos", "p"]].rename(columns={"chromosome": "chrom"}).to_csv(
    f"{OUT}/dand2025_gwas_plot.tsv", sep="\t", index=False)

m = bim.merge(gw, on="pos", how="inner")
same = (m.effect_allele == m.counted) & (m.other_allele == m.other)
flip = (m.effect_allele == m.other) & (m.other_allele == m.counted)
say(f"GWAS variants in slice {len(gw)}; position match {len(m)}; "
    f"allele match {int((same | flip).sum())} (flipped {int(flip.sum())})")
m = m[same | flip].copy()
m["z_gwas"] = np.where(flip[same | flip], -m.z_raw, m.z_raw)
m = m.sort_values("pos").reset_index(drop=True)

# strongest GWAS variants that are not in our SNP set
miss = gw[~gw.pos.isin(m.pos)].sort_values("p").head(5)
say("\nstrongest GWAS variants absent from the eQTL SNP set (cannot be analysed jointly):")
for _, r in miss.iterrows():
    say(f"  chr18:{int(r.pos)} {r.effect_allele}/{r.other_allele} p = {r.p:.1e} "
        f"(effective N {r.cum_eff_sample_size:.0f})")

cols = m.col.values
R = np.corrcoef(Xs[:, cols], rowvar=False)
z = m.z_gwas.values
idx = {k: int(np.where(m.pos.values == p)[0][0]) for k, p in KEY.items()}
i_ld, i_ot = idx[LEAD], idx[OTHER]

# ---------------------------------------------------------------- GWAS
m["V_gwas"] = m.se ** 2
W_G = 0.2 ** 2
m["labf_gwas"] = log_abf(z, m.V_gwas.values, W_G)
m["gwas_pip"] = np.exp(m.labf_gwas - logsumexp(m.labf_gwas))
top = int(np.argmax(np.abs(z)))
say("\n== GWAS (Dand 2025) at the key variants; z is for the counted allele")
say(f"{'variant':28s} {'counted':>7s} {'freq':>5s} {'z':>7s} {'p':>9s} {'r2 with lead':>12s} {'PIP(1 causal)':>13s}")
for k, i in idx.items():
    say(f"{k:28s} {m.counted[i]:>7s} {m.f_counted[i]:5.2f} {z[i]:+7.2f} {m.p[i]:9.1e} "
        f"{R[i_ld, i]**2:12.3f} {m.gwas_pip[i]:13.3f}")
say(f"top matched SNP: {m.id[top]} z {z[top]:+.2f} p {m.p[top]:.1e}")
hi = np.where((R[i_ld] ** 2 >= 0.8) & (np.arange(len(m)) != i_ld))[0]
say(f"matched SNPs with r2 >= 0.8 to the lead: {len(hi)}"
    + ("" if len(hi) == 0 else " -> " + ", ".join(f"{m.id[j]} (r2 {R[i_ld, j]**2:.2f}, p {m.p[j]:.1e})" for j in hi)))


def cond(a, b):
    zc = (z[a] - R[a, b] * z[b]) / np.sqrt(1 - R[a, b] ** 2)
    return zc, 2 * stats.norm.sf(abs(zc))


say("\n== conditional tests (summary statistics + OneK1K LD)")
for a, b, la, lb in [(i_ld, i_ot, "lead", "other signal"), (i_ot, i_ld, "other signal", "lead")]:
    zc, pc = cond(a, b)
    say(f"{la:12s} given {lb:12s}: z = {zc:+.2f}, p = {pc:.2g}")
den = np.sqrt(np.clip(1 - R[:, i_ld] ** 2, 1e-12, None))
zc = (z - R[:, i_ld] * z[i_ld]) / den
zc[np.abs(R[:, i_ld]) > 0.95] = 0.0
m["z_gwas_cond_lead"] = zc
j = int(np.argmax(np.abs(zc)))
say(f"after conditioning on the lead: strongest remaining {m.id[j]} z = {zc[j]:+.2f}, "
    f"p = {2*stats.norm.sf(abs(zc[j])):.2g}, r2 with lead {R[i_ld, j]**2:.2f}, "
    f"r2 with other signal {R[i_ot, j]**2:.2f}")

o = np.argsort(-m.gwas_pip.values)
k95 = int(np.searchsorted(np.cumsum(m.gwas_pip.values[o]), 0.95) + 1)
say(f"\n== GWAS 95% credible set (one causal variant, matched SNPs only): {k95} SNP(s)")
for jj in o[:max(k95, 3)]:
    say(f"  {m.id[jj]}  PIP {m.gwas_pip[jj]:.3f}  r2 with lead {R[i_ld, jj]**2:.2f}"
        + ("  <- in set" if jj in set(o[:k95]) else ""))

# ---------------------------------------------------------------- eQTL + coloc
say("\n== colocalisation with the PTPN2 eQTL, per cell type (coloc.abf model)")
say(f"SNPs used: {len(m)}; * = cell type scFM calls active")
say(f"{'CT':8s} {'top eQTL SNP':>24s} {'-log10p':>8s} {'lead z':>7s} {'lead p':>8s} "
    f"{'H0':>6s} {'H1':>6s} {'H2':>6s} {'H3':>6s} {'H4':>6s} {'lead SNP.PP.H4':>14s}")
Xm = X[:, cols]
n = X.shape[0]
xtx = (Xm * Xm).sum(0)
rows = []
for jct, ct in enumerate(CTS):
    y = Y[:, jct] - Y[:, jct].mean()
    b = Xm.T @ y / xtx
    se = np.sqrt(((y * y).sum() - b * b * xtx) / (n - 2) / xtx)
    ze = b / se
    m[f"z_eqtl_{ct}"] = ze
    l_e = log_abf(ze, se ** 2, (0.15 * y.std()) ** 2)
    pp = coloc_abf(m.labf_gwas.values, l_e)
    snp_pp = np.exp(m.labf_gwas.values + l_e - logsumexp(m.labf_gwas.values + l_e))
    t = int(np.argmax(np.abs(ze)))
    pmin = 2 * stats.t.sf(abs(ze[t]), n - 2)
    plead = 2 * stats.t.sf(abs(ze[i_ld]), n - 2)
    say(f"{ct + ('*' if ct in ACTIVE else ''):8s} {m.id[t]:>24s} {-np.log10(pmin):8.2f} "
        f"{ze[i_ld]:+7.2f} {plead:8.1e} " + " ".join(f"{v:6.3f}" for v in pp)
        + f" {snp_pp[i_ld]:14.3f}")
    rows.append(dict(cell_type=ct, scfm_active=ct in ACTIVE, top_eqtl_snp=m.id[t],
                     top_eqtl_neglog10p=-np.log10(pmin), z_eqtl_lead=ze[i_ld], p_eqtl_lead=plead,
                     PP_H0=pp[0], PP_H1=pp[1], PP_H2=pp[2], PP_H3=pp[3], PP_H4=pp[4],
                     lead_snp_pp=snp_pp[i_ld]))
pd.DataFrame(rows).to_csv(f"{OUT}/dand2025_coloc.tsv", sep="\t", index=False)

m["scfm_pip"] = m.scfm_pip.fillna(0.0)
say(f"\n== CLPP = sum(scFM PIP x GWAS PIP) = {(m.scfm_pip * m.gwas_pip).sum():.3f} "
    f"(GWAS PIP at lead = {m.gwas_pip[i_ld]:.3f}, scFM PIP = {m.scfm_pip[i_ld]:.3f})")

say(f"\n== direction at rs559406 (counted allele {m.counted[i_ld]}, frequency {m.f_counted[i_ld]:.2f})")
say(f"psoriasis z = {z[i_ld]:+.2f}; PTPN2 eQTL z: "
    + ", ".join(f"{ct} {m[f'z_eqtl_{ct}'][i_ld]:+.1f}" for ct in CTS))

# joint eQTL model: lead vs the other autoimmune signal
say("\n== joint eQTL model, lead + other signal (p-values)")
for ct in ACTIVE:
    y = Y[:, CTS.index(ct)]
    y = y - y.mean()
    A = np.column_stack([np.ones(n), Xm[:, i_ld], Xm[:, i_ot]])
    be = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ be
    cov = res @ res / (n - 3) * np.linalg.inv(A.T @ A)
    pj = 2 * stats.t.sf(np.abs(be / np.sqrt(np.diag(cov))), n - 3)
    say(f"{ct:5s} lead p = {pj[1]:.1e}   other signal p = {pj[2]:.2g}")

m["r2_with_lead"] = R[i_ld] ** 2
keep = (["id", "pos", "counted", "other", "f_counted", "p", "z_gwas", "V_gwas", "gwas_pip",
         "z_gwas_cond_lead", "scfm_pip", "r2_with_lead"] + [f"z_eqtl_{ct}" for ct in CTS])
m[keep].to_csv(f"{OUT}/dand2025_merged.tsv", sep="\t", index=False)
say(f"\nwrote {OUT}/dand2025_summary.txt, dand2025_merged.tsv, dand2025_coloc.tsv, dand2025_gwas_plot.tsv")
_log.close()
