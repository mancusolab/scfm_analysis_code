"""PTPN2 panel C: scFM p_i vs mvSuSiE lfsr per cell type, two aligned tracks
with the active-cell-type cutoffs, for the credible set led by rs559406.

Layout from ref/scfm_mvsusie_figure.zip (plot.py); the values are read from
the per-gene result files of real_data/01_run_methods/output/{scfm,mvsusie}/.

Usage: python plot_ptpn2_active_celltypes.py [icons_dir] [out_prefix]
       (run crop_celltype_icons.py first to write the icons)"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image

CASE = Path(__file__).resolve().parents[1]
ICONS = Path(sys.argv[1]) if len(sys.argv) > 1 else CASE / "output/celltype_icons"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else CASE / "output/ptpn2_active_celltypes_panelC"

ENSG = "ENSG00000175354"
TOP_SNP = "chr18_12857002_G_T_b37"  # rs559406
FITS = CASE.parents[1] / "01_run_methods/output"

names = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]

# scFM p_i: share of the effect in each cell type, for the effect led by TOP_SNP
ld = pd.read_csv(FITS / "scfm" / f"{ENSG}.entropy.tsv", sep="\t")
ld = ld[ld["top_pip_snp"] == TOP_SNP]
assert ld["effect"].nunique() == 1, "expected one scFM effect led by the lead variant"
p_i = ld.set_index("cell_type")["p_i"].reindex(names).to_numpy()

# mvSuSiE lfsr of the credible set that holds TOP_SNP
pip = pd.read_csv(FITS / "mvsusie" / f"{ENSG}.mvsusie.pip.all.tsv", sep="\t")
snp_idx = int(pip.loc[pip["SNPID"] == TOP_SNP, "SNPIndex"].iloc[0])        # 0-based
cs = pd.read_csv(FITS / "mvsusie" / f"{ENSG}.mvsusie.res.cs.pip.tsv", sep="\t",
                 header=None, names=["gene", "CS", "SNPIndex", "pip"])     # 1-based index
cs_name = cs.loc[cs["SNPIndex"] == snp_idx + 1, "CS"].unique()
assert len(cs_name) == 1, "expected the lead variant in one mvSuSiE credible set"
lf = pd.read_csv(FITS / "mvsusie" / f"{ENSG}.mvsusie.res.cs_lfsr.tsv", sep="\t")
lfsr = lf.loc[lf["CS"] == cs_name[0], names].iloc[0].to_numpy(dtype=float)

P_CUT = 1 / len(names)  / 2   # scFM active if p_i >= 1/(2k) = 1/18
LFSR_CUT = 0.01               # mvSuSiE active if lfsr <= 0.01, i.e. -log10(lfsr) >= 2

for n, p, l in zip(names, p_i, lfsr):
    print(f"{n:7s} p_i {p:.4f} {'active' if p >= P_CUT else '      '}  "
          f"lfsr {l:.5f} {'active' if l <= LFSR_CUT else ''}")

# method colours from the shared palette (sim/_style/method_palette.R)
PALETTE = Path(__file__).resolve().parents[4] / "sim/_style/method_palette.R"
block = re.search(r"method_colors\s*<-\s*c\((.*?)\)", PALETTE.read_text(), re.S).group(1)
method_colors = dict(re.findall(r'(\w+)\s*=\s*"(#[0-9A-Fa-f]{6})"', block))

nl = -np.log10(lfsr)
x = np.arange(len(names))
GRAY = "#c8c6bd"
# Lower x-axis sits at this fraction of the figure height. The figure is saved
# at its full size (no tight crop) so plot_ptpn2_gwas_eqtl_locus.R can line the
# axis up with panel B's; keep PANEL_C_AXIS_FRAC there equal to this.
BOTTOM = 0.22

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
fig, ax = plt.subplots(2, 1, figsize=(8.6, 5.4), sharex=True,
                       gridspec_kw={"hspace": 0.25, "top": 0.91, "bottom": BOTTOM,
                                    "left": 0.11, "right": 0.985})

def track(a, v, cut, col, ylabel, cutlabel):
    a.bar(x, v, width=0.5, color=[col if t >= cut else GRAY for t in v])
    a.axhline(cut, ls=(0, (4, 3)), lw=0.9, color="#52514e")
    a.annotate(cutlabel, (8.45, cut), xytext=(0, 9), textcoords="offset points",
               va="bottom", ha="right", fontsize=11.5, color="#52514e")
    a.set_ylabel(ylabel)
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(axis="x", length=0)
    a.set_xlim(-0.55, 8.55)

track(ax[0], p_i, P_CUT, method_colors["scfm"], "scFM  $p_i$", "scFM cutoff")
track(ax[1], nl, -np.log10(LFSR_CUT), method_colors["mv_susie"], "mvSuSiE  $-\\log_{10}$ lfsr", "mvSuSiE cutoff")
ax[0].set_ylim(0, 0.42)
ax[1].set_ylim(0, 4)
ax[1].set_xticks(x)
ax[1].set_xticklabels([])

# cell type names and icons under the lower track
for i, n in enumerate(names):
    im = np.array(Image.open(ICONS / f"{n}.png"))          # icon import
    ax[1].text(i, -0.07, n, transform=ax[1].get_xaxis_transform(), ha="center", va="top")
    ab = AnnotationBbox(OffsetImage(im, zoom=0.62, resample=True), (i, -0.42),
                        xycoords=("data", "axes fraction"), frameon=False, annotation_clip=False)
    ax[1].add_artist(ab)

ax[0].set_title("Active cell types for the effect", fontsize=15, pad=12)

fig.savefig(f"{OUT}.png", dpi=300, facecolor="white")
fig.savefig(f"{OUT}.pdf")
print(f"wrote {OUT}.png and {OUT}.pdf")
