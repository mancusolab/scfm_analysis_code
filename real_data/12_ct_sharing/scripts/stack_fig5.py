#!/usr/bin/env python
"""
Figure 5 as one file: the --row --compact renders of
plot_ct_sharing_tss_delta.R stacked.

Default: top (A: lineage + all effects) over bottom (B, C: the two differences
from all effects).

--lineage-class: the --lineage-panel renders. Top row = cladogram and "All
effects" matrix (A, B) with the lineage-class panel of
plot_ct_sharing_lineage_class.R (C) on their right; bottom row = the two
differences from all effects (D).

Input : <outdir>/ct_sharing_tss_vs_all_short_row_{top,bottom}_compact.png
        <outdir>/ct_sharing_tss_vs_all_short_row_{top,bottom}_compact_lp.png,
        <outdir>/ct_sharing_lineage_class.png                        (--lineage-class)
Output: <outdir>/ct_sharing_tss_vs_all_short_combined.png          (17.4 x 14.6 cm, 600 dpi)
        <outdir>/ct_sharing_tss_vs_all_short_combined_lineage.png  (--lineage-class; same size)

Usage: python stack_fig5.py [outdir] [--lineage-class [--circles]]
"""
import sys

from PIL import Image

STAGE = "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/12_ct_sharing"
LINEAGE = "--lineage-class" in sys.argv
CIRC = "_circ" if "--circles" in sys.argv else ""   # the --circles renders
assert not CIRC or LINEAGE
pos = [a for a in sys.argv[1:] if not a.startswith("--")]
outdir = pos[0] if pos else f"{STAGE}/output/stratified_10k50k"
stem = f"{outdir}/ct_sharing_tss_vs_all_short"

def load(path):
    return Image.open(path).convert("RGB")

if LINEAGE:
    left, right = load(f"{stem}_row_top_compact_lp{CIRC}.png"), load(f"{outdir}/ct_sharing_lineage_class.png")
    # the graphics device may round the panel a pixel short; the white canvas absorbs it
    bottom = load(f"{stem}_row_bottom_compact_lp{CIRC}.png")
    assert abs(left.height - right.height) <= 2, (left.size, right.size)
    assert abs(left.width + right.width - bottom.width) <= 2, (left.size, right.size, bottom.size)
    top = Image.new("RGB", (bottom.width, left.height), "white")
    top.paste(left, (0, 0))
    top.paste(right, (left.width, 0))
    rows = [top, bottom]
else:
    rows = [load(f"{stem}_row_top_compact.png"), load(f"{stem}_row_bottom_compact.png")]
assert len({r.width for r in rows}) == 1, [r.size for r in rows]

fig = Image.new("RGB", (rows[0].width, sum(r.height for r in rows)), "white")
y = 0
for r in rows:
    fig.paste(r, (0, y))
    y += r.height
out = f"{stem}_combined{'_lineage' if LINEAGE else ''}{CIRC}.png"
fig.save(out, dpi=(600, 600))
print(f"wrote {out} ({fig.width / 600 * 2.54:.1f} x {fig.height / 600 * 2.54:.1f} cm)")
