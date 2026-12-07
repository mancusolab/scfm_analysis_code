"""Combine the illustration (panel A) with the UPDATED 5-method sim block
(panel B) for main Figures 2 and 3 (docs/sim_case_rerun.md). Same geometry as
combine_sweep_{k,c}_final_with_case.py: illustration : sim width = 2 : 3, sim
block at native size, illustration fit-scaled (never upscaled), vertically
centred and white-padded, bold "A"/"B" top-left of each region.

These are ALTERNATIVES awaiting sign-off. They are written next to the current
combined figures under a different name; nothing in figures/ is touched.

Usage: python combine_with_case_updated.py sweep_k_final|sweep_c_final [variant_suffix]
  variant_suffix (optional, e.g. _ctpower_from_0.25) combines an exploratory sim
  block sim_<tag>_with_case_updated<suffix>.png into ..._updated<suffix>_combined.png;
  without it the staged block and output names are unchanged.
"""
import sys

from PIL import Image, ImageDraw, ImageFont

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
FONT_PATH = "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf"
CONFIG = {
    "sweep_k_final": ("a_all_shared.png", "sim_all_shared"),
    "sweep_c_final": ("b_partially_shared.png", "sim_partially_shared"),
}

tag = sys.argv[1]
suffix = sys.argv[2] if len(sys.argv) > 2 else ""
illustration, out_dir = CONFIG[tag]
left_unlabeled = f"{ROOT}/figures/illustrations/{illustration}"
right_unlabeled = f"{ROOT}/output/{out_dir}/sim_{tag}_with_case_updated{suffix}.png"
out_png = f"{ROOT}/output/{out_dir}/sim_{tag}_with_case_updated{suffix}_combined.png"

L = Image.open(left_unlabeled).convert("RGBA")   # illustration (no A baked in)
R = Image.open(right_unlabeled).convert("RGBA")  # updated sim block (no B baked in)

sim_w, sim_h = R.size

# Illustration column = 2/3 the sim width (sim dominant, 2:3 ratio).
ill_col_w = round(sim_w * 2 / 3)

# Fit-inside scale: preserve aspect, never upscale.
scale = min(ill_col_w / L.width, sim_h / L.height)
new_w = max(1, round(L.width * scale))
new_h = max(1, round(L.height * scale))
L_scaled = L.resize((new_w, new_h), Image.LANCZOS)

# Illustration column, vertically centred, white-padded to the sim height.
ill_canvas = Image.new("RGBA", (ill_col_w, sim_h), (255, 255, 255, 255))
ill_canvas.paste(L_scaled, ((ill_col_w - new_w) // 2, (sim_h - new_h) // 2), L_scaled)

combined = Image.new("RGBA", (ill_col_w + sim_w, sim_h), (255, 255, 255, 255))
combined.paste(ill_canvas, (0, 0), ill_canvas)
combined.paste(R, (ill_col_w, 0), R)

# Bold "A"/"B" top-left of each panel region.
draw = ImageDraw.Draw(combined)
font = ImageFont.truetype(FONT_PATH, 200)
draw.text((60, 20), "A", fill=(0, 0, 0, 255), font=font)
draw.text((ill_col_w + 60, 20), "B", fill=(0, 0, 0, 255), font=font)

combined.convert("RGB").save(out_png, dpi=(600, 600))
print("Wrote", out_png, combined.size)
