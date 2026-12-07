"""Combine the partially-shared illustration (panel A) with the 5-method
sweep_c figure (panel B) side by side, sim-dominant: illustration : sim width
ratio = 2 : 3, so the metric panels stay large while the schematic reads at a
legible size.

The sim block (panel B) is kept at native size. The illustration is fit-scaled
(preserve aspect, never upscale) into a column 2/3 the sim width, vertically
centred and white-padded to the sim's height. Bold "A"/"B" letters are drawn
top-left of each panel region.

Output: sim_sweep_c_final_with_case_combined.png.
"""
from PIL import Image, ImageDraw, ImageFont

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
left_unlabeled  = f"{ROOT}/figures/illustrations/b_partially_shared.png"
right_unlabeled = f"{ROOT}/output/sim_partially_shared/sim_sweep_c_final_with_case.png"
out_png         = f"{ROOT}/output/sim_partially_shared/sim_sweep_c_final_with_case_combined.png"
FONT_PATH       = "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf"

L = Image.open(left_unlabeled).convert("RGBA")   # illustration (no A baked in)
R = Image.open(right_unlabeled).convert("RGBA")  # 5-method sim (no B baked in)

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
