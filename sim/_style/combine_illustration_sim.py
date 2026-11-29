"""Shared A|B combiner for the three supplementary mixed-effects figures
(sweep_k, sweep_c, cts_strength_1s): illustration (A) left, 5-method sim (B)
right.

Recipe (since 2026-10-25, MASTER §9.2.2 Cell Press width rule):
  * Crop the illustration with ONE rectangle shared by all three mixed-effects
    illustrations (union of their non-white content boxes), so every schematic
    lands at the same scale and position.
  * Fit the crop into a fixed A box of A_BOX_CM wide x the sim figure's height
    (PAD_CM white pad), centred.
  * Append the sim figure (22 x 18 cm, base_size 16) to the right; bake bold
    "A"/"B" letters top-left of each region.
  Combined = (14 + 22) x 18 cm = 8503 x 4251 px @ 600 dpi -> f = 17.4 / 36 =
  0.48 at full page width; sim ticks 0.8 x 16 x 0.48 = 6.2 pt.

Python/Pillow because R/magick is module-loaded, not on PATH.
"""
from PIL import Image, ImageChops, ImageDraw, ImageFont

ROOT = "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
FONT = "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf"
DPI = 600
A_BOX_CM = 14.0        # fixed illustration box width, shared by all three figures
PAD_CM = 0.6           # white pad inside the A box on every side
LETTER_PX = 200        # 200 px @ 600 dpi = 24 pt native -> ~11.6 pt at 17.4 cm

SHARED_ILLUSTRATIONS = [
    f"{ROOT}/figures/illustrations/c_mixed_effects1.png",   # sweep_k
    f"{ROOT}/figures/illustrations/d_mixed_effects2.png",   # sweep_c
    f"{ROOT}/figures/illustrations/e_mixed_effects3.png",   # cts_strength_1s
]


def cm_px(cm):
    return round(cm / 2.54 * DPI)


def content_bbox(path):
    im = Image.open(path).convert("RGB")
    return ImageChops.difference(im, Image.new("RGB", im.size, (255, 255, 255))).getbbox()


def shared_bbox():
    boxes = [content_bbox(p) for p in SHARED_ILLUSTRATIONS]
    return (min(b[0] for b in boxes), min(b[1] for b in boxes),
            max(b[2] for b in boxes), max(b[3] for b in boxes))


def combine(illustration_path, sim_fig_path, output_path):
    R = Image.open(sim_fig_path).convert("RGB")
    h = R.height

    bbox = shared_bbox()
    L = Image.open(illustration_path).convert("RGB").crop(bbox)

    box_w, box_h = cm_px(A_BOX_CM), h
    inner_w, inner_h = box_w - 2 * cm_px(PAD_CM), box_h - 2 * cm_px(PAD_CM)
    scale = min(inner_w / L.width, inner_h / L.height)
    L = L.resize((round(L.width * scale), round(L.height * scale)), Image.LANCZOS)

    combined = Image.new("RGB", (box_w + R.width, h), (255, 255, 255))
    combined.paste(L, ((box_w - L.width) // 2, (box_h - L.height) // 2))
    combined.paste(R, (box_w, 0))

    draw = ImageDraw.Draw(combined)
    font = ImageFont.truetype(FONT, LETTER_PX)
    draw.text((60, 20), "A", fill=(0, 0, 0), font=font)
    draw.text((box_w + 60, 20), "B", fill=(0, 0, 0), font=font)

    combined.save(output_path, dpi=(DPI, DPI))
    w_cm, h_cm = combined.width / DPI * 2.54, combined.height / DPI * 2.54
    print(f"Wrote {output_path} {combined.size} = {w_cm:.1f} x {h_cm:.1f} cm; "
          f"f(17.4) = {17.4 / w_cm:.2f}; shared crop {bbox} -> {L.width}x{L.height} px (scale {scale:.2f})")
    return output_path
