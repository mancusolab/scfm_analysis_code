"""Crop the nine cell type icons out of legend_screenshot.png into icons/.
Usage: python crop_icons.py [screenshot] [outdir]"""
import sys
from pathlib import Path
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "legend_screenshot.png"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "icons"
out.mkdir(exist_ok=True)

# top-to-bottom order of the legend
names = ["T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC"]

im = Image.open(src).convert("RGBA")
a = np.array(im.convert("RGB")).astype(int)[:, :62]            # icon column = left 62 px
m = (np.abs(a - 255).sum(2) > 40) & ((a.max(2) - a.min(2)) > 25)  # coloured, non-white pixels

rows = m.any(1)
runs, s = [], None
for i, r in enumerate(list(rows) + [False]):
    if r and s is None:
        s = i
    if not r and s is not None:
        if runs and s - runs[-1][1] < 6:
            runs[-1] = (runs[-1][0], i)
        else:
            runs.append((s, i))
        s = None
runs = [r for r in runs if r[1] - r[0] > 15]
assert len(runs) == len(names), f"expected {len(names)} icons, found {len(runs)}"

for n, (y0, y1) in zip(names, runs):
    cols = np.where(m[y0:y1].any(0))[0]
    c = np.array(im.crop((max(cols.min() - 2, 0), y0 - 2, cols.max() + 3, y1 + 2)))
    c[..., 3] = np.clip(np.abs(c[..., :3].astype(int) - 255).sum(2) * 6, 0, 255)  # white -> transparent
    Image.fromarray(c).save(out / f"{n}.png")
print(f"wrote {len(names)} icons to {out}")
