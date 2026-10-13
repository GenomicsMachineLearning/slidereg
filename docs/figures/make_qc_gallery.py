"""Cut the documentation QC pictures from one finished export-final run.

Input : an export-final output folder (figures/*.png, qc/window_qc.csv, qc/refinement_qc.json)
Output: docs/figures/qc_*.jpg (downsized copies and one window-QC plot)
Run   : python docs/figures/make_qc_gallery.py FINAL_DIR   (example run: HE_Xenium3-1)
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

final_dir = Path(sys.argv[1])
out_dir = Path(__file__).parent


def save_jpg(name, box=None, max_width=1600):
    image = Image.open(final_dir / "figures" / f"{name}.png").convert("RGB")
    if box:  # fractions (left, top, right, bottom): keep the first rows only
        w, h = image.size
        image = image.crop((int(box[0] * w), int(box[1] * h), int(box[2] * w), int(box[3] * h)))
    image.thumbnail((max_width, 4000))
    image.save(out_dir / (name if name.startswith("qc_") else f"qc_{name}") .with_suffix(".jpg"), quality=85)


save_jpg("overview", box=(0.0, 0.0, 1.0, 1.0))
save_jpg("roi_panels", box=(0.0, 0.0, 1.0, 0.5))          # first 4 of the 8 ROIs
save_jpg("qc_nuclei_by_sample", max_width=1400)
save_jpg("qc_cell_outlines", box=(0.0, 0.0, 1.0, 0.5), max_width=700)  # first 3 of 6 panels

# Window QC: residual shift between Xenium DAPI and the target nuclear channel in 800 random 60 um windows
windows = pd.read_csv(final_dir / "qc" / "window_qc.csv")
fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
axes[0].hist(windows["shift_um"].clip(upper=2), bins=60, color="0.3")
axes[0].set(xlabel="residual shift per window (um, clipped at 2)", ylabel="windows", yscale="log",
            title=f"median {windows['shift_um'].median():.3f} um, {(windows['shift_um'] > 1).mean():.1%} > 1 um")
axes[1].scatter(windows["ncc"], windows["shift_um"].clip(upper=5), s=6, color="0.3")
axes[1].set(xlabel="NCC of the window (signal in both images)", ylabel="residual shift (um, clipped at 5)",
            title="large shifts sit at low NCC (no nuclear signal)")
fig.tight_layout()
fig.savefig(out_dir / "qc_window_shift.png", dpi=110)
