"""Pictures of the documentation that are made from slidereg's output.

Inputs   --example  folder of the quick start: the example slide with registered/ and export/
         --he       export-final folder of an H&E (with --xenium-stains); --codex the same for a CODEX image
         --he-reg   register folder of the H&E, which was the fixed image
         --nuclei   two folders of segment-nuclei (H&E, CODEX image) and the two images
Outputs  <out>/example_inputs.jpg, example_registered.jpg, registered_he.jpg, hero.jpg, xenium_stains_on_he.jpg,
         xenium_stains_on_codex.jpg, segmented_nuclei.jpg

python docs/figures/make_panels.py --example example --he he_final --codex codex_final --he-reg he_reg --out docs/figures
Give only the inputs you have; their pictures are made, the others stay as they are.
"""
import argparse
import json
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import spatialdata as sd
from PIL import Image

import slidereg
from slidereg.io.xenium import load_xenium_polygons
from slidereg.registration.multi import _nuclei_on_fixed, _picture

SIZE_UM = 80                                                     # width of a window
HE_WINDOWS, CODEX_WINDOWS = [(1215, 1261), (2047, 995)], [(743, 650), (1178, 1717)]     # centres, um on the target
plt.rcParams.update({"font.size": 8, "font.family": "sans-serif", "savefig.dpi": 200})


def save(fig, path):
    """PNG in memory, JPEG on disk."""
    fig.canvas.draw()
    fig.savefig(path, pil_kwargs=dict(quality=88), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(path, Image.open(path).size, f"{path.stat().st_size / 1e3:.0f} kB")


def stretch(a):
    lo, hi = np.percentile(a, [1, 99.7])
    return np.clip((a.astype(float) - lo) / max(hi - lo, 1e-9), 0, 1)


def picture(reg, png):
    """Two windows of a registration in every image, with the outlines of the nuclei."""
    nuclei = load_xenium_polygons(reg.nuclei, "nucleus", per_nucleus=True)
    _picture(reg, nuclei, _nuclei_on_fixed(reg, nuclei), png, n=2)


def scale_bar(ax, x, y, um, color="white", label=True):
    ax.plot([x, x + um], [y, y], color=color, lw=2.5, solid_capstyle="butt")
    if label:
        ax.text(x + um / 2, y, f"{um} µm", color=color, ha="center", va="bottom", fontsize=7)


def export_views(folder, stains):
    """[(title, pixels on the target grid (c, y, x), colour?)], outlines in um and the pixel size of an export."""
    s = sd.read_zarr(slidereg.open_zarr_targz(next(folder.glob("*.zarr.tar.gz"))).path)
    px = json.loads((folder / "qc/refinement_qc.json").read_text())["grid"]["pixel_size_um"]
    full = lambda name: s[name]["scale0"]["image"]
    target = full("target")
    rgb = target.sizes["c"] == 3
    views = [("H&E", target, True) if rgb else ("CODEX\nDAPI", target.isel(c=[0]), False),
             ("Xenium\nDAPI", full("xenium_dapi_stage2"), False)]
    moved = full("xenium_stains")
    names = [str(c) for c in moved.coords["c"].values]
    views += [(f"Xenium\n{n}", moved.isel(c=[names.index(n)]), False) for n in names if n in stains]
    cells = s["cell_final_polygons"].geometry.affine_transform([px, 0, 0, px, 0, 0])
    return views, gpd.GeoSeries(cells.values), px


def panel_row(axes, views, cells, px, centre, titles=True):
    x, y = centre
    r0, r1, c0, c1 = (int(v / px) for v in (y - SIZE_UM / 2, y + SIZE_UM / 2, x - SIZE_UM / 2, x + SIZE_UM / 2))
    some = cells.cx[c0 * px:c1 * px, r0 * px:r1 * px]
    for ax, (title, image, rgb) in zip(axes, views):
        a = np.moveaxis(image[:, r0:r1, c0:c1].values, 0, -1)
        ax.imshow(a if rgb else stretch(a[..., 0]), cmap="gray", extent=(c0 * px, c1 * px, r1 * px, r0 * px), interpolation="bilinear")
        some.boundary.plot(ax=ax, color="black" if rgb else "yellow", lw=0.6)
        ax.set(xlim=(c0 * px, c1 * px), ylim=(r1 * px, r0 * px), xticks=[], yticks=[], xlabel="", ylabel="")
        if titles:
            ax.set_title(title, fontsize=32 / len(views), pad=3)
    scale_bar(axes[0], c0 * px + 4, r1 * px - 5, 20, "black" if views[0][2] else "white", label=titles)


def grid(rows, cols, width=7.2, gap=0.02, row_extra=0.0):
    w = (width - gap * (cols - 1)) / cols
    return plt.subplots(rows, cols, figsize=(width, rows * (w + row_extra)), squeeze=False, layout="constrained",
                        gridspec_kw=dict(wspace=gap, hspace=gap))


p = argparse.ArgumentParser()
for name in ("example", "he", "codex", "he-reg"):
    p.add_argument(f"--{name}", type=Path)
p.add_argument("--nuclei", nargs=4, metavar=("HE_NUCLEI", "CODEX_NUCLEI", "HE", "CODEX"), type=Path)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
STAINS = {"ATP1A1/CD45/E-Cadherin", "18S", "alphaSMA/Vimentin"}

# ------------------------------------------------------------------------------------------------ the example slide: before and after
if a.example:
    reg = slidereg.load_registration(a.example / "registered")
    spot = np.array([[300.0, 401.0]])                            # the same place in all three, um on the fixed image
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), layout="constrained", gridspec_kw=dict(wspace=0.04))
    for ax, (name, title) in zip(axes, dict(xenium="Xenium run (DAPI)", he="H&E", codex="CODEX image (DAPI)").items()):
        source = reg.images[name]
        img = source.near(0.85)
        px = img.px_um
        h, w = (e for e in img.extent_um)
        pixels = np.moveaxis(np.asarray(img.data[:, :, :]), 0, -1) if img.rgb else stretch(img.read(source.channel, 0, img.shape[0], 0, img.shape[1]))
        ax.imshow(pixels, cmap="gray", extent=(0, w, h, 0))
        x, y = reg.transform(reg.fixed, name).to_moving_um(spot[:, 0], spot[:, 1]) if name != reg.fixed else spot.T
        ax.plot(x, y, "o", ms=13, mfc="none", mec="red", mew=1.8)
        scale_bar(ax, 0.06 * w, 0.95 * h, 100, "black" if img.rgb else "white")
        ax.set(xticks=[], yticks=[])
        ax.set_title(f"{title}\n{source.full().px_um:.4g} µm per pixel", fontsize=8)
    save(fig, a.out / "example_inputs.jpg")
    picture(reg, a.out / "example_registered.png")
    Image.open(a.out / "example_registered.png").convert("RGB").save(a.out / "example_registered.jpg", quality=88)
    (a.out / "example_registered.png").unlink()

# ----------------------------------------------------------------------------------------------- real slides: registered, exported
if a.he_reg:
    picture(slidereg.load_registration(a.he_reg), a.out / "registered_he.png")
    Image.open(a.out / "registered_he.png").convert("RGB").save(a.out / "registered_he.jpg", quality=88)
    (a.out / "registered_he.png").unlink()
if a.he:
    he = export_views(a.he, STAINS)
    fig, axes = grid(2, 5)
    for i, centre in enumerate(HE_WINDOWS):
        panel_row(axes[i], *he, centre, titles=i == 0)
    save(fig, a.out / "xenium_stains_on_he.jpg")
if a.codex:
    codex = export_views(a.codex, STAINS)
    fig, axes = grid(2, 5)
    for i, centre in enumerate(CODEX_WINDOWS):
        panel_row(axes[i], *codex, centre, titles=i == 0)
    save(fig, a.out / "xenium_stains_on_codex.jpg")
if a.he and a.codex:
    fig, axes = grid(2, 4, row_extra=0.28)
    panel_row(axes[0], he[0][:4], *he[1:], HE_WINDOWS[0])
    panel_row(axes[1], codex[0][:4], *codex[1:], CODEX_WINDOWS[0])
    save(fig, a.out / "hero.jpg")

# --------------------------------------------------------------------------------------- nuclei found without a Xenium run
if a.nuclei:
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), layout="constrained")
    for ax, folder, path, (x, y), channel in zip(axes, a.nuclei[:2], a.nuclei[2:], (HE_WINDOWS[0], CODEX_WINDOWS[1]), (None, "DAPI")):
        img = slidereg.open_pyramid(path, pixel_size_um=0.25 if channel is None else None)[0]
        px = img.px_um
        r0, r1, c0, c1 = (int(v / px) for v in (y - 50, y + 50, x - 50, x + 50))
        pixels = np.moveaxis(np.asarray(img.data[:, r0:r1, c0:c1]), 0, -1) if img.rgb else stretch(img.read(channel, r0, r1, c0, c1))
        ax.imshow(pixels, cmap="gray", extent=(c0 * px, c1 * px, r1 * px, r0 * px), interpolation="bilinear")
        load_xenium_polygons(folder, "nucleus").cx[c0 * px:c1 * px, r0 * px:r1 * px].boundary.plot(ax=ax, color="black" if img.rgb else "yellow", lw=0.8)
        ax.set(xlim=(c0 * px, c1 * px), ylim=(r1 * px, r0 * px), xticks=[], yticks=[], title="H&E" if img.rgb else "CODEX DAPI")
        scale_bar(ax, c0 * px + 5, r1 * px - 5, 20, "black" if img.rgb else "white")
    save(fig, a.out / "segmented_nuclei.jpg")
