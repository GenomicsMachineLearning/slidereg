"""ROI figure for the stage-2 refinement of ``register-nuclei``: what it rescues and what it leaves alone.

Rows are 60 um windows: the worst tiles (by the median stage-1 residual shift of the held-out nuclei) and typical good
tiles. Columns: Xenium DAPI with the nucleus outlines; the stage-1 residual vector of every reliable nucleus; the same
outlines moved onto the H&E by stage 1; and by stage 2. The numbers in the titles are the held-out (interleaved) nuclei of the
250 um tile the window belongs to (median shift and outline contrast, stage 1 -> stage 2), not the nuclei drawn.
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")


def select_rois(heldout, vectors, tile_um=250.0, n_bad=4, n_good=2, min_heldout=25, good_max_um=0.5, seed=0):
    """Pick tiles: the ``n_bad`` with the largest median stage-1 shift (``shift1``) among tiles with at least ``min_heldout``
    held-out nuclei, and ``n_good`` random tiles whose median stage-1 shift is below ``good_max_um``. Returns a DataFrame with
    the tile, the window centre (bad: the densest cluster of large stage-1 vectors; good: the reliable nucleus nearest the
    tile centre) and the held-out tile statistics."""
    import pandas as pd

    h = heldout.copy()
    h["ti"], h["tj"] = (h.x_um // tile_um).astype(int), (h.y_um // tile_um).astype(int)
    g = h.groupby(["ti", "tj"]).agg(n=("cell_id", "size"), shift1=("shift1", "median"), shift2=("shift2", "median"),
                                    contrast1=("contrast1", "median"), contrast2=("contrast2", "median")).reset_index()
    g = g[g.n >= min_heldout]
    bad = g.nlargest(n_bad, "shift1").assign(kind="bad")
    good = g[g.shift1 < good_max_um]
    good = good.sample(min(n_good, len(good)), random_state=seed).assign(kind="good") if len(good) else good.assign(kind="good")
    sel = pd.concat([bad, good], ignore_index=True)
    v = vectors[vectors.keep]
    vt = (v.x_um // tile_um).astype(int).values, (v.y_um // tile_um).astype(int).values
    cx, cy = [], []
    for _, r in sel.iterrows():
        q = v[(vt[0] == r.ti) & (vt[1] == r.tj)]
        if len(q) == 0:
            cx.append((r.ti + .5) * tile_um); cy.append((r.tj + .5) * tile_um)
            continue
        if r.kind == "bad":                       # centre on the nucleus with the largest 30 um neighbourhood mean shift
            from scipy.spatial import cKDTree

            P = q[["x_um", "y_um"]].values
            nb = cKDTree(P).query_ball_point(P, 30.0)
            loc = np.array([q.mag.values[i].mean() for i in nb])
            k = int(np.argmax(loc))
        else:
            k = int(np.argmin(np.hypot(q.x_um.values - (r.ti + .5) * tile_um, q.y_um.values - (r.tj + .5) * tile_um)))
        cx.append(q.x_um.values[k]); cy.append(q.y_um.values[k])
    sel["cx"], sel["cy"] = cx, cy
    return sel


def make_stage2_roi_figure(out_dir, xenium_dir, moving_path, out_png, moving_kind=None, moving_pixel_size_um=None,
                           size_um=60.0, n_bad=4, n_good=2, seed=0, dpi=100, title=None):
    """Write the PNG for a ``register-nuclei --stage2`` output directory (``out_dir``). Returns the ROI table."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import shapely
    from matplotlib.collections import PolyCollection

    from .apply import load_xenium_polygons
    from .loaders import open_pyramid
    from .register import load_result

    out_dir = Path(out_dir)
    s2 = out_dir / "stage2"
    res1, res2 = load_result(out_dir), load_result(s2)
    held, vec = pd.read_parquet(s2 / "stage2_heldout.parquet"), pd.read_parquet(s2 / "vectors.parquet")
    rois = select_rois(held, vec, n_bad=n_bad, n_good=n_good, seed=seed)
    nuc = load_xenium_polygons(xenium_dir, "nucleus")
    cen = shapely.get_coordinates(shapely.centroid(nuc.geometry.values))
    f_img = min(open_pyramid(xenium_dir, None), key=lambda im: abs(np.log(im.px_um / 0.2125)))
    f_img.calibrate()
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    h = size_um / 2
    fig, axes = plt.subplots(len(rois), 4, figsize=(16, 4.1 * len(rois)), constrained_layout=True)
    axes = np.atleast_2d(axes)
    for ax, (_, r) in zip(axes, rois.iterrows()):
        x, y = r.cx, r.cy
        sel = np.nonzero((cen[:, 0] > x - h) & (cen[:, 0] < x + h) & (cen[:, 1] > y - h) & (cen[:, 1] < y + h))[0]
        rings = [shapely.get_coordinates(shapely.get_rings(nuc.geometry.values[i])[0]) for i in sel]
        px = f_img.px_um
        r0, c0 = int((y - h - f_img.shift_um[1]) / px), int((x - h - f_img.shift_um[0]) / px)
        n = int(round(size_um / px))
        dapi = f_img.read("DAPI", r0, r0 + n, c0, c0 + n)
        lo, hi = np.percentile(dapi, [1, 99.7])
        ext = (x - h, x + h, y + h, y - h)
        ax[0].imshow(np.clip((dapi - lo) / max(hi - lo, 1e-6), 0, 1), cmap="gray", extent=ext)
        ax[0].add_collection(PolyCollection(rings, facecolors="none", edgecolors="yellow", linewidths=.7))
        ax[1].imshow(np.clip((dapi - lo) / max(hi - lo, 1e-6), 0, 1), cmap="gray", extent=ext, alpha=.6)
        v = vec[vec.keep & (vec.x_um > x - h) & (vec.x_um < x + h) & (vec.y_um > y - h) & (vec.y_um < y + h)]
        q = ax[1].quiver(v.x_um, v.y_um, v.dx_um, v.dy_um, v.mag, angles="xy", scale_units="xy", scale=0.25, width=.004,
                         cmap="plasma", clim=(0, 6))
        for a in ax[:2]:
            a.set_xlim(x - h, x + h); a.set_ylim(y + h, y - h)
        ax[0].set_title("%s tile (%d,%d): Xenium DAPI + nucleus outlines" % (r.kind, r.ti, r.tj), fontsize=8)
        ax[1].set_title("stage-1 residual vector of each nucleus (arrows x4)", fontsize=8)
        corners = np.array([[x - h, y - h], [x + h, y - h], [x + h, y + h], [x - h, y + h]])
        for a, res, name, s, c in ((ax[2], res1, "stage 1", r.shift1, r.contrast1), (ax[3], res2, "stage 2", r.shift2, r.contrast2)):
            mx, my = res.to_moving_px(corners[:, 0], corners[:, 1], m_img.px_um)
            a0, a1 = int(max(mx.min() - 2, 0)), int(min(mx.max() + 2, m_img.shape[1]))
            b0, b1 = int(max(my.min() - 2, 0)), int(min(my.max() + 2, m_img.shape[0]))
            he = np.moveaxis(np.asarray(m_img.data[:, b0:b1, a0:a1]), 0, -1)
            a.imshow(he, extent=(a0, a1, b1, b0))
            mr = [np.column_stack(res.to_moving_px(g[:, 0], g[:, 1], m_img.px_um)) for g in rings]
            a.add_collection(PolyCollection(mr, facecolors="none", edgecolors="lime", linewidths=.7))
            a.set_xlim(a0, a1); a.set_ylim(b1, b0)
            a.set_title("H&E + outlines, %s | tile held-out: shift %.2f um, contrast %.2f" % (name, s, c), fontsize=8)
        for a in ax:
            a.set_xticks([]); a.set_yticks([])
    fig.suptitle(title or "Stage 2: bad tiles rescued, good tiles left alone (%.0f um windows; vector colour = shift 0-6 um)"
                 % size_um, fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s", out_png)
    return rois
