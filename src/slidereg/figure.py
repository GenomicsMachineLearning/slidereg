"""QC figures. ``make_case_overlay_grid`` (nuclei overlay per sample) and ``make_cell_outline_panels`` (Xenium cell
outlines on the target) are drawn by ``export-final`` and ``slidereg qc-images``.
"""
from __future__ import annotations


import json
import logging
from pathlib import Path

import numpy as np

from .geo import XENIUM_PX_UM, assign_points_to_polygons, load_xenium_cells
from .image import robust_normalise
from .loaders import open_pyramid
from .register import RegistrationResult

log = logging.getLogger("slidereg")


# ------------------------------------------------------------------ cell-level QC images

def _case_centres(cells, case, names, rng, per_case=1):
    """A random cell position (um) inside each case: {case: [(x, y), ...]}."""
    out = {}
    for n in names:
        idx = np.nonzero(case == n)[0]
        if len(idx):
            pick = rng.choice(idx, min(per_case, len(idx)), replace=False)
            out[n] = [(cells.x_centroid.values[i], cells.y_centroid.values[i]) for i in pick]
    return out


def make_case_overlay_grid(res: RegistrationResult, fixed_path, moving_path, geojson, out_png,
                           fixed_channel="DAPI", moving_channel="hematoxylin", fixed_kind=None,
                           moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                           in_px_um=XENIUM_PX_UM, size_um=120.0, ncols=5, seed=0, dpi=130,
                           case_medians=None):
    """One green/magenta nuclei overlay (fixed green, moving magenta, white = agree) per sample
    polygon, at a random cell position inside it, titled with the case and the window's remaining
    shift (um, phase correlation) so the worst cases are easy to find. ``case_medians``: {case: median shift (um)} from a fine QC
    table, shown in each title next to this window's own shift (one window can be unrepresentative,
    e.g. at a tissue edge). Returns [(case, window shift, x_um, y_um)]."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from skimage.registration import phase_cross_correlation

    from .qc import _norm_patch, overlay_window, window_pair

    gj = json.loads(Path(geojson).read_text())
    names = list(dict.fromkeys((f.get("properties") or {}).get("name") or f"feature_{i}"
                               for i, f in enumerate(gj["features"])))
    cells = load_xenium_cells(fixed_path)
    case, _ = assign_points_to_polygons(cells.x_centroid, cells.y_centroid, gj, in_px_um)
    rng = np.random.default_rng(seed)
    f_lv = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    f_img = min(f_lv, key=lambda im: abs(np.log(im.px_um / 0.425)))
    f_img.calibrate()
    panels = []
    for n in names:
        for x, y in _case_centres(cells, case, [n], rng, per_case=8).get(n, []):
            rgb = overlay_window(res, f_img, fixed_channel, m_img, moving_channel, x, y, size_um)
            if rgb is None:
                continue
            pair = window_pair(res, f_img, fixed_channel, m_img, moving_channel, x, y, size_um)
            s, _, _ = phase_cross_correlation(_norm_patch(pair[0]), _norm_patch(pair[1]),
                                              upsample_factor=20, normalization=None)
            panels.append((n, rgb, float(np.hypot(*s) * f_img.px_um), x, y))
            break
    if not panels:
        log.info("no overlay window found; %s not written", out_png)
        return []
    nrows = -(-len(panels) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.0 * ncols, 3.25 * nrows),
                             constrained_layout=True)
    for ax in np.atleast_1d(axes).ravel():
        ax.axis("off")
    for ax, (n, rgb, sh, x, y) in zip(np.atleast_1d(axes).ravel(), panels):
        ax.imshow(rgb)
        cm = (case_medians or {}).get(n)
        ax.set_title(f"{n}\nthis window {sh:.1f} µm" + (f" · case median {cm:.2f} µm"
                                                         if cm is not None else ""), fontsize=8)
    fig.suptitle(f"Nuclei overlay per sample ({size_um:.0f} µm windows): Xenium DAPI green, target {moving_channel} "
                 "magenta, white = aligned", fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s (%d cases)", out_png, len(panels))
    return [(p[0], p[2], p[3], p[4]) for p in panels]


def make_cell_outline_panels(res: RegistrationResult, xenium_dir, moving_path, geojson, out_png,
                             centres=None, cases=None, fixed_channel="DAPI", fixed_kind=None,
                             moving_kind=None, moving_pixel_size_um=None, in_px_um=XENIUM_PX_UM,
                             size_um=120.0, n_panels=6, seed=0, dpi=130, moving_channel="hematoxylin"):
    """Xenium cell outlines drawn on the target (left: H&E colour, or the ``moving_channel`` of a fluorescence image)
    and on the Xenium DAPI (right), for a few
    windows. ``centres``: list of (x_um, y_um) in the Xenium frame; default: one random position in
    each of ``cases`` (or in ``n_panels`` random cases). If registration is right, the outlines
    on the H&E enclose the same nuclei as on the DAPI."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import shapely
    from matplotlib.collections import PolyCollection

    from .apply import load_xenium_polygons

    gj = json.loads(Path(geojson).read_text())
    names = list(dict.fromkeys((f.get("properties") or {}).get("name") or f"feature_{i}"
                               for i, f in enumerate(gj["features"])))
    rng = np.random.default_rng(seed)
    cells = load_xenium_cells(xenium_dir)
    case, _ = assign_points_to_polygons(cells.x_centroid, cells.y_centroid, gj, in_px_um)
    if centres is None:
        pick = cases or list(rng.permutation(names)[:n_panels])
        centres = [(n, *_case_centres(cells, case, [n], rng)[n][0]) for n in pick]
    else:
        centres = [(f"({x:.0f}, {y:.0f})", x, y) for x, y in centres]
    polys = load_xenium_polygons(xenium_dir)
    cx, cy = shapely.get_coordinates(shapely.centroid(polys.geometry.values)).T
    f_img = min(open_pyramid(xenium_dir, fixed_kind), key=lambda im: abs(np.log(im.px_um / 0.2125)))
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    h = size_um / 2
    fig, axes = plt.subplots(len(centres), 2, figsize=(9, 4.5 * len(centres)),
                             constrained_layout=True)
    axes = np.atleast_2d(axes)
    for row, (label, x, y) in zip(axes, centres):
        sel = np.nonzero((cx > x - h) & (cx < x + h) & (cy > y - h) & (cy < y + h))[0]
        rings = [shapely.get_coordinates(shapely.get_rings(polys.geometry.values[i])[0])
                 for i in sel]
        # fixed (Xenium DAPI) window
        r0, c0 = max(int((y - h) / f_img.px_um), 0), max(int((x - h) / f_img.px_um), 0)
        n = int(round(size_um / f_img.px_um))
        dapi = f_img.read(fixed_channel, r0, r0 + n, c0, c0 + n)
        if dapi.size == 0:
            continue
        lo, hi = np.percentile(dapi, [1, 99.7])
        row[1].imshow(np.clip((dapi - lo) / max(hi - lo, 1e-6), 0, 1), cmap="gray",
                      extent=(c0 * f_img.px_um, (c0 + n) * f_img.px_um,
                              (r0 + n) * f_img.px_um, r0 * f_img.px_um))
        row[1].add_collection(PolyCollection(rings, facecolors="none", edgecolors="yellow",
                                             linewidths=0.6))
        row[1].set_xlim(x - h, x + h); row[1].set_ylim(y + h, y - h)
        row[1].set_title("Xenium DAPI + cell outlines", fontsize=9)
        # moving (H&E) window around the transformed centre; outlines through the transform
        corners = np.array([[x - h, y - h], [x + h, y - h], [x + h, y + h], [x - h, y + h]])
        mx, my = res.to_moving_px(corners[:, 0], corners[:, 1], m_img.px_um)
        a0, a1 = int(max(mx.min(), 0)), int(min(mx.max(), m_img.shape[1]))
        b0, b1 = int(max(my.min(), 0)), int(min(my.max(), m_img.shape[0]))
        if b1 <= b0 + 1 or a1 <= a0 + 1:                # the window falls outside the target image
            row[0].text(0.5, 0.5, "outside the target image", ha="center", va="center", transform=row[0].transAxes)
            row[0].set_xticks([]); row[0].set_yticks([])
            continue
        if m_img.rgb:
            row[0].imshow(np.moveaxis(np.asarray(m_img.data[:, b0:b1, a0:a1]), 0, -1), extent=(a0, a1, b1, b0))
        else:
            row[0].imshow(robust_normalise(m_img.read(moving_channel, b0, b1, a0, a1)), cmap="gray", extent=(a0, a1, b1, b0))
        mrings = []
        for ring in rings:
            rx, ry = res.to_moving_px(ring[:, 0], ring[:, 1], m_img.px_um)
            mrings.append(np.column_stack([rx, ry]))
        row[0].add_collection(PolyCollection(mrings, facecolors="none", edgecolors="lime",
                                             linewidths=0.6))
        row[0].set_xlim(a0, a1); row[0].set_ylim(b1, b0)
        row[0].set_title(f"{label}: target + the same Xenium cell outlines", fontsize=9)
        for ax in row:
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"Xenium cell outlines on the target and on the Xenium DAPI ({size_um:.0f} µm windows)", fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s", out_png)
    return out_png
