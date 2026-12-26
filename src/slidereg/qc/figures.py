"""Pictures of a registration at the scale of single cells.

* ``make_case_overlay_grid``: one nuclei overlay per sample; ``make_cell_outline_panels``: Xenium cell outlines on both images
  (``export-final``, ``slidereg qc-images``);
* ``draw_side_by_side``: the same windows in any number of images (``slidereg register``, ``export-final``)."""
from __future__ import annotations

import logging
import textwrap
from pathlib import Path

import numpy as np

from ..core.image import robust_normalise
from ..core.polygons import XENIUM_PX_UM, assign_cells, sample_polygons
from ..core.result import RegistrationResult
from ..io.images import nearest_level
from ..io.source import QC_PX_UM
from ..io.xenium import check_files, has_nuclei, is_xenium, load_xenium_cells, load_xenium_polygons
from .windows import normalise_patch, overlay_window, qc_by_case, run_fine_qc, window_pair

log = logging.getLogger("slidereg")


def _cells_by_case(pair, geojson, in_px_um):
    """(cells, the sample of each, the names of the samples that hold cells)."""
    samples, cells = sample_polygons(geojson, in_px_um), load_xenium_cells(pair.nuclei_dir)
    case, _ = assign_cells(cells, samples)
    filled = set(case)
    if not filled - {None}:
        raise ValueError("no cell lies in any of the sample polygons; are they drawn on the fixed image, and is the unit right "
                         f"({in_px_um} um per unit)?")
    if empty := [n for n in samples if n not in filled]:
        log.warning("no cell lies in the polygon of %s", ", ".join(empty))
    return cells, case, [n for n in samples if n in filled]


def _case_centres(cells, case, names, rng, per_case=1):
    """A random cell position (um) inside each case: {case: [(x, y), ...]}."""
    out = {}
    for n in names:
        idx = np.nonzero(case == n)[0]
        if len(idx):
            pick = rng.choice(idx, min(per_case, len(idx)), replace=False)
            out[n] = [(cells.x_centroid.values[i], cells.y_centroid.values[i]) for i in pick]
    return out


def make_case_overlay_grid(res: RegistrationResult, pair, geojson, out_png, in_px_um=XENIUM_PX_UM, size_um=120.0, ncols=5,
                           seed=0, dpi=130, case_medians=None):
    """One green/magenta nuclei overlay (fixed green, moving magenta, white = agree) per sample
    polygon, at a random cell position inside it, titled with the case and the window's remaining
    shift (um, phase correlation) so the worst cases are easy to find. ``case_medians``: {case: median shift (um)} from a fine QC
    table, shown in each title next to this window's own shift (one window can be unrepresentative,
    e.g. at a tissue edge). Returns [(case, window shift, x_um, y_um)]."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from skimage.registration import phase_cross_correlation

    cells, case, names = _cells_by_case(pair, geojson, in_px_um)
    rng = np.random.default_rng(seed)
    f_img, m_img = pair.fixed.near(QC_PX_UM), pair.moving.full()
    channels = pair.fixed.channel, pair.moving.channel
    panels = []
    for n in names:
        for x, y in _case_centres(cells, case, [n], rng, per_case=8).get(n, []):
            rgb = overlay_window(res, f_img, channels[0], m_img, channels[1], x, y, size_um)
            if rgb is None:
                continue
            fx, mv = window_pair(res, f_img, channels[0], m_img, channels[1], x, y, size_um)
            s, _, _ = phase_cross_correlation(normalise_patch(fx), normalise_patch(mv),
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
        ax.set_title(f"{n}\nthis window {sh:.1f} µm" + (f" · sample median {cm:.2f} µm"
                                                         if cm is not None else ""), fontsize=8)
    fig.suptitle(f"Nuclei overlay per sample ({size_um:.0f} µm windows): {channels[0]} green, target {channels[1]} "
                 "magenta, white = aligned", fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s (%d cases)", out_png, len(panels))
    return [(p[0], p[2], p[3], p[4]) for p in panels]


def make_cell_outline_panels(res: RegistrationResult, pair, geojson, out_png, centres=None, cases=None, in_px_um=XENIUM_PX_UM,
                             size_um=120.0, n_panels=6, seed=0, dpi=130):
    """Xenium cell outlines drawn on the target (left: H&E colour, or the registration channel of a fluorescence image)
    and on the Xenium DAPI (right), for a few windows. ``centres``: list of (x_um, y_um) in the Xenium frame; default: one random position in
    each of ``cases`` (or in ``n_panels`` random cases). If registration is right, the outlines
    on the H&E enclose the same nuclei as on the DAPI. Without a Xenium run the nuclei of the fixed image are drawn."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import shapely
    from matplotlib.collections import PolyCollection

    rng = np.random.default_rng(seed)
    if centres is None:
        cells, case, names = _cells_by_case(pair, geojson, in_px_um)
        pick = cases or list(rng.permutation(names)[:n_panels])
        centres = [(n, *_case_centres(cells, case, [n], rng)[n][0]) for n in pick]
    else:
        centres = [(f"({x:.0f}, {y:.0f})", x, y) for x, y in centres]
    whose = "Xenium" if is_xenium(pair.fixed.path) else "fixed image,"
    kind = "cell" if (pair.nuclei_dir / "cell_boundaries.parquet").exists() else "nucleus"
    polys = load_xenium_polygons(pair.nuclei_dir, kind)
    cx, cy = shapely.get_coordinates(shapely.centroid(polys.geometry.values)).T
    f_img, m_img = nearest_level(pair.fixed.levels(), XENIUM_PX_UM), pair.moving.full()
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
        dapi = f_img.read(pair.fixed.channel, r0, r0 + n, c0, c0 + n)
        if dapi.size == 0:
            continue
        lo, hi = np.percentile(dapi, [1, 99.7])
        row[1].imshow(np.clip((dapi - lo) / max(hi - lo, 1e-6), 0, 1), cmap="gray",
                      extent=(c0 * f_img.px_um, (c0 + n) * f_img.px_um,
                              (r0 + n) * f_img.px_um, r0 * f_img.px_um))
        row[1].add_collection(PolyCollection(rings, facecolors="none", edgecolors="yellow",
                                             linewidths=0.6))
        row[1].set_xlim(x - h, x + h); row[1].set_ylim(y + h, y - h)
        row[1].set_title(f"{whose} {pair.fixed.channel} + {kind} outlines", fontsize=9)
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
            row[0].imshow(robust_normalise(m_img.read(pair.moving.channel, b0, b1, a0, a1)), cmap="gray", extent=(a0, a1, b1, b0))
        mrings = []
        for ring in rings:
            rx, ry = res.to_moving_px(ring[:, 0], ring[:, 1], m_img.px_um)
            mrings.append(np.column_stack([rx, ry]))
        row[0].add_collection(PolyCollection(mrings, facecolors="none", edgecolors="lime",
                                             linewidths=0.6))
        row[0].set_xlim(a0, a1); row[0].set_ylim(b1, b0)
        row[0].set_title(f"{label}: target + the same {kind} outlines", fontsize=9)
        for ax in row:
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"The same {kind} outlines on the target and on the {'Xenium DAPI' if whose == 'Xenium' else 'fixed image'} "
                 f"({size_um:.0f} µm windows)", fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s", out_png)
    return out_png


def qc_images(res, pair, geojson, out_dir, n=1000, size_um=120.0, n_outline_panels=6, cases=None, in_px_um=XENIUM_PX_UM, seed=0,
              workers=None):
    """Both pictures (``qc_nuclei_by_case.png``, ``qc_cell_outlines_on_HE.png``) and ``qc_by_case.csv``, the remaining shift per
    sample polygon in ``n`` random windows. A single window can be unrepresentative (a tissue edge), so these medians title
    the overlays and choose the samples of the outline panels: the worst and the best, unless ``cases`` names them.
    Returns a summary."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pair = pair.with_nuclear_channels()
    if not is_xenium(pair.nuclei_dir) and not has_nuclei(pair.nuclei_dir):
        raise FileNotFoundError(f"{pair.nuclei_dir}: no nucleus outlines. When the fixed image is no Xenium run, name the folder that holds "
                                "them: --nuclei (nuclei/ in the output folder of `slidereg register`)")
    check_files(pair.nuclei_dir, "cells.parquet", "nucleus_boundaries.parquet")
    pair.check_transform(res)
    *_, names = _cells_by_case(pair, geojson, in_px_um)
    if unknown := [c for c in cases or [] if c not in names]:
        raise ValueError(f"no cells in a sample named {', '.join(unknown)}; samples with cells: {', '.join(names)}")
    by = qc_by_case(run_fine_qc(res, pair, n=n, workers=workers), geojson, in_px_um)
    by.to_csv(out / "qc_by_case.csv", index=False)
    medians = dict(zip(by.case, by.median_um))
    windows = make_case_overlay_grid(res, pair, geojson, out / "qc_nuclei_by_case.png", in_px_um, size_um, seed=seed, case_medians=medians)
    ranked = by.case[(by.case != "unassigned") & (by.n >= 20)].tolist()                 # worst first, enough windows
    k = n_outline_panels // 2
    cases = cases or list(dict.fromkeys(ranked[:k] + ranked[-(n_outline_panels - k):]))
    make_cell_outline_panels(res, pair, geojson, out / "qc_cell_outlines_on_HE.png", cases=cases, in_px_um=in_px_um, size_um=size_um,
                             n_panels=n_outline_panels, seed=seed)
    return dict(out=str(out), median_um={c: round(m, 2) for c, m in medians.items()}, outline_panels=cases,
                overlay_windows=[dict(sample=c, shift_um=round(s, 1), x_um=round(x), y_um=round(y)) for c, s, x, y in windows])


def draw_side_by_side(views, outlines, centres_um, out_png, title, size_um=80.0, n=4):
    """The same windows (rows) in several images (columns) with cell or nucleus outlines: in a good registration an outline
    encloses the same nucleus in every column.

    ``views``: [(title, ``Image``, channel)], all in one um frame; channel None shows the colours. ``outlines((x0, y0, x1, y1))``
    returns the polygons of a window, in um. The first ``n`` of ``centres_um`` are drawn whose window shows something in every
    image. Returns the drawn centres."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def read(img, channel, box):
        """Pixels of the window and their extent (left, right, bottom, top) in um."""
        (sx, sy), px, (H, W) = img.shift_um, img.px_um, img.shape
        c0, r0, c1, r1 = (int(np.clip(v, 0, m)) for v, m in zip(
            (np.floor((box[0] - sx) / px), np.floor((box[1] - sy) / px), np.ceil((box[2] - sx) / px), np.ceil((box[3] - sy) / px)), (W, H, W, H)))
        if r1 - r0 < 2 or c1 - c0 < 2:
            return None, None
        a = np.moveaxis(np.asarray(img.data[:, r0:r1, c0:c1]), 0, -1) if channel is None else img.read(channel, r0, r1, c0, c1)
        return a, (c0 * px + sx, c1 * px + sx, r1 * px + sy, r0 * px + sy)

    rows = []
    for x, y in centres_um:
        box = (x - size_um / 2, y - size_um / 2, x + size_um / 2, y + size_um / 2)
        shown = [read(img, channel, box) for _, img, channel in views]
        if all(a is not None and np.ptp(a) > 0 for a, _ in shown):
            rows.append(((x, y), box, shown))
        if len(rows) == n:
            break
    if not rows:
        return []
    fig, axes = plt.subplots(len(rows), len(views), figsize=(2.6 * len(views), 2.75 * len(rows) + .4), squeeze=False,
                             constrained_layout=True)
    for i, (centre, box, shown) in enumerate(rows):
        lines = [np.asarray(g.exterior.coords) for p in outlines(box) for g in getattr(p, "geoms", [p])]
        for ax, (a, extent), (name, _, channel) in zip(axes[i], shown, views):
            ax.imshow(a if channel is None else normalise_patch(a), cmap="gray", extent=extent, interpolation="nearest")
            for xy in lines:
                ax.plot(xy[:, 0], xy[:, 1], color="black" if channel is None else "yellow", lw=.7)
            ax.set(xlim=(box[0], box[2]), ylim=(box[3], box[1]), xticks=[], yticks=[])
            if i == 0:
                ax.set_title(name, fontsize=9)
        axes[i, 0].set_ylabel(f"x {centre[0]:.0f}, y {centre[1]:.0f} um", fontsize=8)
        axes[i, 0].plot([box[0] + 5, box[0] + 25], [box[3] - 5] * 2, color="red", lw=3, solid_capstyle="butt")
    fig.suptitle(textwrap.fill(f"{title} (windows of {size_um:.0f} um, red bar 20 um)", 32 * len(views)), fontsize=10)
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    return [r[0] for r in rows]
