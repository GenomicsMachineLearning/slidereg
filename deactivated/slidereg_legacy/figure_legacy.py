"""Functions moved out of slidereg.figure (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import json
import logging
from pathlib import Path
import numpy as np
from slidereg.geo import XENIUM_PX_UM, assign_points_to_polygons, load_xenium_cells
from slidereg.image import robust_normalise
from slidereg.loaders import open_pyramid
from slidereg.register import RegistrationResult


def _thumb(levels, target_um, channel):
    img = min(levels, key=lambda im: abs(np.log(im.px_um / target_um)))
    if img.rgb:
        rgb = np.moveaxis(np.asarray(img.data[:, :, :]), 0, -1)
        return rgb, img
    return robust_normalise(img.read(channel)), img


def make_overview_figure(fixed_path, moving_path, res: RegistrationResult, geojson, out_png,
                         fixed_kind=None, moving_kind=None, fixed_channel="DAPI",
                         fixed_pixel_size_um=None, moving_pixel_size_um=None, cache_dir=None,
                         in_px_um=XENIUM_PX_UM, thumb_um=27.0, moving_thumb_um=8.0,
                         max_cells=120_000, dpi=150, seed=0, title=None):
    """Write the two-panel PNG. ``fixed_path`` must be a Xenium output dir (cell centroids come from
    its ``cells.parquet``). ``geojson``: sample polygons in ``in_px_um`` um per unit (Xenium px)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import shapely
    from matplotlib.collections import LineCollection

    from .apply import transform_points

    gj = json.loads(Path(geojson).read_text())
    names = [(f.get("properties") or {}).get("name") or f"feature_{i}"
             for i, f in enumerate(gj["features"])]
    geoms = [shapely.transform(shapely.from_geojson(json.dumps(f["geometry"])),
                               lambda xy: xy * in_px_um) for f in gj["features"]]
    cells = load_xenium_cells(fixed_path)
    case, _ = assign_points_to_polygons(cells.x_centroid, cells.y_centroid, gj, in_px_um)
    keep = np.random.default_rng(seed).permutation(len(cells))[:max_cells]
    cx, cy, cc = cells.x_centroid.values[keep], cells.y_centroid.values[keep], case[keep]
    cmap = plt.get_cmap("tab20")
    col = {n: cmap(i % 20) for i, n in enumerate(names)}
    colors = np.array([col.get(c, (0.55, 0.55, 0.55, 1.0)) if c is not None else
                       (0.55, 0.55, 0.55, 1.0) for c in cc])

    fx_img, fx_lv = _thumb(open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um), thumb_um,
                           fixed_channel)
    mv_img, mv_lv = _thumb(open_pyramid(moving_path, moving_kind, moving_pixel_size_um, cache_dir),
                           moving_thumb_um, 0)
    ext = lambda lv: (0, lv.shape0[1] * lv.px0_um, lv.shape0[0] * lv.px0_um, 0)

    fig, axes = plt.subplots(1, 2, figsize=(13, 14.5), constrained_layout=True)
    panels = (("Xenium DAPI (fixed)", fx_img, ext(fx_lv), lambda xy: xy, "gray"),
              ("H&E (moving), after registration", mv_img, ext(mv_lv),
               lambda xy: transform_points(xy, res, "um"), None))
    for ax, (ttl, img, extent, tf, cm) in zip(axes, panels):
        ax.imshow(img, extent=extent, cmap=cm, interpolation="nearest")
        pts = tf(np.column_stack([cx, cy]))
        ax.scatter(pts[:, 0], pts[:, 1], s=1.0, c=colors, alpha=0.9, linewidths=0,
                   rasterized=True)
        segs, labels = [], []
        for n, g in zip(names, geoms):
            gd = shapely.segmentize(g, 50.0)
            for ring in shapely.get_parts(shapely.get_rings(gd)[:1]):
                xy = shapely.get_coordinates(ring)
                segs.append(tf(xy))
            c = shapely.get_coordinates(shapely.centroid(g))
            labels.append((n, tf(c)[0]))
        ax.add_collection(LineCollection(segs, colors="black", linewidths=1.2))
        for n, (x, y) in labels:
            ax.text(x, y, n.replace("Case_", ""), fontsize=6, ha="center", va="center",
                    color="black", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                                             alpha=0.7))
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_title(ttl, fontsize=11)
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
    fig.suptitle(title or "Sample polygons and cells (coloured by case) before and after "
                 "registration", fontsize=12)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    log.info("wrote %s", out_png)
    return out_png
