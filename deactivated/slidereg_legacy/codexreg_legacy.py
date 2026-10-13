"""Legacy CODEX code, moved out of slidereg.codexreg (not part of the workflow): polygon rasterisation, per-cell
aggregation of the warped polygons, the single-stage residual driver, the optional cell-anchor field decision and the
mask-change / enrichment reports. Not imported by the package."""
from __future__ import annotations

import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from slidereg.parallel import resolve_workers

log = logging.getLogger("slidereg")

# ------------------------------------------------------------------------------------------------ rasterise + aggregate
def _rasterise_tile(polys_px, order, r0, c0, n_r, n_c):
    """Label tile (uint32, 0 = background, k = index+1 into ``polys_px``) of the polygons given as (K, 2) arrays of
    (x_px, y_px) in CODEX pixel coords (continuous, edge based). Drawn in ``order`` (large first), so a pixel claimed by
    two cells ends with the smaller one. Returns (labels, number of pixels that were already claimed)."""
    from skimage.draw import polygon as draw_polygon

    lab = np.zeros((n_r, n_c), np.uint32)
    conflicts = 0
    for k in order:
        xy = polys_px[k]
        rr, cc = draw_polygon(xy[:, 1] - r0 - .5, xy[:, 0] - c0 - .5, lab.shape)
        if len(rr):
            conflicts += int((lab[rr, cc] > 0).sum())
            lab[rr, cc] = k + 1
    return lab, conflicts


def _polygons_px(gdf, res, px_um):
    """Vertices of every polygon in CODEX pixel coordinates (list of (K, 2) arrays), bounding boxes and areas (px^2)."""
    import shapely

    from .apply import transform_points

    g = gdf.geometry.values
    xy = shapely.get_coordinates(g)
    cnt = shapely.get_num_coordinates(g)
    mx, my = res.to_moving_px(xy[:, 0], xy[:, 1], px_um)
    P = np.column_stack([mx, my])
    off = np.concatenate([[0], np.cumsum(cnt)])
    polys = [P[off[i]:off[i + 1]] for i in range(len(g))]
    bb = np.array([[p[:, 0].min(), p[:, 1].min(), p[:, 0].max(), p[:, 1].max()] for p in polys])
    area = np.array([0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1))) for p in polys])
    return polys, bb, area


def aggregate_polygons(res, xenium_dir, image, out_prefix=None, channels=None, tile_px=4096, workers=None, write_masks=False, max_tiles=None):
    """LEGACY (``mask_mode='legacy_polygons'``): transform the Xenium polygons first and rasterise them in CODEX space.
    The default is ``aggregate_masks`` (warp canonical label masks). Aggregate the CODEX channels per cell.

    Returns (table, stats): ``table`` has one row per Xenium cell id: pixel counts of the nucleus and cell masks,
    centroids (CODEX px) and the mean of every channel over the nucleus mask (``nuc_<ch>``), the cell mask (``cell_<ch>``)
    and the cell mask without the nucleus (``cyto_<ch>``). ``stats``: conflict pixels, cells without pixels.
    ``write_masks`` + ``out_prefix``: ``<prefix>_{cell,nucleus}_labels.zarr`` (uint32, value = row + 1 of the table).
    """
    import pandas as pd

    from .apply import load_xenium_polygons

    cells = load_xenium_polygons(xenium_dir, "cell")
    nuclei = load_xenium_polygons(xenium_dir, "nucleus")
    ids = cells.cell_id.values
    index = {c: i for i, c in enumerate(ids)}
    names = list(image.channel_names)
    chans = list(range(len(names))) if channels is None else [names.index(c) if isinstance(c, str) else c for c in channels]
    cnames = [names[i] for i in chans]
    px = image.px_um
    ny, nx = image.shape
    out = {}
    for kind, gdf in (("cell", cells), ("nucleus", nuclei)):
        polys, bb, area = _polygons_px(gdf, res, px)
        gi = np.array([index[c] for c in gdf.cell_id.values])
        out[kind] = dict(polys=polys, bb=bb, order=np.argsort(-area, kind="stable"), gi=gi, area=area)
    store = {}
    if write_masks and out_prefix:
        import zarr

        for kind in ("cell", "nucleus"):
            store[kind] = zarr.open(str(out_prefix) + "_%s_labels.zarr" % kind, mode="w", shape=(ny, nx),
                                    chunks=(1024, 1024), dtype=np.uint32)
            store[kind].attrs.update(pixel_size_um=px, note="value = row index + 1 in the aggregation table (0 = background)")
    n = len(ids)
    S = {k: np.zeros((n, len(chans))) for k in ("cell", "nucleus")}
    N = {k: np.zeros(n) for k in ("cell", "nucleus")}
    cx = {k: np.zeros(n) for k in ("cell", "nucleus")}
    cy = {k: np.zeros(n) for k in ("cell", "nucleus")}
    conflicts = {"cell": 0, "nucleus": 0}
    jobs = [(r, c) for r in range(0, ny, tile_px) for c in range(0, nx, tile_px)]
    if max_tiles:
        jobs = jobs[len(jobs) // 2: len(jobs) // 2 + max_tiles]

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile_px, ny), min(c0 + tile_px, nx)
        res_t = {}
        data = None
        for kind in ("cell", "nucleus"):
            o = out[kind]
            hit = np.nonzero((o["bb"][:, 2] >= c0) & (o["bb"][:, 0] <= c1) & (o["bb"][:, 3] >= r0) & (o["bb"][:, 1] <= r1))[0]
            if len(hit) == 0:
                continue
            order = hit[np.argsort(-o["area"][hit], kind="stable")]
            lab, conf = _rasterise_tile(o["polys"], order, r0, c0, r1 - r0, c1 - c0)
            if kind in store:
                store[kind][r0:r1, c0:c1] = lab
            if data is None:
                data = np.stack([np.asarray(image.data[ci, r0:r1, c0:c1]) for ci in chans]).astype(np.float32)
            flat = lab.ravel()
            present = np.unique(flat[flat > 0])
            if len(present) == 0:
                res_t[kind] = (present, None, None, None, None, conf)
                continue
            m = flat > 0
            lk = flat[m]
            cnt = np.bincount(lk, minlength=len(o["polys"]) + 1)[present]
            sums = np.stack([np.bincount(lk, weights=data[ci].ravel()[m], minlength=len(o["polys"]) + 1)[present]
                             for ci in range(len(chans))], axis=1)
            yy, xx = np.divmod(np.nonzero(m)[0], c1 - c0)
            sx = np.bincount(lk, weights=xx + c0 + .5, minlength=len(o["polys"]) + 1)[present]
            sy = np.bincount(lk, weights=yy + r0 + .5, minlength=len(o["polys"]) + 1)[present]
            res_t[kind] = (present, cnt, sums, sx, sy, conf)
        return res_t

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k_job, res_t in enumerate(ex.map(do, jobs)):
            for kind, v in res_t.items():
                present, cnt, sums, sx, sy, conf = v
                conflicts[kind] += conf
                if cnt is None:
                    continue
                g = out[kind]["gi"][present - 1]
                np.add.at(N[kind], g, cnt)
                np.add.at(S[kind], g, sums)
                np.add.at(cx[kind], g, sx)
                np.add.at(cy[kind], g, sy)
            if (k_job + 1) % 10 == 0:
                log.info("aggregation tile %d/%d", k_job + 1, len(jobs))
    tab = pd.DataFrame(dict(cell_id=ids))
    for kind, tag in (("nucleus", "nuc"), ("cell", "cell")):
        tab["%s_n_px" % tag] = N[kind]
        tab["%s_area_um2" % tag] = N[kind] * px ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            tab["%s_x_px" % tag] = cx[kind] / N[kind]
            tab["%s_y_px" % tag] = cy[kind] / N[kind]
            for j, nm in enumerate(cnames):
                tab["%s_%s" % (tag, nm)] = S[kind][:, j] / N[kind]
    cyto_n = N["cell"] - N["nucleus"]
    with np.errstate(invalid="ignore", divide="ignore"):
        for j, nm in enumerate(cnames):
            tab["cyto_%s" % nm] = np.where(cyto_n > 0, (S["cell"][:, j] - S["nucleus"][:, j]) / cyto_n, np.nan)
    tab["cyto_n_px"] = cyto_n
    stats = dict(conflict_pixels=conflicts, cells_without_cell_pixels=int((N["cell"] == 0).sum()),
                 cells_without_nucleus_pixels=int((N["nucleus"] == 0).sum()), n_cells=int(n))
    if out_prefix:
        tab.to_parquet(str(out_prefix) + "_aggregates.parquet")
    return tab, stats


# --------------------------------------------------------------------------------------------------------------- QC
def mask_change_report(tab0, tab1, px_um=0.5062):
    """How the residual field changed the warped masks (final vs base transform): retained / lost ids, area ratios,
    centroid shifts, empty nuclei, 6-nearest-neighbour sets of the nucleus centroids."""
    from scipy.spatial import cKDTree

    r = {}
    for tag in ("cell", "nuc", "cyto"):
        a0, a1 = tab0["%s_n_px" % tag].values, tab1["%s_n_px" % tag].values
        ok = (a0 > 0) & (a1 > 0)
        ratio = a1[ok] / a0[ok]
        d = np.hypot(tab1["%s_x_px" % tag].values - tab0["%s_x_px" % tag].values,
                     tab1["%s_y_px" % tag].values - tab0["%s_y_px" % tag].values)[ok] * px_um
        r[tag] = dict(retained_both=int(ok.sum()), lost_by_residual=int(((a0 > 0) & (a1 == 0)).sum()),
                      gained_by_residual=int(((a0 == 0) & (a1 > 0)).sum()),
                      area_ratio_median=float(np.median(ratio)), area_ratio_p01=float(np.percentile(ratio, 1)),
                      area_ratio_p99=float(np.percentile(ratio, 99)), frac_area_change_gt10pct=float((np.abs(ratio - 1) > .1).mean()),
                      centroid_shift_um_median=float(np.median(d)), centroid_shift_um_p99=float(np.percentile(d, 99)))
    ok = (tab0.nuc_n_px > 0) & (tab1.nuc_n_px > 0)
    P0 = np.column_stack([tab0.nuc_x_px[ok], tab0.nuc_y_px[ok]])
    P1 = np.column_stack([tab1.nuc_x_px[ok], tab1.nuc_y_px[ok]])
    for k in (3, 6):
        n0 = cKDTree(P0).query(P0, k + 1)[1][:, 1:]
        n1 = cKDTree(P1).query(P1, k + 1)[1][:, 1:]
        r["knn_%d_changed_frac" % k] = float(np.mean([set(a) != set(b) for a, b in zip(n0, n1)]))
    return r


def area_vs_xenium(tab):
    """Warped mask area / native Xenium area (cells.parquet); about 1 where the masks survive the pixel grid change."""
    out = {}
    for tag, col in (("cell", "xenium_cell_area_um2"), ("nuc", "xenium_nucleus_area_um2")):
        if col in tab:
            ok = (tab["%s_n_px" % tag] > 0) & (tab[col] > 0)
            q = tab["%s_area_um2" % tag][ok] / tab[col][ok]
            out[tag] = dict(median=float(q.median()), p01=float(q.quantile(.01)), p99=float(q.quantile(.99)))
    return out


def enrichment_report(tab, markers=("DAPI", "Ki67", "FOXP3")):
    """Nuclear signal enrichment: median / mean over cells of log2((nuclear mean + 1) / (cytoplasm mean + 1)); DAPI should rise
    when the nucleus mask sits on the nuclei."""
    r = {}
    for m in markers:
        if "nuc_%s" % m in tab and "cyto_%s" % m in tab:
            e = np.log2((tab["nuc_%s" % m] + 1) / (tab["cyto_%s" % m] + 1)).replace([np.inf, -np.inf], np.nan)
            r[m] = dict(median=float(e.median()), mean=float(e.mean()))
    return r


def register_codex_single_stage(xenium_dir, codex_path, base_dir, out_dir, fixed_kind=None, moving_kind=None,
                            fixed_pixel_size_um=None, moving_pixel_size_um=None, workers=None, channels=None,
                            write_masks=True, p=None, mask_mode="masks", reuse_residual=True, export_polygons=False,
                            **kw):
    """Whole CODEX refinement. 1) residual field (``out_dir/residual`` = full transform = base + field, usable by every other
    command; reused if already there); 2) default ``mask_mode='masks'``: canonical masks (``out_dir/canonical``), warped
    with the base and with the final transform, aggregation per cell (nucleus / cell / cytoplasm) and QC;
    ``mask_mode='legacy_polygons'``: the older transform-polygons-then-rasterise path. ``export_polygons``: also write
    the transformed polygons (visualisation only). ``base_dir``: the Xenium -> CODEX registration output dir.
    Writes ``out_dir/codex_residual.json``; returns the report."""
    import pandas as pd

    from .loaders import open_pyramid
    from .nucleusreg import refine_stage2
    from .presets import get_preset
    from .register import load_result

    if mask_mode not in ("masks", "legacy_polygons"):
        raise ValueError("mask_mode must be 'masks' or 'legacy_polygons'")
    p = dict(CODEX_RESIDUAL, **(p or {}))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    nw = resolve_workers(workers)
    pre = get_preset("xenium_codex")
    T = {}
    res0 = load_result(base_dir)
    t0 = time.time()
    if reuse_residual and (out / "residual" / "stage2.json").exists():
        res1 = load_result(out / "residual")
        rep = json.loads((out / "residual" / "stage2.json").read_text())
        T["residual_field_s"] = None                       # reused (see the earlier report for its time)
    else:
        res1, rep = refine_stage2(res0, xenium_dir, codex_path, pre.fixed_channel, pre.moving_channel, out / "residual",
                                  fixed_kind, moving_kind, fixed_pixel_size_um, moving_pixel_size_um, p2=p, workers=nw)
        T["residual_field_s"] = time.time() - t0
    image = open_pyramid(codex_path, moving_kind, moving_pixel_size_um)[0]
    cells_tab = pd.read_parquet(Path(xenium_dir) / "cells.parquet", columns=["cell_id", "cell_area", "nucleus_area"])
    canon = None
    if mask_mode == "masks":
        from .codexmasks import aggregate_masks, build_canonical_masks

        cdir = out / "canonical"
        t0 = time.time()
        if (cdir / "canonical.json").exists():
            canon = json.loads((cdir / "canonical.json").read_text())
        else:
            canon = build_canonical_masks(xenium_dir, cdir, workers=nw)
        T["canonical_masks_s"] = time.time() - t0
        agg_fn = lambda res, prefix, wm: aggregate_masks(res, cdir, image, cells_tab, prefix, channels, workers=nw, write_masks=wm)
    else:
        agg_fn = lambda res, prefix, wm: aggregate_polygons(res, xenium_dir, image, prefix, channels, workers=nw, write_masks=wm)
    agg = {}
    for name, res in (("base", res0), ("final", res1)):
        t0 = time.time()
        agg[name] = agg_fn(res, out / name, write_masks and name == "final")
        T["aggregate_%s_s" % name] = time.time() - t0
    t0 = time.time()
    tb, tf = agg["base"][0], agg["final"][0]
    lost_ids = tf.cell_id[(tf.cell_n_px == 0)]
    empty_nuc = tf.cell_id[(tf.nuc_n_px == 0) & (cells_tab.nucleus_area.values > 0)]
    pd.DataFrame(dict(cell_id=lost_ids)).to_parquet(out / "lost_cell_ids.parquet")
    pd.DataFrame(dict(cell_id=empty_nuc)).to_parquet(out / "empty_nucleus_cell_ids.parquet")
    out_rep = dict(params=p, mask_mode=mask_mode, canonical=canon, residual=rep,
                   mask_stats={k: v[1] for k, v in agg.items()},
                   retained_cell_ids=int((tf.cell_n_px > 0).sum()), lost_cell_ids=int(len(lost_ids)),
                   empty_nuclei_final=int(len(empty_nuc)), empty_nuclei_base=int(((tb.nuc_n_px == 0) & (cells_tab.nucleus_area.values > 0)).sum()),
                   mask_change=mask_change_report(tb, tf, image.px_um),
                   area_vs_xenium={k: area_vs_xenium(v[0]) for k, v in agg.items()},
                   enrichment={k: enrichment_report(v[0]) for k, v in agg.items()},
                   canonical_segmentation_unchanged=True)
    if export_polygons:
        from .apply import load_xenium_polygons, transform_polygons

        for kind in ("cell", "nucleus"):
            g = transform_polygons(load_xenium_polygons(xenium_dir, kind), res1, to="px", px_um=image.px_um)
            g.to_parquet(out / ("polygons_%s_codex_px.parquet" % kind))
    T["qc_s"] = time.time() - t0
    out_rep["timings"] = T
    (out / "codex_residual.json").write_text(json.dumps(out_rep, indent=1, default=float))
    return out_rep



def anchor_decision(rep, d, min_gain=0.03):
    """Optional cell-anchor field: accepted only if (1) the per-cell residuals are spatially coherent, (2) held-out nuclei
    improve (median and p90 by >= ``min_gain`` relative, contrast not worse), (3) no fold-over. Returns (bool, details)."""
    from .coherence import coherence_summary, is_coherent

    q = d[d.keep]
    q = q.sample(min(len(q), 60_000), random_state=0)
    coh = coherence_summary(q[["x_um", "y_um"]].values, q[["dx_um", "dy_um"]].values, n_perm=49)
    a = rep["heldout"].get("all")
    det = dict(coherence={k: coh.get(k) for k in ("n", "median_um", "loo_r2", "coherent_um", "morans_i", "morans_p")},
               coherent=bool(is_coherent(coh, min_moran_p=0.05, min_r2=0.3, min_c=0.3, min_coherent_um=0.3)))
    if a:
        rel = lambda x1, x2: (x1 - x2) / max(x1, 1e-9)
        det["median_gain"] = float(rel(a["stage1"]["median_um"], a["stage2"]["median_um"]))
        det["p90_gain"] = float(rel(a["stage1"]["p90_um"], a["stage2"]["p90_um"]))
        det["contrast_change"] = float(a["stage2"]["contrast_median"] - a["stage1"]["contrast_median"])
    j = rep["deformation"]["jac_stage2"]
    det["no_foldover"] = bool(j["min"] >= 0.3 and j["frac_lt_0_5"] + j["frac_gt_2"] <= 1e-3)
    ok = (det["coherent"] and a is not None and det["median_gain"] >= min_gain and det["p90_gain"] >= min_gain
          and det["contrast_change"] >= 0.0 and det["no_foldover"])
    det["accepted"] = bool(ok)
    return bool(ok), det

