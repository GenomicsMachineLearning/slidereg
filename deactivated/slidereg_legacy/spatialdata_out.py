"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use export-final (and slidereg.open_zarr_targz + spatialdata.read_zarr).

One SpatialData object per tissue sample, in H&E pixel coordinates, shipped as ``.zarr.tar.gz``.

For every sample polygon (``SampleCoordinates.geojson``; its ``name`` is the sample id) of a slide that was
registered with ``slidereg register`` / ``register-samples``, this writes a SpatialData zarr that holds, all in
the **pixel coordinates of the original H&E image** (``global`` coordinate system, pixel (0, 0) = top left of
the H&E scan, pixel size ``moving_px0_um``):

=====================  =====================================================================================
``images/he``          the H&E crop around the sample (RGB, uint8), placed with a translation
``images/morphology``  the Xenium morphology image (all ``morphology_focus`` channels, uint16) **moved onto the
                       same H&E pixel grid** (the inverse of the registration transform), same placement
``shapes/cell_boundaries``  the Xenium cell outlines of the cells in the sample, moved to H&E pixels
                       (index = ``cell_id``)
``shapes/sample_polygon``   the sample polygon, moved to H&E pixels (index = sample id)
``tables/table``       the cell x gene counts (``cell_feature_matrix.h5``) of the same cells, annotating
                       ``cell_boundaries``; ``obs`` has the cell centroid in H&E pixels and in Xenium um, the
                       sample id and the cell metadata of ``cells.parquet``
=====================  =====================================================================================

A cell belongs to the (first) polygon that contains its centroid; ``obs['n_polygons']`` is how many polygons
contain it (more than 1 where hand-drawn polygons overlap). Cells outside every polygon are not exported.

Read one back with ``slidereg.open_sample_targz(path)`` (extracts into ``$TMPDIR`` once) or by unpacking it and
``spatialdata.read_zarr``. Written with the spatialdata version recorded in ``slidereg_metadata.json`` inside the zarr.
"""
from __future__ import annotations

from ._deprecated import deprecated

import json
import logging
import multiprocessing as mp
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from .geo import XENIUM_PX_UM, _shapes, assign_cells  # noqa: F401  (assign_cells moved to geo)
from .parallel import resolve_workers, set_workers

log = logging.getLogger("slidereg")

ROWS_PER_CHUNK = 1024


def _init_worker(threads):
    set_workers(threads)


# ------------------------------------------------------------------------------------ geometry

@deprecated("export-final")
def inverse_maps(res, region_um, coarse_px, crop_px, node_um=20.0):
    """Where does each pixel of an H&E crop come from in the Xenium image?

    ``res.to_moving_um`` maps Xenium um -> H&E um. It is sampled on a ``node_um`` grid over ``region_um``
    (x0, y0, x1, y1 in Xenium um) and inverted by interpolation (the transform is smooth, so this is far
    below a pixel). crop_px = (r0, r1, c0, c1) in H&E pixels. Returns coarse arrays on the crop grid
    subsampled every ``coarse_px`` pixels: (rows, cols, X_um, Y_um, valid), where X/Y are Xenium um.
    """
    from scipy.interpolate import LinearNDInterpolator
    from scipy.ndimage import distance_transform_edt

    x0, y0, x1, y1 = region_um
    xs = np.arange(x0, x1 + node_um, node_um)
    ys = np.arange(y0, y1 + node_um, node_um)
    X, Y = np.meshgrid(xs, ys)
    qx, qy = res.to_moving_um(X, Y)
    f = LinearNDInterpolator(np.column_stack([qx.ravel(), qy.ravel()]),
                             np.column_stack([X.ravel(), Y.ravel()]))
    r0, r1, c0, c1 = crop_px
    px = res.moving_px0_um
    rows = np.arange(0, r1 - r0 + coarse_px, coarse_px)
    cols = np.arange(0, c1 - c0 + coarse_px, coarse_px)
    gx, gy = np.meshgrid((c0 + cols + 0.5) * px, (r0 + rows + 0.5) * px)
    P = f(np.column_stack([gx.ravel(), gy.ravel()]))
    valid = ~np.isnan(P[:, 0]).reshape(gx.shape)
    PX, PY = P[:, 0].reshape(gx.shape), P[:, 1].reshape(gx.shape)
    if (~valid).any():                                  # fill outside the region by the nearest valid value
        idx = distance_transform_edt(~valid, return_distances=False, return_indices=True)
        PX, PY = PX[tuple(idx)], PY[tuple(idx)]
    return rows, cols, PX, PY, valid


@deprecated("export-final")
def warp_xenium_to_he(channels_img, res, region_um, crop_px, coarse_px=16, order=1, dtype=np.uint16,
                      channel_idx=None):
    """The Xenium image (``Image`` level 0) resampled onto the H&E pixel grid of the crop (r0, r1, c0, c1).

    Returns (C, r1 - r0, c1 - c0) in ``dtype``; pixels whose source lies outside ``region_um`` are 0."""
    from scipy.ndimage import map_coordinates

    r0, r1, c0, c1 = crop_px
    h, w = r1 - r0, c1 - c0
    rows, cols, PX, PY, valid = inverse_maps(res, region_um, coarse_px, crop_px)
    px = channels_img.px_um
    sx, sy = channels_img.shift_um
    U = (PX - sx) / px - 0.5                             # source pixel indices (centre based)
    V = (PY - sy) / px - 0.5
    ok = valid & (U >= -1) & (V >= -1) & (U <= channels_img.shape[1]) & (V <= channels_img.shape[0])
    if not ok.any():
        raise ValueError("the crop does not overlap the Xenium image")
    a0, a1 = max(int(np.floor(V[ok].min())) - 2, 0), min(int(np.ceil(V[ok].max())) + 3, channels_img.shape[0])
    b0, b1 = max(int(np.floor(U[ok].min())) - 2, 0), min(int(np.ceil(U[ok].max())) + 3, channels_img.shape[1])
    n_ch = len(channels_img.channel_names)
    channel_idx = list(range(n_ch)) if channel_idx is None else channel_idx
    wins = [channels_img.read(c, a0, a1, b0, b1) for c in channel_idx]
    out = np.zeros((len(channel_idx), h, w), dtype)
    hi = np.iinfo(dtype).max
    # bilinear interpolation of the coarse maps to every pixel, chunk by chunk
    ci = (np.arange(w) / coarse_px)
    for s in range(0, h, ROWS_PER_CHUNK):
        e = min(s + ROWS_PER_CHUNK, h)
        ri = (np.arange(s, e) / coarse_px)
        rr, cc = np.meshgrid(ri, ci, indexing="ij")
        co = np.stack([rr.ravel(), cc.ravel()])
        u = map_coordinates(U, co, order=1, mode="nearest").reshape(rr.shape)
        v = map_coordinates(V, co, order=1, mode="nearest").reshape(rr.shape)
        m = map_coordinates(valid.astype(np.float32), co, order=1, mode="nearest").reshape(rr.shape) > 0.5
        for k, win in enumerate(wins):
            val = map_coordinates(win, [v - a0, u - b0], order=order, mode="constant", cval=0.0)
            val[~m] = 0
            out[k, s:e] = np.clip(np.rint(val), 0, hi).astype(dtype)
    return out


# ----------------------------------------------------------------------------- slide-level data

@deprecated("export-final")
def load_cell_table(xenium_dir):
    """(AnnData of the cell_feature_matrix.h5, DataFrame of cells.parquet indexed by cell_id)."""
    import pandas as pd
    import scanpy as sc

    xd = Path(xenium_dir)
    ad = sc.read_10x_h5(xd / "cell_feature_matrix.h5")
    ad.var_names_make_unique()
    cells = pd.read_parquet(xd / "cells.parquet")
    cells["cell_id"] = cells["cell_id"].astype(str)
    cells = cells.set_index("cell_id", drop=False)
    ad.obs_names = ad.obs_names.astype(str)
    return ad, cells


# ----------------------------------------------------------------------------------- the worker

def _export_one(t):
    """Worker: build and ship the SpatialData archive of one sample."""
    import geopandas as gpd
    import shapely
    import spatialdata as sd
    from spatialdata.models import Image2DModel, ShapesModel, TableModel
    from spatialdata.transformations import Identity, Translation

    from .archive import build_zarr_targz
    from .loaders import open_pyramid

    t0 = time.time()
    res = t["res"]
    name = t["name"]
    poly_um = shapely.from_wkt(t["polygon_wkt"])
    ext_y, ext_x = res.fixed_extent_um
    bx0, by0, bx1, by1 = poly_um.bounds
    m = t["margin_um"]
    region = (max(bx0 - m, 0.0), max(by0 - m, 0.0), min(bx1 + m, ext_x), min(by1 + m, ext_y))
    # H&E crop = bounding box (plus a few pixels) of the region moved onto the H&E image
    xs = np.linspace(region[0], region[2], 60)
    ys = np.linspace(region[1], region[3], 60)
    X, Y = np.meshgrid(xs, ys)
    qx, qy = res.to_moving_um(X, Y)
    pxh = res.moving_px0_um
    he_h, he_w = int(res.moving_extent_um[0] / pxh), int(res.moving_extent_um[1] / pxh)
    pad = 8
    c0, c1 = max(int(np.floor(qx.min() / pxh)) - pad, 0), min(int(np.ceil(qx.max() / pxh)) + pad, he_w)
    r0, r1 = max(int(np.floor(qy.min() / pxh)) - pad, 0), min(int(np.ceil(qy.max() / pxh)) + pad, he_h)
    crop = (r0, r1, c0, c1)

    he_levels = open_pyramid(t["moving"], t["moving_kind"], t["moving_px"])
    he0 = he_levels[0]
    he_arr = np.asarray(he0.data[:, r0:r1, c0:c1])                       # (3, h, w) uint8
    x_levels = open_pyramid(t["fixed"], t["fixed_kind"], t["fixed_px"])
    x0 = x_levels[0]
    mpx = t["morphology_px_um"]
    if mpx is None or abs(mpx - pxh) < 1e-9:
        morph = warp_xenium_to_he(x0, res, region, crop)
        morph_tf = Translation([c0, r0], axes=("x", "y"))
    else:                                                                # a coarser grid, scaled back to H&E pixels
        from spatialdata.transformations import Scale, Sequence

        f = mpx / pxh
        crop_m = (int(np.ceil(r0 / f)), int(np.floor(r1 / f)), int(np.ceil(c0 / f)), int(np.floor(c1 / f)))
        res_m = _with_px(res, mpx)
        morph = warp_xenium_to_he(x0, res_m, region, crop_m)
        morph_tf = Sequence([Scale([f, f], axes=("x", "y")),
                             Translation([crop_m[2] * f, crop_m[0] * f], axes=("x", "y"))])

    sf = tuple(t["scale_factors"])
    he_img = Image2DModel.parse(he_arr, dims=("c", "y", "x"), c_coords=["r", "g", "b"],
                                transformations={"global": Translation([c0, r0], axes=("x", "y"))},
                                scale_factors=sf, chunks=(1, 1024, 1024))
    mo_img = Image2DModel.parse(morph, dims=("c", "y", "x"), c_coords=list(x0.channel_names),
                                transformations={"global": morph_tf}, scale_factors=sf,
                                chunks=(1, 1024, 1024))
    cells_gdf = t["cells_he"]                                            # GeoDataFrame in H&E px, index cell_id
    shapes = {"cell_boundaries": ShapesModel.parse(cells_gdf, transformations={"global": Identity()})}
    poly_he = shapely.transform(poly_um, lambda xy: np.column_stack(
        [np.asarray(res.to_moving_um(xy[:, 0], xy[:, 1])[0]) / pxh,
         np.asarray(res.to_moving_um(xy[:, 0], xy[:, 1])[1]) / pxh]))
    sp = gpd.GeoDataFrame({"sample_id": [name]}, geometry=[poly_he], index=[name])
    shapes["sample_polygon"] = ShapesModel.parse(sp, transformations={"global": Identity()})
    adata = t["adata"].copy()
    adata.obs["region"] = "cell_boundaries"
    adata.obs["region"] = adata.obs["region"].astype("category")
    table = TableModel.parse(adata, region="cell_boundaries", region_key="region", instance_key="cell_id")
    sdata = sd.SpatialData(images={"he": he_img, "morphology": mo_img}, shapes=shapes,
                           tables={"table": table})
    meta = dict(sample_id=name, slide=t["slide"], n_cells=int(adata.n_obs),
                coordinate_system="global = pixels of the original H&E image",
                he_pixel_size_um=pxh, he_crop_rows_cols=[r0, r1, c0, c1],
                morphology_channels=list(x0.channel_names), morphology_pixel_size_um=mpx or pxh,
                morphology_source=t["fixed"], he_source=t["moving"],
                xenium_region_um=list(region), transform=t["transform_dir"], preset=res.preset,
                spatialdata_version=sd.__version__, slidereg_version=_version(),
                cell_assignment="first polygon containing the cell centroid; obs.n_polygons counts overlaps")

    def build(zdir):
        sdata.write(zdir)
        (Path(zdir) / "slidereg_metadata.json").write_text(json.dumps(meta, indent=1))

    build_zarr_targz(build, t["out_path"], tmpdir=t["tmpdir"], level=t["level"], workers=t["threads"])
    return dict(name=name, out=str(t["out_path"]), n_cells=int(adata.n_obs), crop=list(crop),
                shape_he=list(he_arr.shape), shape_morph=list(morph.shape),
                seconds=round(time.time() - t0, 1))


def _version():
    from . import __version__

    return __version__


def _with_px(res, px_um):
    """A shallow copy of ``res`` whose moving pixel size is ``px_um`` (for a coarser output grid)."""
    import copy

    r = copy.copy(res)
    r.moving_px0_um = px_um
    return r


# --------------------------------------------------------------------------------- the driver

@deprecated("export-final (and slidereg.open_zarr_targz + spatialdata.read_zarr)")
def export_samples_spatialdata(transform, fixed, moving, geojson, out_dir, slide="slide", fixed_kind=None,
                               moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                               in_px_um=XENIUM_PX_UM, margin_um=100.0, morphology_px_um=None,
                               only=None, parallel=None, workers=None, scale_factors=(2, 2, 2),
                               level=1, tmpdir=None, overwrite=False):
    """Write ``<out_dir>/<slide>__<sample_id>.zarr.tar.gz`` for every polygon of ``geojson`` (see the module
    docstring for the content) and ``<slide>__samples.csv`` (sample id, file, cell count, crop).

    transform: the registration (output dir or ``RegistrationResult``); fixed: the Xenium output dir;
    moving: the H&E image. margin_um: the region around each polygon that is exported (um in Xenium
    space). morphology_px_um: pixel size of the moved Xenium image on the H&E grid (default: the H&E
    pixel size; a larger value saves space, the image is then placed with a scale transform).
    parallel: samples written at the same time. Existing archives are skipped unless ``overwrite``.
    Returns the list of per-sample result dicts."""
    import pandas as pd

    from .apply import load_xenium_polygons, transform_polygons
    from .register import RegistrationResult, load_result

    res = transform if isinstance(transform, RegistrationResult) else load_result(transform)
    transform_dir = "" if isinstance(transform, RegistrationResult) else str(transform)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    gj = json.loads(Path(geojson).read_text())
    names, geoms = _shapes(gj, in_px_um)
    if len(set(names)) != len(names):
        raise ValueError("sample names (the sample ids) must be unique in the GeoJSON")
    n_workers = resolve_workers(workers)
    log.info("loading the cell table and cell outlines of %s", fixed)
    adata_all, cells = load_cell_table(fixed)
    who, n_poly = assign_cells(cells, dict(zip(names, geoms)))
    cells = cells.assign(sample_id=who, n_polygons=n_poly)
    gdf = load_xenium_polygons(fixed)
    gdf = gdf[gdf.index.isin(cells.index[cells["sample_id"].notna()])]
    gdf_he = transform_polygons(gdf, res, "px", workers=n_workers, add_centroid=True)
    gdf_he = gdf_he.drop(columns=["x_px", "y_px"]).set_index("cell_id", drop=False)
    gdf_he.index = gdf_he.index.astype(str)
    cx, cy = res.to_moving_um(cells["x_centroid"].to_numpy(), cells["y_centroid"].to_numpy())
    cells = cells.assign(x_he_px=np.asarray(cx) / res.moving_px0_um, y_he_px=np.asarray(cy) / res.moving_px0_um)

    tasks = []
    for nm, g in zip(names, geoms):
        if only and nm not in only:
            continue
        path = out / f"{slide}__{nm}.zarr.tar.gz"
        if path.exists() and not overwrite:
            log.info("%s exists, skipped", path.name)
            continue
        ids = cells.index[cells["sample_id"] == nm]
        ids = ids[ids.isin(adata_all.obs_names)]
        ad = adata_all[ids].copy()
        obs = cells.loc[ids, [c for c in cells.columns if c != "cell_id"]].copy()
        obs.insert(0, "cell_id", ids.astype(str))
        obs = obs.rename(columns={"x_centroid": "x_xenium_um", "y_centroid": "y_xenium_um"})
        ad.obs = obs
        ad.obs["sample_id"] = ad.obs["sample_id"].astype(str)
        ad.obs.index = ids.astype(str)
        tasks.append(dict(name=nm, polygon_wkt=g.wkt, res=res, margin_um=margin_um, adata=ad,
                          cells_he=gdf_he.loc[gdf_he.index.intersection(ids.astype(str))],
                          fixed=str(fixed), fixed_kind=fixed_kind, fixed_px=fixed_pixel_size_um,
                          moving=str(moving), moving_kind=moving_kind, moving_px=moving_pixel_size_um,
                          morphology_px_um=morphology_px_um, scale_factors=scale_factors,
                          out_path=path, slide=slide, transform_dir=transform_dir, level=level,
                          tmpdir=tmpdir))
    n_par = max(1, min(parallel or max(1, n_workers // 4), len(tasks) or 1))
    threads = max(1, n_workers // n_par)
    for tk in tasks:
        tk["threads"] = threads
    log.info("exporting %d samples, %d at a time x %d threads", len(tasks), n_par, threads)
    results = []
    if tasks:
        with ProcessPoolExecutor(n_par, mp_context=mp.get_context("spawn"), initializer=_init_worker,
                                 initargs=(threads,)) as ex:
            futs = {ex.submit(_export_one, tk): tk["name"] for tk in tasks}
            for fu in as_completed(futs):
                try:
                    r = fu.result()
                    log.info("sample %s: %d cells, %.0f s -> %s", r["name"], r["n_cells"], r["seconds"],
                             Path(r["out"]).name)
                except Exception as e:                          # one failed sample must not lose the rest
                    log.error("sample %s failed: %r", futs[fu], e)
                    r = dict(name=futs[fu], error=repr(e))
                results.append(r)
    index = out / f"{slide}__samples.csv"
    pd.DataFrame(results).to_csv(index, mode="a" if index.exists() and not overwrite else "w",
                                 header=not (index.exists() and not overwrite), index=False)
    return results


@deprecated("export-final (and slidereg.open_zarr_targz + spatialdata.read_zarr)")
def open_sample_targz(path, tmpdir=None, clean=False, workers=None):
    """Open a ``<slide>__<sample>.zarr.tar.gz`` as a ``spatialdata.SpatialData`` (the archive is extracted to
    ``$TMPDIR`` once and reused; ``clean=True`` removes the extracted copy afterwards, so only use that
    when the data are fully loaded)."""
    import spatialdata as sd

    from .archive import open_zarr_targz

    arc = open_zarr_targz(path, tmpdir=tmpdir, clean=clean, workers=workers)
    return sd.read_zarr(arc.path)
