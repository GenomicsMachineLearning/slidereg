"""Functions moved out of slidereg.apply (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
from slidereg.loaders import Image
from slidereg.parallel import resolve_workers
from slidereg.register import RegistrationResult


def transform_points(xy_um, res: RegistrationResult, to="um", px_um=None, workers=None,
                     chunk=1_000_000):
    """(N, 2) fixed-frame (x, y) um -> moving-image coordinates.

    to='um': um in the original moving image; to='px': pixels at ``px_um`` (default scale0).
    Large inputs are split into chunks of ``chunk`` points and run on ``workers`` threads
    (default: see ``slidereg.default_workers``).
    """
    xy = np.asarray(xy_um, dtype=np.float64).reshape(-1, 2)
    if to not in ("um", "px"):
        raise ValueError("to must be 'um' or 'px'")

    def one(block):
        if to == "um":
            x, y = res.to_moving_um(block[:, 0], block[:, 1])
        else:
            x, y = res.to_moving_px(block[:, 0], block[:, 1], px_um)
        return np.column_stack([x, y])

    n_workers = resolve_workers(workers)
    if n_workers == 1 or len(xy) <= chunk:
        return one(xy)
    out = np.empty_like(xy)
    spans = [(i, min(i + chunk, len(xy))) for i in range(0, len(xy), chunk)]

    def run(span):
        out[span[0]:span[1]] = one(xy[span[0]:span[1]])

    with ThreadPoolExecutor(n_workers) as ex:
        list(ex.map(run, spans))
    return out


def transform_polygons(gdf, res: RegistrationResult, to="px", px_um=None, workers=None,
                       add_centroid=True, cell_shifts=None):
    """Map a GeoDataFrame of fixed-frame um geometries to the moving image (any geometry type).

    Vectorised over every vertex (shapely 2). to='px' gives scale0 pixels (or ``px_um``). With
    ``add_centroid`` the columns ``x_<to>``, ``y_<to>`` hold each geometry's centroid in the new
    coordinates (e.g. ``x_px``, ``y_px``). Other columns (such as ``cell_id``) are kept.
    ``cell_shifts``: a DataFrame cell_id, dx_um, dy_um (``slidereg.nucleimatch.cell_shifts``): every cell is moved as
    T(p - s) with its own shift s (cells without a shift, or without a ``cell_id`` column, as T(p)).
    """
    import shapely

    out = gdf.copy()
    xy = shapely.get_coordinates(gdf.geometry.values)
    if cell_shifts is not None:
        cs = cell_shifts.dropna().drop_duplicates("cell_id").set_index("cell_id")
        counts = shapely.get_num_coordinates(gdf.geometry.values)
        per = np.repeat(np.arange(len(gdf)), counts)
        ids = gdf["cell_id"].values if "cell_id" in gdf else gdf.index.values
        sx = cs.dx_um.reindex(ids).fillna(0.0).to_numpy()[per]
        sy = cs.dy_um.reindex(ids).fillna(0.0).to_numpy()[per]
        xy = xy - np.column_stack([sx, sy])
    out["geometry"] = shapely.set_coordinates(gdf.geometry.values.copy(),
                                              transform_points(xy, res, to, px_um, workers))
    if add_centroid:
        c = shapely.get_coordinates(shapely.centroid(out.geometry.values))
        out[f"x_{to}"], out[f"y_{to}"] = c[:, 0], c[:, 1]
    return out


def _sample(win, sy, sx, order, r0, c0):
    """Sample window ``win`` (rows r0.., cols c0..) at continuous edge-based pixel coords."""
    if order == 0:                                      # preserve dtype/IDs exactly
        iy, ix = np.floor(sy).astype(np.int64) - r0, np.floor(sx).astype(np.int64) - c0
        ok = (iy >= 0) & (iy < win.shape[0]) & (ix >= 0) & (ix < win.shape[1])
        out = np.zeros(sy.shape, win.dtype)
        out[ok] = win[iy[ok], ix[ok]]
        return out
    return map_coordinates(win.astype(np.float32), [sy - .5 - r0, sx - .5 - c0], order=order,
                           mode="constant", cval=0.0)


def warp_image(image: Image, res: RegistrationResult, out_zarr, out_px_um=None, channels=None,
               order=1, tile=4096, workers=None, dtype=None, tmpdir=None):
    """Resample a moving ``Image`` onto the fixed frame, tile by tile, into a (C, Y, X) zarr.

    If ``out_zarr`` ends in ``.zarr.tar.gz`` the zarr is built in ``$TMPDIR`` (or ``tmpdir``),
    packed there, and only the archive is copied to its destination (see ``archive``); read it
    back with ``open_zarr_targz``.

    Output grid: the fixed extent at ``out_px_um`` (default: the image's own pixel size), origin at
    the fixed image's (0, 0). order=1 is bilinear (intensities), order=0 nearest (label masks,
    IDs preserved). ``channels``: names/indices to write (default all). RGB images keep R, G, B.
    """
    from .archive import build_zarr_targz, is_targz

    if is_targz(out_zarr):
        return build_zarr_targz(
            lambda z: _warp_image(image, res, z, out_px_um, channels, order, tile, workers, dtype),
            out_zarr, tmpdir, workers=workers)
    return _warp_image(image, res, out_zarr, out_px_um, channels, order, tile, workers, dtype)


def _warp_image(image, res, out_zarr, out_px_um, channels, order, tile, workers, dtype):
    import zarr

    from .channels import resolve_channel_index

    image.calibrate()                   # grid shift of a coarse pyramid level (no-op for level 0)
    names = image.channel_names
    if channels is None:
        chans = list(range(len(names)))
    else:
        chans = [resolve_channel_index(c, names) for c in channels]
    px = out_px_um or image.px_um
    ext_y, ext_x = res.fixed_extent_um
    ny, nx = int(np.ceil(ext_y / px)), int(np.ceil(ext_x / px))
    src_dtype = np.dtype(image.data.dtype) if hasattr(image.data, "dtype") else np.uint16
    dtype = np.dtype(dtype) if dtype is not None else src_dtype
    # chunks must divide the tile: threads write whole tiles, and two threads sharing a chunk
    # would overwrite each other's data (read-modify-write)
    chunk = min(1024, tile)
    if tile % chunk:
        raise ValueError("tile must be a multiple of 1024 (or smaller than 1024)")
    store = zarr.open(str(out_zarr), mode="w", shape=(len(chans), ny, nx),
                      chunks=(1, chunk, chunk), dtype=dtype)
    store.attrs.update(channel_names=[names[i] for i in chans], pixel_size_um=px,
                       frame="fixed_um", order=order,
                       note="(C, Y, X); origin at the fixed image's (0, 0) um")
    cy_n, cx_n = image.shape
    is_int = np.issubdtype(dtype, np.integer)

    def do_tile(job):
        y0, x0 = job
        y1, x1 = min(y0 + tile, ny), min(x0 + tile, nx)
        ys, xs = np.mgrid[y0:y1, x0:x1]
        sx, sy = res.to_moving_px((xs + .5) * px, (ys + .5) * px, image.px_um, image.shift_um)
        r0, r1 = int(np.floor(sy.min())) - 2, int(np.ceil(sy.max())) + 3
        c0, c1 = int(np.floor(sx.min())) - 2, int(np.ceil(sx.max())) + 3
        if r1 <= 0 or c1 <= 0 or r0 >= cy_n or c0 >= cx_n:
            return
        r0, c0, r1, c1 = max(r0, 0), max(c0, 0), min(r1, cy_n), min(c1, cx_n)
        del ys, xs
        for k, ci in enumerate(chans):
            win = np.asarray(image.data[ci, r0:r1, c0:c1])
            v = _sample(win, sy, sx, order, r0, c0)
            if is_int and order != 0:
                v = np.clip(np.rint(v), 0, np.iinfo(dtype).max)
            store[k, y0:y1, x0:x1] = v.astype(dtype)

    jobs = [(y, x) for y in range(0, ny, tile) for x in range(0, nx, tile)]
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for i, _ in enumerate(ex.map(do_tile, jobs)):
            log.info("tile %d/%d", i + 1, len(jobs))
    return store


def warp_labels(labels: Image, res: RegistrationResult, out_zarr, **kw):
    """``warp_image`` with nearest-neighbour sampling and the label dtype preserved."""
    return warp_image(labels, res, out_zarr, order=0, **kw)
