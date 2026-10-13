"""Functions moved out of slidereg.codexmasks (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import json
import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from slidereg.parallel import resolve_workers


# ------------------------------------------------------------------------------------------------------ aggregation
def _agg(lab, data, n_cells, r0, c0):
    """Per-label pixel count, channel sums and coordinate sums of a label tile. Returns (rows, cnt, sums, sx, sy)."""
    flat = lab.ravel()
    m = flat > 0
    if not m.any():
        return None
    lk = flat[m]
    cnt = np.bincount(lk, minlength=n_cells + 1)
    rows = np.nonzero(cnt)[0]
    sums = np.stack([np.bincount(lk, weights=data[j].ravel()[m], minlength=n_cells + 1)[rows] for j in range(data.shape[0])], axis=1)
    yy, xx = np.divmod(np.nonzero(m)[0], lab.shape[1])
    sx = np.bincount(lk, weights=xx + c0 + .5, minlength=n_cells + 1)[rows]
    sy = np.bincount(lk, weights=yy + r0 + .5, minlength=n_cells + 1)[rows]
    return rows, cnt[rows], sums, sx, sy


def aggregate_masks(res, canonical_dir, image, cells_table, out_prefix=None, channels=None, tile_px=4096, workers=None,
                    write_masks=False, max_tiles=None, step_px=16):
    """Warp the canonical label masks to the CODEX grid with ``res`` (inverse mapping, nearest neighbour) and aggregate.

    Returns (table, stats). ``cells_table``: the cells.parquet frame (cell_id, cell_area, nucleus_area, ...) in label order.
    ``write_masks``: ``<prefix>_{cell,nucleus,cytoplasm}_labels.zarr`` in CODEX pixels."""
    import pandas as pd
    import zarr
    from scipy.ndimage import map_coordinates

    cdir = Path(canonical_dir)
    zc = zarr.open(str(cdir / "canonical_cell_labels.zarr"), mode="r")
    zn = zarr.open(str(cdir / "canonical_nucleus_labels.zarr"), mode="r")
    mpx = float(zc.attrs.get("pixel_size_um", XENIUM_MASK_PX_UM))
    names = list(image.channel_names)
    chans = list(range(len(names))) if channels is None else [names.index(c) if isinstance(c, str) else c for c in channels]
    cnames = [names[i] for i in chans]
    px = image.px_um
    ny, nx = image.shape
    n = len(cells_table)
    t0 = time.time()
    xmap, ymap, inv = inverse_map(res, (ny, nx), px, step_px)
    inv["interpolated"] = interpolated_inverse_error(res, xmap, ymap, (ny, nx), px, step_px)
    inv["time_s"] = time.time() - t0
    out_z = {}
    if write_masks and out_prefix:
        for k in ("cell", "nucleus", "cytoplasm"):
            out_z[k] = _open_out(str(out_prefix) + "_%s_labels.zarr" % k, (ny, nx), (1024, 1024))
            out_z[k].attrs.update(pixel_size_um=px, note="uint32 in CODEX pixels; value = row index + 1 of the cells table; 0 = background")
    kinds = ("cell", "nucleus", "cytoplasm")
    S = {k: np.zeros((n, len(chans))) for k in kinds}
    N = {k: np.zeros(n) for k in kinds}
    CX = {k: np.zeros(n) for k in kinds}
    CY = {k: np.zeros(n) for k in kinds}
    extra = dict(nucleus_px_outside_own_cell=0, nucleus_px=0, cell_px=0, pixels_off_xenium_grid=0)
    jobs = [(r, c) for r in range(0, ny, tile_px) for c in range(0, nx, tile_px)]
    if max_tiles:
        jobs = jobs[len(jobs) // 2: len(jobs) // 2 + max_tiles]

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile_px, ny), min(c0 + tile_px, nx)
        rr = (np.arange(r0, r1) / step_px)[:, None] * np.ones((1, c1 - c0))
        cc = np.ones((r1 - r0, 1)) * (np.arange(c0, c1) / step_px)[None, :]
        X = map_coordinates(xmap, [rr, cc], order=1, mode="nearest")
        Y = map_coordinates(ymap, [rr, cc], order=1, mode="nearest")
        xi, yi = np.floor(X / mpx).astype(np.int64), np.floor(Y / mpx).astype(np.int64)
        ok = (xi >= 0) & (yi >= 0) & (xi < zc.shape[1]) & (yi < zc.shape[0])
        if not ok.any():
            return None
        y0, y1, x0, x1 = yi[ok].min(), yi[ok].max() + 1, xi[ok].min(), xi[ok].max() + 1
        wc = np.asarray(zc[y0:y1, x0:x1])
        wn = np.asarray(zn[y0:y1, x0:x1])
        yy, xx = np.clip(yi - y0, 0, y1 - y0 - 1), np.clip(xi - x0, 0, x1 - x0 - 1)
        cell = np.where(ok, wc[yy, xx], 0).astype(np.uint32)       # nearest neighbour: one id per pixel
        nuc = np.where(ok, wn[yy, xx], 0).astype(np.uint32)
        cyto = np.where((cell > 0) & (nuc != cell), cell, 0).astype(np.uint32)
        del wc, wn
        data = np.stack([np.asarray(image.data[ci, r0:r1, c0:c1]) for ci in chans]).astype(np.float32)
        for k, v in (("cell", cell), ("nucleus", nuc), ("cytoplasm", cyto)):
            if k in out_z:
                out_z[k][r0:r1, c0:c1] = v
        res_t = {k: _agg(v, data, n, r0, c0) for k, v in (("cell", cell), ("nucleus", nuc), ("cytoplasm", cyto))}
        res_t["extra"] = dict(nucleus_px_outside_own_cell=int(((nuc > 0) & (nuc != cell)).sum()), nucleus_px=int((nuc > 0).sum()),
                              cell_px=int((cell > 0).sum()), pixels_off_xenium_grid=int((~ok).sum()))
        return res_t

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for kj, rt in enumerate(ex.map(do, jobs)):
            if rt is None:
                continue
            for k, v in rt.pop("extra").items():
                extra[k] += v
            for k, v in rt.items():
                if v is None:
                    continue
                rows, cnt, sums, sx, sy = v
                g = rows - 1
                np.add.at(N[k], g, cnt)
                np.add.at(S[k], g, sums)
                np.add.at(CX[k], g, sx)
                np.add.at(CY[k], g, sy)
            if (kj + 1) % 10 == 0:
                log.info("mask aggregation tile %d/%d", kj + 1, len(jobs))
    tab = pd.DataFrame(dict(cell_id=cells_table.cell_id.values))
    for k, tag in (("nucleus", "nuc"), ("cell", "cell"), ("cytoplasm", "cyto")):
        tab["%s_n_px" % tag] = N[k]
        tab["%s_area_um2" % tag] = N[k] * px ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            tab["%s_x_px" % tag] = CX[k] / N[k]
            tab["%s_y_px" % tag] = CY[k] / N[k]
            for j, nm in enumerate(cnames):
                tab["%s_%s" % (tag, nm)] = S[k][:, j] / N[k]
    if "cell_area" in cells_table:
        tab["xenium_cell_area_um2"] = cells_table.cell_area.values
        tab["xenium_nucleus_area_um2"] = cells_table.nucleus_area.values
    stats = dict(n_cells=int(n), cells_without_cell_pixels=int((N["cell"] == 0).sum()),
                 cells_without_nucleus_pixels=int((N["nucleus"] == 0).sum()), inverse_map=inv, **extra)
    if out_prefix:
        tab.to_parquet(str(out_prefix) + "_aggregates.parquet")
    return tab, stats
