"""Mask-first CODEX aggregation (the default of ``codexreg``).

1. ``build_canonical_masks``: the canonical Xenium segmentation as two integer label images in the Xenium frame
   (0.2125 um/px, origin at the Xenium origin), both labelled with the cell's ROW + 1 in ``cells.parquet`` (so the cell ids
   are preserved exactly: label k <-> ``cell_id[k - 1]``). If the run has native masks (``cells.zarr.zip``: masks/1 = cells,
   masks/0 = nuclei, whose labels are a different numbering) they are used as they are, the nucleus labels are mapped to the
   cell labels ONCE here (majority overlap in the cell mask). Without native masks the polygons are rasterised ONCE in Xenium
   coordinates (the smaller polygon wins a contested pixel; counted).
2. ``inverse_map``: for every node of a coarse grid on the CODEX image, the Xenium position p with T(p) = q (T = base +
   residual field), by fixed-point iteration; bilinearly interpolated to every CODEX pixel.
3. ``aggregate_masks``: every CODEX pixel looks up the canonical label under its inverse-mapped Xenium position (nearest
   neighbour: no label is interpolated, a pixel has at most one id per mask). Cytoplasm = pixels of the warped cell mask whose
   warped nucleus label is not that cell. Intensities are averaged per cell over nucleus / cell / cytoplasm.

Polygons are not used on this path.
"""
from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")

XENIUM_MASK_PX_UM = 0.2125


# -------------------------------------------------------------------------------------------------- canonical masks
def open_native_masks(xenium_dir):
    """Native Xenium label masks (cells.zarr.zip) or None. Returns dict(cell=array, nucleus=array, px_um, store)."""
    import zarr

    zp = Path(xenium_dir) / "cells.zarr.zip"
    if not zp.exists():
        return None
    try:
        store = zarr.storage.ZipStore(str(zp), mode="r")
        g = zarr.open_group(store, mode="r")
        m = g["masks"]
        px = 1.0 / float(np.asarray(m["homogeneous_transform"])[0, 0]) if "homogeneous_transform" in m else XENIUM_MASK_PX_UM
        return dict(cell=m["1"], nucleus=m["0"], px_um=px, store=store)
    except Exception as e:                                  # not a Xenium v2+ masks layout
        log.warning("no native Xenium masks in %s (%s)", zp, e)
        return None


def _open_out(path, shape, chunks=(2048, 2048)):
    import zarr

    return zarr.open(str(path), mode="w", shape=shape, chunks=chunks, dtype=np.uint32)


def _validate_native(cell_mask, cells, px, n=200, seed=0, tol_um=1.0):
    """The cell label of the native mask must be the row + 1 of cells.parquet (centroid test on random cells)."""
    rng = np.random.default_rng(seed)
    rows = rng.choice(len(cells), n, replace=False)
    bad = 0
    for k in rows:
        x, y = cells.x_centroid.values[k], cells.y_centroid.values[k]
        r, c = int(y / px), int(x / px)
        h = int(30 / px)
        win = np.asarray(cell_mask[max(r - h, 0):r + h, max(c - h, 0):c + h])
        yy, xx = np.nonzero(win == k + 1)
        if len(yy) == 0:
            bad += 1
            continue
        cx, cy = (xx.mean() + max(c - h, 0) + .5) * px, (yy.mean() + max(r - h, 0) + .5) * px
        bad += int(np.hypot(cx - x, cy - y) > tol_um)
    if bad > 0.02 * n:
        raise RuntimeError("native cell-mask labels are not the row index + 1 of cells.parquet (%d of %d centroids off)" % (bad, n))
    return bad


def build_canonical_masks(xenium_dir, out_dir, tile=4096, workers=None, force_rasterise=False):
    """Write ``out_dir/canonical_{cell,nucleus}_labels.zarr`` (uint32, Xenium frame, label = cell row + 1) and
    ``canonical.json``. Native masks are used when present, else the polygons are rasterised once."""
    import pandas as pd

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cells = pd.read_parquet(Path(xenium_dir) / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"])
    nat = None if force_rasterise else open_native_masks(xenium_dir)
    t0 = time.time()
    if nat is not None:
        rep = _canonical_from_native(nat, cells, out, tile)
        rep["source"] = "native cells.zarr.zip masks"
    else:
        rep = _canonical_from_polygons(xenium_dir, cells, out, tile, workers)
        rep["source"] = "polygons rasterised once in the Xenium frame"
    rep["time_s"] = time.time() - t0
    (out / "canonical.json").write_text(json.dumps(rep, indent=1, default=float))
    return rep


def _canonical_from_native(nat, cells, out, tile):
    import pandas as pd

    cm, nm, px = nat["cell"], nat["nucleus"], nat["px_um"]
    ny, nx = cm.shape
    bad = _validate_native(cm, cells, px)
    zc = _open_out(out / "canonical_cell_labels.zarr", (ny, nx))
    zn_raw = _open_out(out / "_nucleus_native.zarr", (ny, nx))
    zn = _open_out(out / "canonical_nucleus_labels.zarr", (ny, nx))
    for z in (zc, zn):
        z.attrs.update(pixel_size_um=px, note="uint32, Xenium frame; label = row index + 1 of cells.parquet; 0 = background")
    pairs = []
    n_cells = len(cells)
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
            c = np.asarray(cm[r0:r1, c0:c1])
            n = np.asarray(nm[r0:r1, c0:c1])
            zc[r0:r1, c0:c1] = c
            zn_raw[r0:r1, c0:c1] = n
            m = n > 0
            if m.any():
                k = (n[m].astype(np.uint64) << np.uint64(32)) | c[m].astype(np.uint64)
                u, cnt = np.unique(k, return_counts=True)
                pairs.append((u, cnt))
        log.info("canonical masks, row %d/%d", r0, ny)
    u = np.concatenate([p[0] for p in pairs])
    cnt = np.concatenate([p[1] for p in pairs])
    df = pd.DataFrame(dict(nuc=(u >> np.uint64(32)).astype(np.int64), cell=(u & np.uint64(0xFFFFFFFF)).astype(np.int64), n=cnt))
    df = df.groupby(["nuc", "cell"], as_index=False).n.sum()
    tot = df.groupby("nuc").n.sum()
    best = df[df.cell > 0].sort_values("n", ascending=False).drop_duplicates("nuc").set_index("nuc")
    lut = np.zeros(int(df.nuc.max()) + 1, np.uint32)
    lut[best.index.values] = best.cell.values.astype(np.uint32)
    inside = best.n.reindex(tot.index).fillna(0) / tot
    n_nuc = int(len(tot))
    dup = int(best.cell.duplicated().sum())
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
            zn[r0:r1, c0:c1] = lut[np.asarray(zn_raw[r0:r1, c0:c1])]
    import shutil

    shutil.rmtree(out / "_nucleus_native.zarr", ignore_errors=True)
    return dict(shape=[ny, nx], pixel_size_um=px, n_cells=int(n_cells), n_native_nuclei=n_nuc,
                nuclei_mapped_to_a_cell=int(len(best)), nuclei_without_cell=int(n_nuc - len(best)),
                cells_with_two_or_more_nuclei=dup, nuclei_median_fraction_inside_mapped_cell=float(inside.median()),
                label_check_centroids_off=int(bad))


def _canonical_from_polygons(xenium_dir, cells, out, tile, workers):
    import shapely
    from skimage.draw import polygon as draw_polygon

    from .apply import load_xenium_polygons

    px = XENIUM_MASK_PX_UM
    index = {c: i for i, c in enumerate(cells.cell_id.values)}
    info = {}
    ext_x = float(cells.x_centroid.max()) + 200.0
    ext_y = float(cells.y_centroid.max()) + 200.0
    ny, nx = int(np.ceil(ext_y / px)), int(np.ceil(ext_x / px))
    info.update(shape=[ny, nx], pixel_size_um=px, n_cells=int(len(cells)), conflict_pixels={})
    for kind, name in (("cell", "canonical_cell_labels"), ("nucleus", "canonical_nucleus_labels")):
        gdf = load_xenium_polygons(xenium_dir, kind)
        g = gdf.geometry.values
        cnt = shapely.get_num_coordinates(g)
        xy = shapely.get_coordinates(g) / px
        off = np.concatenate([[0], np.cumsum(cnt)])
        rows = np.array([index[c] for c in gdf.cell_id.values])
        bb = shapely.bounds(g) / px
        area = shapely.area(g)
        z = _open_out(out / (name + ".zarr"), (ny, nx))
        z.attrs.update(pixel_size_um=px, note="uint32, Xenium frame; label = row index + 1 of cells.parquet; 0 = background")
        order_all = np.argsort(-area, kind="stable")
        conflicts = 0
        for r0 in range(0, ny, tile):
            for c0 in range(0, nx, tile):
                r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
                hit = np.nonzero((bb[:, 2] >= c0) & (bb[:, 0] <= c1) & (bb[:, 3] >= r0) & (bb[:, 1] <= r1))[0]
                if len(hit) == 0:
                    continue
                lab = np.zeros((r1 - r0, c1 - c0), np.uint32)
                for k in hit[np.argsort(-area[hit], kind="stable")]:
                    pts = xy[off[k]:off[k + 1]]
                    rr, cc = draw_polygon(pts[:, 1] - r0 - .5, pts[:, 0] - c0 - .5, lab.shape)
                    if len(rr):
                        conflicts += int((lab[rr, cc] > 0).sum())
                        lab[rr, cc] = rows[k] + 1
                z[r0:r1, c0:c1] = lab
        info["conflict_pixels"][kind] = conflicts
    return info


# ------------------------------------------------------------------------------------------------------ inverse map
def inverse_map(res, shape_yx, px_um, step_px=16, iters=12, tol_um=1e-3):
    """Coarse inverse of the registration: Xenium (fixed) um position p with T(p) = q for the CODEX pixel centres on a grid
    of ``step_px``. Returns (xmap, ymap, info); node (i, j) is CODEX pixel (i * step_px, j * step_px)."""
    ny, nx = shape_yx
    ii, jj = np.arange(0, ny + step_px, step_px), np.arange(0, nx + step_px, step_px)
    J, I = np.meshgrid(jj, ii)
    q = np.column_stack([(J.ravel() + .5) * px_um, (I.ravel() + .5) * px_um])
    ey, ex = res.fixed_extent_um
    gx, gy = np.meshgrid(np.linspace(0, ex, 60), np.linspace(0, ey, 30))
    P = np.column_stack([gx.ravel(), gy.ravel()])
    Tm = np.column_stack(res.to_moving_um(P[:, 0], P[:, 1]))
    M = np.column_stack([P, np.ones(len(P))])
    coef, *_ = np.linalg.lstsq(M, Tm, rcond=None)
    A, b = coef[:2].T, coef[2]
    Ainv = np.linalg.inv(A)
    p = (q - b) @ Ainv.T
    for it in range(iters):
        r = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1])) - q
        p = p - r @ Ainv.T
        err = np.abs(r).max()
        if err < tol_um:
            break
    r = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1])) - q
    info = dict(iterations=it + 1, max_node_residual_um=float(np.abs(r).max()), step_px=step_px)
    return p[:, 0].reshape(J.shape), p[:, 1].reshape(J.shape), info


def interpolated_inverse_error(res, xmap, ymap, shape_yx, px_um, step_px, n=20000, seed=0):
    """Forward-check the bilinearly interpolated inverse at random CODEX pixels: |T(p(q)) - q| in um."""
    from scipy.ndimage import map_coordinates

    rng = np.random.default_rng(seed)
    r = rng.uniform(0, shape_yx[0], n)
    c = rng.uniform(0, shape_yx[1], n)
    co = [r / step_px, c / step_px]
    p = np.column_stack([map_coordinates(xmap, co, order=1, mode="nearest"), map_coordinates(ymap, co, order=1, mode="nearest")])
    t = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1]))
    e = np.hypot(t[:, 0] - (c + .5) * px_um, t[:, 1] - (r + .5) * px_um)
    return dict(median_um=float(np.median(e)), p99_um=float(np.percentile(e, 99)), max_um=float(e.max()))


