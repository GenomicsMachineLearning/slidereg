"""Xenium masks and images on the target's pixel grid.

Everything is looked up backwards: the position of every target pixel in the Xenium run is computed first; masks are then
read with nearest neighbour (a label is never interpolated) and intensities bilinearly (``io.grid``).

* ``warp_stage2``: the canonical Xenium masks and the Xenium DAPI on the target grid (written to disk);
* ``write_image``: any image as a zarr, such as a view on that grid (``io.grid.image_on_grid``).
"""
from __future__ import annotations

import logging
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ..core.channels import resolve_channel_index
from ..core.compose import interpolated_inverse_error, inverse_map
from ..core.labels import LabelStats, create_zarr, tiles
from ..core.parallel import resolve_workers
from ..core.record import write_arrays
from ..io.grid import sample_image

log = logging.getLogger("slidereg")


def write_image(image, path, tile=4096, workers=None, **attrs):
    """All of ``image`` as a (C, Y, X) zarr, tile by tile. The store appears under its name when it is complete."""
    import zarr

    path, part = Path(path), Path(f"{path}.part")
    shutil.rmtree(part, ignore_errors=True)
    z = zarr.open(str(part), mode="w", shape=image.data.shape, chunks=(1, 1024, 1024), dtype=image.data.dtype)
    z.attrs.update(dict(attrs, channels=list(image.channel_names), pixel_size_um=image.px_um))
    jobs = tiles(image.shape, tile)

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile, image.shape[0]), min(c0 + tile, image.shape[1])
        z[:, r0:r1, c0:c1] = np.asarray(image.data[:, r0:r1, c0:c1])

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, _ in enumerate(ex.map(do, jobs)):
            if (k + 1) % 20 == 0:
                log.info("%s tile %d/%d", path.stem, k + 1, len(jobs))
    shutil.rmtree(path, ignore_errors=True)                                     # one with other channels
    os.replace(part, path)
    return path


def grid_factor(source, px_um):
    """How many target pixels wide a pixel of a moved image is written: 1, or more when the image is coarser than the target, so
    that a CODEX image on an H&E grid does not grow to many times its size without any new information. Never coarser than the
    image itself."""
    return max(1, int(source.full().px_um / px_um + .1))


def coarser(shape, factor):
    """Shape of the grid with pixels ``factor`` times as large that covers ``shape``."""
    return tuple(-(-n // factor) for n in shape)


# --------------------------------------------------------------------------------------------------- Xenium masks and DAPI
def load_inverse_map(path):
    """Function (x, y) target um -> (x, y) Xenium um from the inverse map that ``warp_stage2`` stored."""
    from scipy.ndimage import map_coordinates

    z = np.load(path)
    xmap, ymap, step, px = z["xmap"], z["ymap"], int(z["step_px"]), float(z["px_um"])

    def to_xenium(x, y):
        at = [(y / px - .5) / step, (x / px - .5) / step]
        return map_coordinates(xmap, at, order=1, mode="nearest"), map_coordinates(ymap, at, order=1, mode="nearest")

    return to_xenium


def warp_stage2(res, canonical_dir, xen_img, shape, px_um, work, n_cells, workers=None, tile=4096, step_px=16):
    """Stage-2 cell / nucleus labels (nearest neighbour from the canonical Xenium masks) and the Xenium DAPI (bilinear,
    uint16) on the target grid: ``work/stage2_{cell,nucleus}.zarr``, ``work/xenium_dapi_stage2.zarr``, the inverse map
    (``work/inverse_map.npz``). Returns (LabelStats cell, LabelStats nucleus, inverse-map info)."""
    import zarr
    from scipy.ndimage import map_coordinates

    xmap, ymap, inv = inverse_map(res, shape, px_um, step_px)
    inv["interpolated"] = interpolated_inverse_error(res, xmap, ymap, shape, px_um, step_px)
    write_arrays(work / "inverse_map.npz", xmap=xmap, ymap=ymap, step_px=step_px, px_um=px_um)
    zc = zarr.open(str(Path(canonical_dir) / "canonical_cell_labels.zarr"), mode="r")
    zn = zarr.open(str(Path(canonical_dir) / "canonical_nucleus_labels.zarr"), mode="r")
    mpx = float(zc.attrs["pixel_size_um"])
    dci = resolve_channel_index("DAPI", xen_img.channel_names) if "DAPI" in xen_img.channel_names else 0
    note = "uint32 on the target pixel grid; value = Xenium label_id (row + 1 of cells.parquet); 0 = background"
    oc = create_zarr(work / "stage2_cell.zarr", shape, pixel_size_um=px_um, note=note)
    on = create_zarr(work / "stage2_nucleus.zarr", shape, pixel_size_um=px_um, note=note)
    od = create_zarr(work / "xenium_dapi_stage2.zarr", shape, np.uint16, pixel_size_um=px_um,
                     note="Xenium DAPI (morphology_focus level 0) through the stage-2 transform, bilinear")

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile, shape[0]), min(c0 + tile, shape[1])
        rr, cc = np.meshgrid(np.arange(r0, r1) / step_px, np.arange(c0, c1) / step_px, indexing="ij")
        X = map_coordinates(xmap, [rr, cc], order=1, mode="nearest")
        Y = map_coordinates(ymap, [rr, cc], order=1, mode="nearest")
        del rr, cc
        xi, yi = np.floor(X / mpx).astype(np.int64), np.floor(Y / mpx).astype(np.int64)
        ok = (xi >= 0) & (yi >= 0) & (xi < zc.shape[1]) & (yi < zc.shape[0])
        if not ok.any():
            return None, None
        a0, a1, b0, b1 = yi[ok].min(), yi[ok].max() + 1, xi[ok].min(), xi[ok].max() + 1
        yy, xx = np.clip(yi - a0, 0, a1 - a0 - 1), np.clip(xi - b0, 0, b1 - b0 - 1)
        cell = np.where(ok, np.asarray(zc[a0:a1, b0:b1])[yy, xx], 0).astype(np.uint32)
        nuc = np.where(ok, np.asarray(zn[a0:a1, b0:b1])[yy, xx], 0).astype(np.uint32)
        oc[r0:r1, c0:c1], on[r0:r1, c0:c1] = cell, nuc
        od[r0:r1, c0:c1] = sample_image(xen_img, [dci], X, Y, dtype=np.uint16)[0][0]
        return LabelStats.tile(cell, r0, c0), LabelStats.tile(nuc, r0, c0)

    sc, sn = LabelStats(n_cells), LabelStats(n_cells)
    jobs = tiles(shape, tile)
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, (a, b) in enumerate(ex.map(do, jobs)):
            sc.add(a)
            sn.add(b)
            if (k + 1) % 20 == 0:
                log.info("stage-2 warp tile %d/%d", k + 1, len(jobs))
    return sc, sn, inv

