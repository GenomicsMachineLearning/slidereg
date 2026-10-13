"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use the default registration (cell-structure images gave no useful gain).

Cell-structure images for registration: keep the signal only where the Xenium cells are.

Registering the raw H&E to the raw DAPI lets everything between the cells (collagen autofluorescence, debris, empty
glass, fibres) take part in the fit, although it carries no nuclear information that both images share. This module
turns the Xenium cell (or nucleus) polygons into a binary **cell mask**, dilated slightly so the cell and nuclear
morphology around the segmentation boundary is kept, and

    DAPI-cell image     = DAPI                      x cell mask
    H&E-nuclear image   = hematoxylin channel       x the same cell mask   (optional)

``register-samples --cell-mask`` registers these two images instead of the raw ones; the QC still measures on the raw
images, so it is independent of the choice.

The mask of a whole slide is rasterised once (``build_cell_mask``: PIL polygon drawing at 0.85 um per pixel, about a
minute for 500 000 cells) into a ``.npy`` file that workers read through a memory map; ``CellMask.crop`` resamples a
window of it onto any pixel grid with a soft edge.
"""
from __future__ import annotations

from ._deprecated import deprecated

import logging
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")

PX_UM = 0.85


@deprecated("the default registration (cell-structure images gave no useful gain)")
def build_cell_mask(xenium_dir, extent_um, out_path, boundaries="cell", dilate_um=2.0, px_um=PX_UM):
    """Rasterise the Xenium ``boundaries`` ("cell" or "nucleus") polygons into a uint8 mask (1 inside a polygon or
    within ``dilate_um`` of its outline) over ``extent_um`` = (Y, X) um; writes ``out_path`` (.npy) and returns a
    ``CellMask``."""
    import pyarrow.parquet as pq
    from PIL import Image, ImageDraw

    name = {"cell": "cell_boundaries", "nucleus": "nucleus_boundaries"}[boundaries]
    t = pq.read_table(Path(xenium_dir) / f"{name}.parquet", columns=["cell_id", "vertex_x", "vertex_y"])
    codes = t.column("cell_id").to_pandas().factorize()[0]
    vx, vy = t.column("vertex_x").to_numpy() / px_um, t.column("vertex_y").to_numpy() / px_um
    if np.any(np.diff(codes) < 0):                       # the vertices of a cell must be contiguous
        order = np.argsort(codes, kind="stable")
        codes, vx, vy = codes[order], vx[order], vy[order]
    ny, nx = int(np.ceil(extent_um[0] / px_um)), int(np.ceil(extent_um[1] / px_um))
    img = Image.new("L", (nx, ny), 0)
    draw = ImageDraw.Draw(img)
    cuts = np.flatnonzero(np.diff(codes)) + 1
    starts = np.r_[0, cuts]
    ends = np.r_[cuts, len(codes)]
    width = max(int(round(2 * dilate_um / px_um)) + 1, 1) if dilate_um > 0 else 0
    for s, e in zip(starts, ends):
        if e - s < 3:
            continue
        pts = list(zip(vx[s:e].tolist(), vy[s:e].tolist()))
        draw.polygon(pts, fill=1)
        if width > 1:                                    # a thick outline = a dilation of the polygon
            draw.line(pts + [pts[0]], fill=1, width=width, joint="curve")
    arr = np.asarray(img, dtype=np.uint8)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.save(out_path, arr)
    log.info("cell mask (%s, dilated %.1f um): %d polygons, %.1f%% of the slide", boundaries, dilate_um,
             len(starts), 100 * arr.mean())
    return CellMask(out_path, px_um, dict(boundaries=boundaries, dilate_um=dilate_um,
                                          coverage=float(arr.mean())))


class CellMask:
    """A rasterised cell mask on a regular grid (``px_um``; pixel (i, j) covers [j, j+1) x [i, i+1) px)."""

    def __init__(self, path, px_um=PX_UM, info=None):
        self.path, self.px_um, self.info = str(path), px_um, info or {}
        self._arr = None

    def array(self):
        if self._arr is None:
            self._arr = np.load(self.path, mmap_mode="r")
        return self._arr

    def __getstate__(self):                              # workers re-open the memory map
        d = dict(self.__dict__)
        d["_arr"] = None
        return d

    def crop(self, x0_um, y0_um, px_um, ny, nx, soft_um=1.0):
        """The mask on a grid of ``ny`` x ``nx`` pixels of ``px_um`` whose top-left corner is (x0_um, y0_um):
        float32 in [0, 1], bilinearly resampled and smoothed over ``soft_um`` (a soft edge)."""
        from scipy.ndimage import affine_transform, gaussian_filter

        a = self.array()
        g, f = self.px_um, px_um / self.px_um
        r0 = max(int(np.floor(y0_um / g)) - 2, 0)
        r1 = min(int(np.ceil((y0_um + ny * px_um) / g)) + 3, a.shape[0])
        c0 = max(int(np.floor(x0_um / g)) - 2, 0)
        c1 = min(int(np.ceil((x0_um + nx * px_um) / g)) + 3, a.shape[1])
        if r1 <= r0 or c1 <= c0:
            return np.zeros((ny, nx), np.float32)
        win = np.asarray(a[r0:r1, c0:c1], dtype=np.float32)
        off = [(y0_um + px_um / 2) / g - 0.5 - r0, (x0_um + px_um / 2) / g - 0.5 - c0]
        out = affine_transform(win, [f, f], offset=off, output_shape=(ny, nx), order=1, mode="constant", cval=0.0)
        if soft_um > 0:
            out = gaussian_filter(out, soft_um / px_um)
        return out.astype(np.float32)
