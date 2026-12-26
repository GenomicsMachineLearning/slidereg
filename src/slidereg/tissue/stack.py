"""One morphology TIFF read plane by plane, whatever its axes: channels are kept apart, z planes are projected.

Unlike ``io.images`` this never follows the OME-XML to companion files, so a single file copied from a Xenium run is enough.
"""
from __future__ import annotations

import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..io.tiff import level_factor, open_level, tagged_pixel_size_um

NOMINAL_PX_UM = 0.2125      # only sets the detection scales when the TIFF has no pixel size


class Stack:
    """Pages of one TIFF, grouped by channel (z planes of a channel are projected), at every pyramid level."""

    def __init__(self, path, workers):
        import tifffile

        self.workers = workers
        self.tf = tifffile.TiffFile(path, is_ome=False)      # is_ome=False: never follow the OME-XML to other files
        s = self.tf.series[0]
        if s.axes[-2:] != "YX":
            raise ValueError(f"{path}: expected a grey-scale morphology image, got axes {s.axes!r} (shape {s.shape})")
        shapes = [tuple(lv.shape[-2:]) for lv in s.levels]
        self.shape0 = shapes[0]
        self.factors = [level_factor(shapes[0], sh, path, i) for i, sh in enumerate(shapes)]
        self.levels = [open_level(s, i) for i in range(len(shapes))]
        self.lead = s.shape[:-2]
        n = int(np.prod(self.lead, dtype=int))
        page = self.tf.pages[0]
        xml = page.description if "<OME" in (page.description or "")[:2000] else ""
        self.px_um = _ome_pixel_size_um(xml) or tagged_pixel_size_um(page)
        self.channels = _channel_groups(xml, s.axes[:-2], self.lead, n)

    def level_for(self, px0, target):
        """(level, block-mean factor) giving a pixel at or below ``target`` um."""
        i = max(j for j, f in enumerate(self.factors) if j == 0 or f * px0 <= target)
        return i, max(1, int(target / (self.factors[i] * px0)))

    def read(self, group, level, k=1, box=None):
        """z maximum projection of one channel (float32), block-averaged by k; ``box`` = r0, r1, c0, c1 in output px."""
        z = self.levels[level]
        H, W = z.shape[-2:]
        h, w = -(-H // k), -(-W // k)
        r0, r1, c0, c1 = box or (0, h, 0, w)
        out = np.zeros((r1 - r0, c1 - c0), np.float32)
        step = max(1, 1024 // k)

        def strip(r):
            a = None
            rows, cols = slice(r * k, min(min(r + step, r1) * k, H)), slice(c0 * k, min(c1 * k, W))
            for p in group:
                idx = np.unravel_index(p, self.lead) if self.lead else ()
                b = np.asarray(z[(*map(int, idx), rows, cols)])
                a = b if a is None else np.maximum(a, b)
            if k > 1:
                a = np.pad(a, [(0, -n % k) for n in a.shape], mode="edge").astype(np.float32)
                a = a.reshape(a.shape[0] // k, k, a.shape[1] // k, k).mean((1, 3))
            out[r - r0:r - r0 + a.shape[0]] = a

        with ThreadPoolExecutor(self.workers) as ex:
            list(ex.map(strip, range(r0, r1, step)))
        return out


def _ome_pixel_size_um(xml):
    m = re.search(r'PhysicalSizeX="([^"]+)"', xml)
    if not m:
        return None
    unit = re.search(r'PhysicalSizeXUnit="([^"]+)"', xml)
    scale = {"nm": 1e-3, "mm": 1e3, "cm": 1e4}.get(unit.group(1) if unit else "um", 1.0)
    return float(m.group(1)) * scale or None


def _channel_groups(xml, axes, lead, n):
    """Lists of page numbers, one per channel. Pages that are not channels (z) belong to one group."""
    idx = np.arange(n)
    if "C" in axes:
        return [list(idx[np.unravel_index(idx, lead)[axes.index("C")] == c]) for c in range(lead[axes.index("C")])]
    size = {d: int(v) for d, v in re.findall(r'\bSize([CZ])="(\d+)"', xml)}
    nc, nz = size.get("C", 1), size.get("Z", 1)
    if nc > 1 and n == nc * nz:
        order = re.search(r'DimensionOrder="(\w+)"', xml)
        z_first = order is None or order.group(1).index("Z") < order.group(1).index("C")
        return [list(idx[(idx // nz if z_first else idx % nc) == c]) for c in range(nc)]
    return [list(idx)]
