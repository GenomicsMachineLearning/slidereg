"""An image seen on the pixel grid of another one, computed window by window when it is read (nothing is stored)."""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from ..core.channels import resolve_channel_index
from .images import Image


def sample_image(image, channels, x_um, y_um, fill=0, dtype=None):
    """The channels (indices) of ``image`` at the um positions ``x_um``, ``y_um`` (2D arrays), bilinear. Returns the values,
    (C, rows, cols) in the image's own dtype and ``fill`` outside the image, and which positions lie inside the image."""
    from scipy.ndimage import map_coordinates

    dtype, (H, W) = np.dtype(dtype or image.data.dtype), image.shape
    u, v = (x_um - image.shift_um[0]) / image.px_um, (y_um - image.shift_um[1]) / image.px_um
    inside = (u >= 0) & (v >= 0) & (u <= W) & (v <= H)
    out = np.full((len(channels),) + u.shape, fill, dtype)
    if not inside.any():
        return out, inside
    u, v = np.clip(u - .5, 0, W - 1), np.clip(v - .5, 0, H - 1)                 # up to the edge, past the last pixel centre
    g0, h0 = int(v[inside].min()), int(u[inside].min())
    g1, h1 = min(int(v[inside].max()) + 2, H), min(int(u[inside].max()) + 2, W)
    for k, ci in enumerate(channels):
        win = np.asarray(image.data[ci, g0:g1, h0:h1], dtype=np.result_type(dtype, np.float32))
        val = map_coordinates(win, [v - g0, u - h0], order=1, mode="nearest")
        if dtype.kind in "iu":
            val = np.clip(np.rint(val), np.iinfo(dtype).min, np.iinfo(dtype).max)
        out[k] = np.where(inside, val, fill).astype(dtype)
    return out, inside


class OnGrid:
    """(C, Y, X) view of an image on another pixel grid; see ``image_on_grid``."""

    def __init__(self, image, channels, to_image, shape, px_um):
        self.image, self.channels, self.to_image, self.px_um = image, np.asarray(channels), to_image, px_um
        self.shape, self.dtype = (len(channels),) + tuple(shape), np.dtype(image.data.dtype)
        self.ndim = 3

    def window(self, channels, rows, cols):
        """Some channels (their positions in this view) of the window given by two slices, and which of its pixels lie inside
        the image."""
        r, c = np.arange(self.shape[1])[rows], np.arange(self.shape[2])[cols]
        x, y = self.to_image(*np.meshgrid((c + .5) * self.px_um, (r + .5) * self.px_um))
        return sample_image(self.image, self.channels[channels], x, y, fill=255 if self.image.rgb else 0)

    def __getitem__(self, key):
        c, rows, cols = key
        index = np.arange(self.shape[0])[c]
        out, _ = self.window(np.atleast_1d(index), rows, cols)
        return out if np.ndim(index) else out[0]


class _Pooled:
    """(C, Y, X) view of an image in which each pixel is the mean of ``k`` x ``k``; read one channel at a time."""

    def __init__(self, data, k):
        self.data, self.k, self.dtype = data, k, data.dtype
        self.shape = (data.shape[0], -(-data.shape[1] // k), -(-data.shape[2] // k))

    def __getitem__(self, key):
        c, rows, cols = key
        k, (r0, r1, _), (c0, c1, _) = self.k, rows.indices(self.shape[1]), cols.indices(self.shape[2])
        out = np.empty((r1 - r0, c1 - c0), np.result_type(self.dtype, np.float32))
        step = max(1024 // k, 1)
        for a in range(r0, r1, step):                                           # in bands: k x k as many pixels are read
            b = min(a + step, r1)
            block = np.asarray(self.data[c, a * k:b * k, c0 * k:c1 * k], dtype=out.dtype)
            block = np.pad(block, ((0, (b - a) * k - block.shape[0]), (0, (c1 - c0) * k - block.shape[1])), mode="edge")
            out[a - r0:b - r0] = block.reshape(b - a, k, c1 - c0, k).mean(axis=(1, 3))
        return out


def _level_for(source, px_um):
    """The pyramid level that fits a grid of ``px_um``: the coarsest one with all the detail that the grid can show. Where the
    file has no such level, its pixels are averaged, never skipped."""
    levels = source.levels()
    image = max([im for im in levels if im.px_um <= 1.1 * px_um] or levels[:1], key=lambda im: im.px_um)
    image.calibrate()
    k = int(px_um / image.px_um + .1)
    return image if k < 2 else replace(image, data=_Pooled(image.data, k), px_um=k * image.px_um)


def image_on_grid(source, to_image, shape, px_um, channels=None) -> Image:
    """An ``ImageSource`` as an ``Image`` on another grid of ``shape`` (rows, columns) and ``px_um``.

    ``to_image(x, y)`` gives the um position in the source image of a um position on the grid. ``channels``: names, or indices as
    ``int`` (default: all). A window is computed each time it is read. RGB images are white outside the image, others 0."""
    image = _level_for(source, px_um)
    index = [c if isinstance(c, int) else resolve_channel_index(c, image.channel_names)
             for c in (range(len(image.channel_names)) if channels is None else channels)]
    return Image(OnGrid(image, index, to_image, shape, px_um), px_um, px_um, tuple(shape),
                 [str(image.channel_names[i]) for i in index], image.rgb, path=image.path, kind=image.kind)
