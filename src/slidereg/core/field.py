"""A transform as a displacement field on a regular grid, applied with numpy.

T maps fixed physical um -> moving (oriented) physical um:  T(p) = p + D(p).
The transform is smooth, so a grid of 10 to 20 um with bilinear interpolation is accurate to far below a pixel, and
applying it to tens of millions of points is one vectorised ``map_coordinates`` call.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import map_coordinates


@dataclass
class DisplacementField:
    """Shifts in um on a regular grid of nodes, bilinear in between. Call it with fixed um (x, y) to get moving um."""

    dx: np.ndarray          # (ny, nx) um, x-displacement sampled at grid nodes
    dy: np.ndarray
    spacing_um: float
    origin_um: tuple        # (x0, y0) um of node [0, 0]

    def __call__(self, x, y):
        """Apply T to arrays of fixed-space um coordinates; returns moving-space um."""
        x = np.asarray(x, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        gx = (x - self.origin_um[0]) / self.spacing_um
        gy = (y - self.origin_um[1]) / self.spacing_um
        coords = np.stack([gy.ravel(), gx.ravel()])
        # mode="nearest" extrapolates by clamping at the border, harmless for the smooth field
        ddx = map_coordinates(self.dx, coords, order=1, mode="nearest").reshape(x.shape)
        ddy = map_coordinates(self.dy, coords, order=1, mode="nearest").reshape(y.shape)
        return x + ddx, y + ddy

    def resampled(self, spacing_um):
        """The same field on a finer (or coarser) node grid of ``spacing_um``, bilinearly interpolated; same
        origin and extent. Used before a local correction that varies faster than the nodes (default 20 um) allow."""
        if abs(spacing_um - self.spacing_um) < 1e-9:
            return self
        ny0, nx0 = self.dx.shape
        ny = int(np.ceil((ny0 - 1) * self.spacing_um / spacing_um)) + 1
        nx = int(np.ceil((nx0 - 1) * self.spacing_um / spacing_um)) + 1
        gy, gx = np.mgrid[0:ny, 0:nx]
        co = [gy * spacing_um / self.spacing_um, gx * spacing_um / self.spacing_um]
        return DisplacementField(map_coordinates(self.dx, co, order=1, mode="nearest"),
                                 map_coordinates(self.dy, co, order=1, mode="nearest"), spacing_um,
                                 tuple(self.origin_um))

    def extended(self, box_um):
        """The field on a larger node grid that covers ``box_um`` = (x0, y0, x1, y1). Outside the present nodes it goes on
        as the affine that fits the field best (a clamped displacement would drop the rotation and scale there); inside
        it does not change."""
        ny, nx = self.dx.shape
        s, (x0, y0) = self.spacing_um, self.origin_um
        left, top = (max(int(np.ceil((o - b) / s)), 0) for o, b in ((x0, box_um[0]), (y0, box_um[1])))
        right = max(int(np.ceil((box_um[2] - x0) / s)) - (nx - 1), 0)
        bottom = max(int(np.ceil((box_um[3] - y0) / s)) - (ny - 1), 0)
        if not (left or top or right or bottom):
            return self
        col, row = np.arange(-left, nx + right), np.arange(-top, ny + bottom)
        k = max(1, int(np.sqrt(ny * nx / 250_000)))                       # enough nodes for a plane
        r, c = np.mgrid[0:ny:k, 0:nx:k]
        A = np.column_stack([c.ravel(), r.ravel(), np.ones(r.size)])
        out = []
        for d in (self.dx, self.dy):
            a, b, c0 = np.linalg.lstsq(A, np.asarray(d[::k, ::k], float).ravel(), rcond=None)[0]
            plane = a * col[None, :] + b * row[:, None] + c0
            rest = d - plane[top:top + ny, left:left + nx]
            out.append(plane + np.pad(rest, ((top, bottom), (left, right)), mode="edge"))
        return DisplacementField(*out, s, (float(x0 - left * s), float(y0 - top * s)))

    def save(self, path):
        np.savez_compressed(path, dx=self.dx.astype(np.float32), dy=self.dy.astype(np.float32),
                            spacing_um=self.spacing_um, origin_um=np.asarray(self.origin_um))

    @classmethod
    def load(cls, path):
        z = np.load(path)
        return cls(z["dx"], z["dy"], float(z["spacing_um"]), tuple(z["origin_um"]))
