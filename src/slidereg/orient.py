"""The 8 discrete orientations (D4) between platforms, applied to arrays and to points.

oriented = rot90(arr.T if transpose else arr, k)       (np.rot90, counter-clockwise)
Points are in continuous *edge-based* coordinates (um from the image's top-left corner),
which is what both spatialdata and our elastix images (origin = spacing/2) use.
"""
from __future__ import annotations

import numpy as np

OPS = [(t, k) for t in (False, True) for k in range(4)]


def apply_op(arr, op):
    t, k = op
    return np.ascontiguousarray(np.rot90(arr.T if t else arr, k))


def oriented_to_original_um(x, y, op, orig_extent_um):
    """Map (x, y) um in the oriented image back to um in the original image.

    orig_extent_um = (Y, X) extent of the ORIGINAL image in um. Vectorised.
    """
    t, k = op
    x = np.asarray(x, dtype=np.float64).copy()
    y = np.asarray(y, dtype=np.float64).copy()
    H, W = orig_extent_um                       # original extent
    # shape evolution: after transpose (W,H) if t; each rot90 swaps again
    h, w = (W, H) if t else (H, W)              # extent before the rotations
    shapes = [(h, w)]
    for _ in range(k):
        h, w = w, h
        shapes.append((h, w))
    # undo rot90 k times. forward once: (r, c) -> (w - c, r) with (h, w) the input extent
    # inverse once, given output (r', c') and input extent (h, w): r = c', c = w - r'
    for i in range(k, 0, -1):
        hin, win = shapes[i - 1]
        r, c = y, x
        y, x = c, win - r
    if t:                                       # undo transpose: swap rows/cols
        x, y = y, x
    return x, y


def oriented_shift(shift_xy, op, orig_extent_um=(1000.0, 1000.0)):
    """Express a (x, y) um grid shift of the ORIGINAL image in the ORIENTED image's axes.

    The orientation maps pixels one to one, so only the linear (rotation/flip) part of the
    coordinate map acts on a shift.
    """
    o = oriented_to_original_um(np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]), op,
                                orig_extent_um)
    A = np.array([[o[0][1] - o[0][0], o[0][2] - o[0][0]],
                  [o[1][1] - o[1][0], o[1][2] - o[1][0]]])   # oriented -> original, linear part
    return tuple(np.linalg.solve(A, np.asarray(shift_xy, dtype=float)))
