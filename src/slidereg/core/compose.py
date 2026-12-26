"""Inverse and composition of transforms.

A registration gives T: fixed um -> moving um. Three things need more than T itself: resampling onto the moving image's grid
(``inverse_map``: which fixed position does each pixel show?), the transform between two images that were both registered
to a third one (``transform_between``), and an image that is its own reference (``identity``).
"""
from __future__ import annotations

import numpy as np

from .field import DisplacementField
from .orient import OPS, oriented_to_original_um
from .result import RegistrationResult


def _affine(res):
    """(A, b) of the affine q = A p + b that fits the transform best over the fixed image."""
    ey, ex = res.fixed_extent_um
    gx, gy = np.meshgrid(np.linspace(0, ex, 60), np.linspace(0, ey, 30))
    P = np.column_stack([gx.ravel(), gy.ravel()])
    Tm = np.column_stack(res.to_moving_um(P[:, 0], P[:, 1]))
    M = np.column_stack([P, np.ones(len(P))])
    coef, *_ = np.linalg.lstsq(M, Tm, rcond=None)
    return coef[:2].T, coef[2]


def invert_points(res, q, iters=12, tol_um=1e-3):
    """Fixed um positions p with T(p) = q for the moving um positions ``q`` (N, 2), by fixed-point iteration.
    Returns (p, info)."""
    A, b = _affine(res)
    Ainv = np.linalg.inv(A)
    p = (q - b) @ Ainv.T
    for it in range(iters):
        r = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1])) - q
        p = p - r @ Ainv.T
        err = np.abs(r).max()
        if err < tol_um:
            break
    r = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1])) - q
    return p, dict(iterations=it + 1, max_node_residual_um=float(np.abs(r).max()))


def inverse_map(res, shape_yx, px_um, step_px=16, iters=12, tol_um=1e-3):
    """Coarse inverse of the registration: the fixed um position p with T(p) = q for the moving pixel centres on a grid
    of ``step_px``. Returns (xmap, ymap, info); node (i, j) is moving pixel (i * step_px, j * step_px)."""
    ny, nx = shape_yx
    ii, jj = np.arange(0, ny + step_px, step_px), np.arange(0, nx + step_px, step_px)
    J, I = np.meshgrid(jj, ii)
    q = np.column_stack([(J.ravel() + .5) * px_um, (I.ravel() + .5) * px_um])
    p, info = invert_points(res, q, iters, tol_um)
    return p[:, 0].reshape(J.shape), p[:, 1].reshape(J.shape), dict(info, step_px=step_px)


def interpolated_inverse_error(res, xmap, ymap, shape_yx, px_um, step_px, n=20000, seed=0):
    """Forward-check the bilinearly interpolated inverse at random moving pixels: |T(p(q)) - q| in um."""
    from scipy.ndimage import map_coordinates

    rng = np.random.default_rng(seed)
    r = rng.uniform(0, shape_yx[0], n)
    c = rng.uniform(0, shape_yx[1], n)
    co = [r / step_px, c / step_px]
    p = np.column_stack([map_coordinates(xmap, co, order=1, mode="nearest"), map_coordinates(ymap, co, order=1, mode="nearest")])
    t = np.column_stack(res.to_moving_um(p[:, 0], p[:, 1]))
    e = np.hypot(t[:, 0] - (c + .5) * px_um, t[:, 1] - (r + .5) * px_um)
    return dict(median_um=float(np.median(e)), p99_um=float(np.percentile(e, 99)), max_um=float(e.max()))


def identity(extent_um, px_um, spacing_um=20.0):
    """The transform of an image onto itself."""
    shape = tuple(int(np.ceil(e / spacing_um)) + 2 for e in extent_um)
    return RegistrationResult(op=(False, 0), field=DisplacementField(np.zeros(shape), np.zeros(shape), spacing_um, (0.0, 0.0)),
                              fixed_extent_um=tuple(extent_um), moving_extent_um=tuple(extent_um), moving_px0_um=px_um,
                              fixed_px0_um=px_um, preset="identity")


def _extended_to(res, box_um):
    """A copy of ``res`` whose field also covers ``box_um`` (fixed um)."""
    from dataclasses import replace

    return replace(res, field=res.field.extended(box_um))


def transform_between(to_a, to_b, spacing_um=10.0):
    """The transform a -> b of two images that were registered to the same reference R: ``to_a`` = R -> a, ``to_b`` =
    R -> b, result(q) = to_b(to_a^-1(q)), sampled every ``spacing_um`` over the whole of image a.

    Image a may show more than the reference does: there both transforms go on as their affine part
    (``DisplacementField.extended``), so the result stays sensible, but no measurement supports it."""
    ey, ex = to_a.moving_extent_um
    ny, nx = int(np.ceil(ey / spacing_um)) + 2, int(np.ceil(ex / spacing_um)) + 2
    X, Y = np.meshgrid(np.arange(nx) * spacing_um, np.arange(ny) * spacing_um)
    q = np.column_stack([X.ravel(), Y.ravel()])
    A, b = _affine(to_a)
    corners = (np.array([[0, 0], [q[:, 0].max(), 0], [0, q[:, 1].max()], q.max(axis=0)]) - b) @ np.linalg.inv(A).T
    lo, hi = corners.min(axis=0) - 200, corners.max(axis=0) + 200          # the affine is only close: 200 um spare
    to_a, to_b = _extended_to(to_a, (*lo, *hi)), _extended_to(to_b, (*lo, *hi))
    p, info = invert_points(to_a, q)
    t = np.column_stack(to_b.to_moving_um(p[:, 0], p[:, 1]))
    # express b in the orientation that is closest to a, so that the displacement stays small and smooth
    pick = np.random.default_rng(0).choice(len(q), min(len(q), 2000), replace=False)
    best = min(OPS, key=lambda op: float(np.var(_to_oriented_um(t[pick], op, to_b.moving_extent_um) - q[pick], axis=0).sum()))
    d = _to_oriented_um(t, best, to_b.moving_extent_um) - q
    field = DisplacementField(d[:, 0].reshape(X.shape), d[:, 1].reshape(X.shape), spacing_um, (0.0, 0.0))
    return RegistrationResult(op=best, field=field, fixed_extent_um=tuple(to_a.moving_extent_um),
                              moving_extent_um=tuple(to_b.moving_extent_um), moving_px0_um=to_b.moving_px0_um,
                              fixed_px0_um=to_a.moving_px0_um, preset="composed", refinement=dict(composed=info))


def _to_oriented_um(xy, op, extent_um):
    """Inverse of ``oriented_to_original_um`` for an (N, 2) array: original image um -> um in the oriented image."""
    o = np.column_stack(oriented_to_original_um(np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]), op, extent_um))
    M = np.column_stack([o[1] - o[0], o[2] - o[0]])                       # oriented -> original, linear part
    return (xy - o[0]) @ np.linalg.inv(M).T
