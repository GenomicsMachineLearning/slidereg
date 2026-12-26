"""A penalised cubic B-spline (P-spline) fitted to scattered shifts, and how it corrects a transform.

The shifts s are measured under a transform T; the corrected transform is T'(p) = T(p - s(p)). Where no reliable measurement
lies within one control spacing, the correction fades out to the transform it started from.
"""
from __future__ import annotations

import copy

import numpy as np

NODE_UM = 10.0                      # node spacing of the transform after the correction
MIN_POINTS = 20                     # fewer reliable shifts than this say nothing about a slide: no B-spline is fitted


class Lattice:
    """Cubic B-spline basis on a uniform lattice of ``h`` um covering the box (x0, y0)-(x1, y1)."""

    def __init__(self, box, h):
        self.h = float(h)
        self.x0, self.y0 = box[0], box[1]
        self.nx = max(int(np.ceil((box[2] - box[0]) / h)), 2)
        self.ny = max(int(np.ceil((box[3] - box[1]) / h)), 2)
        self.nbx, self.nby = self.nx + 3, self.ny + 3

    def _b1(self, v, lo, n):
        from scipy.interpolate import BSpline

        t = lo + self.h * np.arange(-3, n + 4)
        v = np.clip(np.asarray(v, float), lo, lo + n * self.h - 1e-6)
        return BSpline.design_matrix(v, t, 3).tocsr()

    def design(self, x, y):
        """Sparse (len(x), nbx * nby) matrix: row i holds the 16 basis values at (x_i, y_i)."""
        import scipy.sparse as sp

        Bx, By = self._b1(x, self.x0, self.nx), self._b1(y, self.y0, self.ny)
        m = Bx.shape[0]
        assert Bx.nnz == 4 * m and By.nnz == 4 * m
        ix, vx = Bx.indices.reshape(m, 4), Bx.data.reshape(m, 4)
        iy, vy = By.indices.reshape(m, 4), By.data.reshape(m, 4)
        cols = (ix[:, :, None] * self.nby + iy[:, None, :]).reshape(m, 16)
        vals = (vx[:, :, None] * vy[:, None, :]).reshape(m, 16)
        return sp.csr_matrix((vals.ravel(), (np.repeat(np.arange(m), 16), cols.ravel())),
                             shape=(m, self.nbx * self.nby))

    def penalty(self, order=2):
        """Difference (P-spline) penalty on the coefficients, index ix * nby + iy. ``order`` 2 (smooth, extrapolates
        linearly across data gaps) or 1 (membrane, extrapolates a constant)."""
        import scipy.sparse as sp

        def d2(n):
            if order == 1:
                return sp.diags([-1.0, 1.0], [0, 1], shape=(n - 1, n))
            return sp.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(n - 2, n))
        Dx, Dy = d2(self.nbx), d2(self.nby)
        return (sp.kron(Dx.T @ Dx, sp.identity(self.nby)) + sp.kron(sp.identity(self.nbx), Dy.T @ Dy)).tocsr()

    def evaluate_grid(self, coef, xs, ys):
        """Field on the grid xs (columns) x ys (rows) from the coefficient vector -> (len(ys), len(xs))."""
        C = np.asarray(coef).reshape(self.nbx, self.nby)
        Bx, By = self._b1(xs, self.x0, self.nx), self._b1(ys, self.y0, self.ny)
        return np.asarray(By @ np.asarray(Bx @ C).T)


def fit_bspline(x, y, sx, sy, w0, box, h, lam, robust_iters=2, min_scale_um=0.5, tukey_c=4.685, order=2):
    """Penalised B-spline fit of the offsets (sx, sy) at (x, y) with prior weights w0. ``lam`` is relative to the data
    strength (mean diagonal of the normal matrix). Coefficients without data within two control spacings are held at 0.
    ``robust_iters`` re-weighting steps (Tukey) down-weight offsets inconsistent with their neighbours.
    Returns (Lattice, coef (2, ncoef), robust weights w)."""
    import scipy.sparse as sp
    from scipy.ndimage import binary_dilation
    from scipy.sparse.linalg import splu

    lat = Lattice(box, h)
    A = lat.design(x, y)
    P = lat.penalty(order)
    support = np.asarray((A.T @ (np.asarray(w0) > 0).astype(float)) > 0).ravel().reshape(lat.nbx, lat.nby)
    act = binary_dilation(support, iterations=2).ravel()
    ia = np.flatnonzero(act)
    Aa = A[:, ia].tocsr()
    Pa = P[ia][:, ia]
    w = np.asarray(w0, float).copy()
    S = np.column_stack([sx, sy])
    coef = np.zeros((2, lat.nbx * lat.nby))
    for it in range(robust_iters + 1):
        W = sp.diags(w)
        N = (Aa.T @ W @ Aa).tocsc()
        scale = max(N.diagonal().mean(), 1e-9)
        M = (N + lam * scale * Pa + 1e-6 * scale * sp.identity(len(ia))).tocsc()
        lu = splu(M)
        rhs = Aa.T @ W @ S
        sol = np.column_stack([lu.solve(rhs[:, 0]), lu.solve(rhs[:, 1])])
        coef[:, ia] = sol.T
        if it == robust_iters:
            break
        r = np.hypot(*(S - Aa @ sol).T)
        pos = w0 > 0
        s = max(1.4826 * np.median(r[pos]), min_scale_um)
        u = r / (tukey_c * s)
        w = w0 * np.where(u < 1, (1 - u ** 2) ** 2, 0.0)
    return lat, coef, w


def fit_field(lat, coef, extent_um, node_um=NODE_UM):
    """The fitted correction on the cell-centred grid of ``node_um`` covering the fixed extent (Y, X): (cx, cy)."""
    ny, nx = int(extent_um[0] // node_um), int(extent_um[1] // node_um)
    xs, ys = (np.arange(nx) + .5) * node_um, (np.arange(ny) + .5) * node_um
    return tuple(lat.evaluate_grid(coef[k], xs, ys) for k in (0, 1))


def has_support(xt, yt, xq, yq, radius):
    """True where a query point has a training point within ``radius``."""
    from scipy.spatial import cKDTree

    if len(xt) == 0:
        return np.zeros(len(xq), bool)
    dist, _ = cKDTree(np.column_stack([xt, yt])).query(np.column_stack([xq, yq]), distance_upper_bound=radius)
    return np.isfinite(dist)


def apply_correction(res, cx, cy, spacing_um, max_correction_um):
    """T'(p) = T(p - s(p)): D' = D - s, with s interpolated from the correction grid (``spacing_um``) onto the field."""
    from scipy.ndimage import map_coordinates

    out = copy.deepcopy(res)
    f = out.field
    gy = np.arange(f.dx.shape[0]) * f.spacing_um / spacing_um - .5
    gx = np.arange(f.dx.shape[1]) * f.spacing_um / spacing_um - .5
    Y, X = np.meshgrid(gy, gx, indexing="ij")
    sx = map_coordinates(cx, [Y, X], order=1, mode="nearest")
    sy = map_coordinates(cy, [Y, X], order=1, mode="nearest")
    mag = np.hypot(sx, sy)
    scale = np.minimum(1.0, max_correction_um / np.maximum(mag, 1e-9))
    out.field.dx = f.dx - sx * scale
    out.field.dy = f.dy - sy * scale
    return out


def correction_for(res, d, tr_mask, box, h, lam, p, extent_um, node_um=NODE_UM):
    """Fit on the anchors ``tr_mask`` and fold the correction into ``res`` (T'(p) = T(p - s)); the correction fades
    out between 1 and 2 control spacings from the nearest reliable anchor. Returns (new result, info dict,
    distance-to-support grid in um)."""
    from scipy.ndimage import distance_transform_edt

    lat, coef, wr = fit_bspline(d.x_um.values[tr_mask], d.y_um.values[tr_mask], d.dx_um.values[tr_mask],
                                d.dy_um.values[tr_mask], d.w0.values[tr_mask], box, h, lam, p["robust_iters"],
                                p["min_scale_um"], order=p["penalty_order"])
    cx, cy = fit_field(lat, coef, extent_um, node_um)
    ny, nx = cx.shape
    occ = np.zeros((ny, nx), bool)
    good = tr_mask.copy()
    xs, ys = d.x_um.values[good][wr > 0.05], d.y_um.values[good][wr > 0.05]
    occ[np.clip((ys // node_um).astype(int), 0, ny - 1), np.clip((xs // node_um).astype(int), 0, nx - 1)] = True
    dist = distance_transform_edt(~occ) * node_um
    fade = np.clip(2.0 - dist / max(h, 2 * node_um), 0.0, 1.0)
    out = copy.deepcopy(res)
    if out.field.spacing_um > node_um + 1e-9:
        out.field = out.field.resampled(node_um)
    out = apply_correction(out, cx * fade, cy * fade, node_um, p["max_correction_um"])
    info = dict(spacing_um=h, lam=lam, n_fit=int(tr_mask.sum()), n_robust_kept=int((wr > 0.05).sum()))
    return out, info, dist
