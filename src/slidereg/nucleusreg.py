"""Nucleus-level registration: affine -> cell-centred patch offsets -> reliability filter -> B-spline -> cell-level QC.

The pipeline behind ``slidereg register-nuclei``. It replaces the mutual-information B-spline (unreliable at
nucleus scale for H&E vs DAPI) by a B-spline **fitted to image offsets measured on patches centred on Xenium cells**:

 1. ``affine``   per sample (optional cropping; one sample on the slide = the whole slide, no stitching) with the
                 ``he_dapi_affine`` preset: similarity -> affine, silhouette pre-alignment, global sub-pixel shift;
 2. ``match``    anchors = one nucleus per ``anchor_um`` square (with at least ``min_nuclei`` nuclei in the patch);
                 the DAPI patch (``patch_um``) centred on it is phase-correlated with the hematoxylin of the H&E pulled
                 through the affine (``qc.fine_patch_qc``): one offset (dx, dy), an NCC as registered and an NCC after
                 applying the offset per anchor;
 3. ``filter``   hard: too few nuclei, NCC after the shift below ``ncc_floor``, offset above ``clip_um``;
                 soft: robust (Tukey) weights from the residual to the smooth fit of the neighbouring offsets;
 4. ``fit``      a penalised cubic B-spline (P-spline) displacement correction, control spacing and penalty chosen by
                 spatially blocked cross-validation on the anchors; one pass; where no reliable anchor lies within
                 one control spacing the correction fades out to the affine (those cells are flagged);
 5. ``qc``       independent per-nucleus check on nuclei that took no part in the fit (see ``cross_fit_qc``).

QC independence. The slide is cut into ``block_um`` squares. ``holdout_frac`` of them are a **permanent holdout**
(never used for fitting, for choosing hyper-parameters or for any decision); the others are dealt into ``k_folds``.
For every fold the correction is refitted WITHOUT the anchors in the fold's blocks and in the holdout blocks, nor within
``buffer_um`` of them (so no fit patch touches a QC nucleus), and the nuclei of the fold's blocks are checked with that
fit. The permanent holdout is checked with the delivered transform, which was fitted without it (``refit_all=True``
refits on everything afterwards; the holdout then describes the transform before that refit). A nucleus' pass flag
comes from the Xenium nucleus outline's inside-vs-ring hematoxylin contrast (a signal the fit did not use); the shift
measured by the per-nucleus matcher is reported next to it as a diagnostic.
"""
from __future__ import annotations

import copy
import json
import logging
import time
from pathlib import Path

import numpy as np

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

NODE_UM = 10.0                      # node spacing of the transform after the correction
DEFAULTS = dict(anchor_um=20.0, patch_um=40.0, min_nuclei=3, ncc_floor=0.5, clip_um=8.0, max_correction_um=15.0,
                penalty_order=2,
                spacings_um=(30.0, 45.0, 60.0, 90.0, 120.0, 180.0), lams=(0.3, 1.0, 3.0), robust_iters=2, min_scale_um=0.5,
                block_um=120.0, buffer_um=40.0, k_folds=4, holdout_frac=0.1, seed=0)


# ---------------------------------------------------------------------------------------------------------- anchors
def nucleus_centroids(xenium_dir):
    """(cell_ids, centroids (N, 2) in fixed um) of the Xenium nucleus polygons."""
    import shapely

    from .apply import load_xenium_polygons

    nuc = load_xenium_polygons(xenium_dir, "nucleus")
    return nuc.cell_id.values, shapely.get_coordinates(shapely.centroid(nuc.geometry.values))


def select_anchors(cell_ids, cen, anchor_um=20.0, patch_um=40.0, min_nuclei=3):
    """One cell-centred anchor per ``anchor_um`` square: the nucleus nearest to the square's centre among the squares
    whose nucleus has at least ``min_nuclei`` nuclei (itself included) within ``patch_um / 2``. Returns a DataFrame
    cell_id, x_um, y_um, n_nuclei. Anchors follow the tissue; squares without enough nuclei have none."""
    import pandas as pd
    from scipy.spatial import cKDTree

    n = cKDTree(cen).query_ball_point(cen, patch_um / 2, return_length=True)
    ok = np.flatnonzero(n >= min_nuclei)
    bi, bj = (cen[ok, 0] // anchor_um).astype(np.int64), (cen[ok, 1] // anchor_um).astype(np.int64)
    d = np.hypot(cen[ok, 0] - (bi + .5) * anchor_um, cen[ok, 1] - (bj + .5) * anchor_um)
    key = bi * 1_000_000 + bj
    order = np.lexsort((d, key))
    first = order[np.unique(key[order], return_index=True)[1]]
    sel = ok[first]
    return pd.DataFrame(dict(cell_id=cell_ids[sel], x_um=cen[sel, 0], y_um=cen[sel, 1], n_nuclei=n[sel]))


def measure_anchors(res, anchors, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind=None,
                    moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None, patch_um=40.0,
                    workers=None):
    """Offset of each anchor patch (see the module docstring); returns the anchors with dx_um, dy_um (the shift s
    of ``refine_local``: T'(p) = T(p - s)), shift_um, ncc, ncc_aligned, content. Anchors whose patch cannot be read
    are dropped."""
    from .loaders import open_pyramid
    from .qc import fine_patch_qc

    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    f_img = min(f_levels, key=lambda im: abs(np.log(im.px_um / 0.425)))
    f_img.calibrate()
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    d = fine_patch_qc(res, f_img, fixed_channel, m_img, moving_channel, anchors[["x_um", "y_um"]].values,
                      win_um=patch_um, workers=workers)
    return anchors.merge(d, on=["x_um", "y_um"], how="inner")


# ---------------------------------------------------------------------------------------------------------- filter
def filter_offsets(d, ncc_floor=0.5, clip_um=8.0, min_nuclei=3, content_min=0.05):
    """Hard reliability criteria. Adds ``w0`` (prior weight, 0 = removed, mean of the kept = 1) and ``keep``."""
    ok = ((d.n_nuclei.values >= min_nuclei) & (d.ncc_aligned.fillna(0).values >= ncc_floor)
          & (d.shift_um.values < clip_um) & (d.content.values > content_min))
    w = np.where(ok, np.clip(d.ncc_aligned.fillna(0).values - ncc_floor, 0, None) + 0.05, 0.0)
    out = d.copy()
    out["keep"] = ok
    out["w0"] = w / max(w[ok].mean(), 1e-9) if ok.any() else w
    return out


# ---------------------------------------------------------------------------------------------------------- B-spline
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


# ---------------------------------------------------------------------------------------------------------- blocks
def assign_blocks(x, y, block_um, holdout_frac, k_folds, seed=0, box=None):
    """Fold of each point: -1 = permanent holdout, 0..k-1 = cross-fit fold. Blocks are random squares; a block gets its
    fold from a shuffled deal, so the folds are balanced in blocks."""
    bi, bj = (np.asarray(x) // block_um).astype(np.int64), (np.asarray(y) // block_um).astype(np.int64)
    key = bi * 100_000 + bj
    ub = np.unique(key)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(ub))
    n_hold = int(round(holdout_frac * len(ub)))
    fold_of = np.empty(len(ub), int)
    fold_of[perm[:n_hold]] = -1
    fold_of[perm[n_hold:]] = np.arange(len(ub) - n_hold) % k_folds
    return fold_of[np.searchsorted(ub, key)], (ub, fold_of)


def near_blocks(x, y, block_um, buffer_um, blocks_key):
    """True where the point lies within ``buffer_um`` of any block in ``blocks_key`` (set of bi*100000+bj)."""
    x, y = np.asarray(x), np.asarray(y)
    bi, bj = (x // block_um).astype(np.int64), (y // block_um).astype(np.int64)
    keys = np.asarray(sorted(blocks_key), dtype=np.int64)
    out = np.zeros(len(x), bool)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            ni, nj = bi + di, bj + dj
            k = ni * 100_000 + nj
            hit = np.isin(k, keys)
            if not hit.any():
                continue
            dxm = np.maximum(np.maximum(ni * block_um - x, x - (ni + 1) * block_um), 0)
            dym = np.maximum(np.maximum(nj * block_um - y, y - (nj + 1) * block_um), 0)
            out |= hit & (np.hypot(dxm, dym) < buffer_um)
    return out


# ---------------------------------------------------------------------------------------------------------- selection
def choose_hyperparameters(d, box, folds, blocks, p, extent_um=None):
    """Spatially blocked CV of (control spacing, penalty) on the anchor offsets of the non-holdout blocks: for every
    fold, fit without the fold's blocks (and a buffer), score the held-out anchors' offset error (weighted mean of the
    distance between the measured and the predicted offset). Returns (best (h, lam), table list)."""
    rows = []
    use = d.keep.values & (folds >= 0)
    ub, fold_of = blocks
    for h in p["spacings_um"]:
        for lam in p["lams"]:
            err = wsum = 0.0
            err0 = 0.0
            for k in range(p["k_folds"]):
                held = set(ub[(fold_of == k) | (fold_of == -1)].tolist())
                excl = near_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["buffer_um"], held)
                tr = use & ~excl
                te = use & (folds == k)
                if tr.sum() < 20 or te.sum() == 0:
                    continue
                lat, coef, _ = fit_bspline(d.x_um.values[tr], d.y_um.values[tr], d.dx_um.values[tr], d.dy_um.values[tr],
                                           d.w0.values[tr], box, h, lam, p["robust_iters"], p["min_scale_um"],
                                           order=p["penalty_order"])
                A = lat.design(d.x_um.values[te], d.y_um.values[te])
                px_, py_ = A @ coef[0], A @ coef[1]
                # anchors with no training support within 2 h get no prediction (counted as 'no correction')
                near = _support(d.x_um.values[tr], d.y_um.values[tr], d.x_um.values[te], d.y_um.values[te], 2 * h)
                px_, py_ = np.where(near, px_, 0.0), np.where(near, py_, 0.0)
                w = d.w0.values[te]
                err += float((w * np.hypot(d.dx_um.values[te] - px_, d.dy_um.values[te] - py_)).sum())
                err0 += float((w * np.hypot(d.dx_um.values[te], d.dy_um.values[te])).sum())
                wsum += float(w.sum())
            rows.append(dict(spacing_um=h, lam=lam, cv_error_um=err / max(wsum, 1e-9),
                             cv_error_uncorrected_um=err0 / max(wsum, 1e-9)))
            log.info("B-spline CV: spacing %.0f um, lambda %.2g: held-out offset error %.3f um (uncorrected %.3f)",
                     h, lam, rows[-1]["cv_error_um"], rows[-1]["cv_error_uncorrected_um"])
    best = min(rows, key=lambda r: r["cv_error_um"])
    return (best["spacing_um"], best["lam"]), rows


def _support(xt, yt, xq, yq, radius):
    """True where a query point has a training point within ``radius``."""
    from scipy.spatial import cKDTree

    if len(xt) == 0:
        return np.zeros(len(xq), bool)
    dist, _ = cKDTree(np.column_stack([xt, yt])).query(np.column_stack([xq, yq]), distance_upper_bound=radius)
    return np.isfinite(dist)


def _apply(res, cx, cy, spacing_um, max_correction_um):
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
    out = _apply(out, cx * fade, cy * fade, node_um, p["max_correction_um"])
    info = dict(spacing_um=h, lam=lam, n_fit=int(tr_mask.sum()), n_robust_kept=int((wr > 0.05).sum()))
    return out, info, dist


# ---------------------------------------------------------------------------------------------------------- QC
def _shift_result(res, dx, dy):
    """A copy of ``res`` with an extra constant shift s (T'(p) = T(p - s)): the NULL transform of the QC floor."""
    out = copy.deepcopy(res)
    out.field.dx = out.field.dx - dx
    out.field.dy = out.field.dy - dy
    return out


def composite_result(res_by_fold, fold_of_node_fn, node_um=NODE_UM):
    """One result whose field equals fold k's field on the nodes lying in fold k's blocks (used only by the matcher
    diagnostic; nuclei within one node of a block border are excluded by the caller)."""
    base = next(iter(res_by_fold.values()))
    out = copy.deepcopy(base)
    f = out.field
    ny, nx = f.dx.shape
    X, Y = np.meshgrid(f.origin_um[0] + np.arange(nx) * f.spacing_um, f.origin_um[1] + np.arange(ny) * f.spacing_um)
    fo = fold_of_node_fn(X, Y)
    for k, r in res_by_fold.items():
        m = fo == k
        f.dx[m], f.dy[m] = r.field.dx[m], r.field.dy[m]
    return out


def contrast_floor(null_contrast, q=95.0):
    """Pass floor of the outline contrast: the ``q``-th percentile of the contrast of the same nuclei under a shift
    big enough to unalign them (8 um)."""
    return float(np.nanpercentile(null_contrast, q))


def cross_fit_qc(res0, results_by_fold, delivered, nuc_ids, nuc_cen, fold_nuc, moving_path, moving_channel,
                 moving_kind, moving_pixel_size_um, fixed_path, fixed_channel, fixed_kind,
                 fixed_pixel_size_um, support_dist, p, max_nuclei=100_000, null_um=8.0, matcher=True, workers=None):
    """Per-nucleus QC table on nuclei that took no part in the fit of the transform used for them.

    ``results_by_fold``: {k: result fitted without fold k (and the holdout)}; ``delivered``: the transform fitted
    without the permanent holdout; ``fold_nuc``: the fold (-1 = holdout) of every nucleus in ``nuc_ids``. Returns a
    DataFrame cell_id, x_um, y_um, fold, group ('crossfit'|'holdout'), contrast_before (affine), contrast_after,
    null floor flags, shift_um (matcher diagnostic, NaN near block borders), reliable_support, passed."""
    import pandas as pd

    from .loaders import open_pyramid
    from .qc import nuclear_contrast

    rng = np.random.default_rng(p["seed"] + 1)
    sel = np.sort(rng.permutation(len(nuc_ids))[:max_nuclei])
    ids, cen, fold = nuc_ids[sel], nuc_cen[sel], fold_nuc[sel]
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    parts = []
    for k in sorted(set(fold.tolist())):
        m = fold == k
        r_after = delivered if k == -1 else results_by_fold[k]
        kw = dict(n=int(m.sum()), seed=0, workers=workers)
        ca = _contrast_for(r_after, fixed_path, m_img, moving_channel, ids[m], kw)
        cb = _contrast_for(res0, fixed_path, m_img, moving_channel, ids[m], kw)
        nulls = [_contrast_for(_shift_result(r_after, null_um * np.cos(a), null_um * np.sin(a)), fixed_path, m_img,
                               moving_channel, ids[m][:max(2000, int(m.sum()) // 20)], dict(kw, n=2000))
                 for a in (0.0, np.pi / 2, np.pi, 1.5 * np.pi)]
        parts.append((k, ca, cb, nulls))
    null_all = np.concatenate([c.contrast.values for _, _, _, ns in parts for c in ns]) if parts else np.array([])
    floor = contrast_floor(null_all)
    rows = []
    for k, ca, cb, _ in parts:
        t = ca.rename(columns={"contrast": "contrast_after"})[["cell_id", "contrast_after"]].merge(
            cb.rename(columns={"contrast": "contrast_before"})[["cell_id", "contrast_before"]], on="cell_id", how="left")
        t["fold"] = k
        rows.append(t)
    tab = pd.concat(rows, ignore_index=True)
    pos = pd.DataFrame(dict(cell_id=ids, x_um=cen[:, 0], y_um=cen[:, 1]))
    tab = tab.merge(pos, on="cell_id", how="left")
    tab["group"] = np.where(tab.fold == -1, "holdout", "crossfit")
    ny, nx = support_dist.shape
    sd = support_dist[np.clip((tab.y_um.values // NODE_UM).astype(int), 0, ny - 1),
                      np.clip((tab.x_um.values // NODE_UM).astype(int), 0, nx - 1)]
    tab["support_um"] = sd
    tab["reliable_support"] = sd <= max(p["h_chosen"], 2 * NODE_UM)
    tab["pass_contrast"] = tab.contrast_after > floor
    tab["contrast_floor"] = floor
    if matcher:
        tab = _add_matcher_shift(tab, results_by_fold, delivered, fold_nuc, nuc_ids, nuc_cen, fixed_path,
                                 moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                                 fixed_pixel_size_um, moving_pixel_size_um, p, workers)
    return tab


def _contrast_for(res, xenium_dir, m_img, moving_channel, cell_ids, kw):
    from .qc import nuclear_contrast

    return nuclear_contrast(res, xenium_dir, m_img, moving_channel, cell_ids=cell_ids, **kw)


def _add_matcher_shift(tab, results_by_fold, delivered, fold_nuc, nuc_ids, nuc_cen, fixed_path,
                       moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                       moving_pixel_size_um, p, workers):
    """Diagnostic: the per-nucleus matcher's residual shift under the composite of the cross-fitted fields."""
    from .apply import load_xenium_polygons
    from .nucleimatch import match_nuclei

    ub, fold_of = p["_blocks"]
    lut = dict(zip(ub.tolist(), fold_of.tolist()))

    def fold_of_node(X, Y):
        key = (X // p["block_um"]).astype(np.int64) * 100_000 + (Y // p["block_um"]).astype(np.int64)
        return np.vectorize(lambda k: lut.get(int(k), -1))(key)

    comp = composite_result({**results_by_fold, -1: delivered}, fold_of_node)
    nuc = load_xenium_polygons(fixed_path, "nucleus")
    nuc = nuc[nuc.cell_id.isin(tab.cell_id.values)]
    df = match_nuclei(comp, fixed_path, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                      fixed_pixel_size_um, moving_pixel_size_um, workers=workers, nuclei=nuc)
    df["shift_um"] = np.hypot(df.dx_um, df.dy_um)
    # nuclei within one node of a block border see a mixture of two folds' fields: no diagnostic there
    x, y, bs = df.x_um.values, df.y_um.values, p["block_um"]
    edge = (np.minimum(x % bs, bs - x % bs) < NODE_UM) | (np.minimum(y % bs, bs - y % bs) < NODE_UM)
    df.loc[edge, ["shift_um", "dx_um", "dy_um", "score"]] = np.nan
    return tab.merge(df[["cell_id", "shift_um", "score"]].rename(columns={"shift_um": "matcher_shift_um",
                                                                       "score": "matcher_score"}),
                     on="cell_id", how="left")


def flag_unreliable_regions(tab, d, tile_um=100.0, max_dropped=0.3, max_spread_um=1.5, min_ncc_aligned=0.6):
    """Add ``region_unreliable`` to the QC table: True for nuclei in a ``tile_um`` tile where nucleus-level registration
    cannot be trusted, judged from the anchors there (not from the nuclei being checked): more than ``max_dropped`` of
    the offsets were dropped as unreliable, or the kept offsets disagree (spread about their median above
    ``max_spread_um``: no coherent displacement to fit), or the median NCC after the shift is below ``min_ncc_aligned``
    (the images share little structure: folds, tears, debris, out-of-focus tissue). On the H&E test slide, 3% of nuclei are flagged and
    62% of those are more than 2 um off (6% of the others), but the flag catches only a quarter of all >2 um nuclei:
    the rest is a diffuse tail of local deformation."""
    key = lambda x, y: (np.asarray(x) // tile_um).astype(np.int64) * 1_000_000 + (np.asarray(y) // tile_um).astype(np.int64)
    dd = d.assign(k=key(d.x_um.values, d.y_um.values))
    rows = {}
    for k, q in dd.groupby("k"):
        kept = q[q.keep]
        spread = (np.hypot(kept.dx_um - kept.dx_um.median(), kept.dy_um - kept.dy_um.median()).median()
                  if len(kept) > 3 else np.nan)
        rows[k] = (1 - q.keep.mean() > max_dropped) or (spread > max_spread_um) or (q.ncc_aligned.median() < min_ncc_aligned)
    out = tab.copy()
    out["region_unreliable"] = [rows.get(k, False) for k in key(out.x_um.values, out.y_um.values)]
    return out


def summarise_qc(tab):
    """Numbers for the report, per group (crossfit | holdout | all)."""
    floor = float(tab.contrast_floor.iloc[0])
    out = {"contrast_floor": floor}
    for g, t in list(tab.groupby("group")) + [("all", tab)]:
        s = dict(n=int(len(t)), contrast_before_median=float(t.contrast_before.median()),
                 contrast_after_median=float(t.contrast_after.median()),
                 frac_pass=float(t.pass_contrast.mean()),
                 frac_pass_before=float((t.contrast_before > floor).mean()),
                 frac_reliable_support=float(t.reliable_support.mean()),
                 frac_pass_where_supported=float(t.pass_contrast[t.reliable_support].mean())
                 if t.reliable_support.any() else None)
        if "matcher_shift_um" in t and t.matcher_shift_um.notna().any():
            m = t.matcher_shift_um.dropna()
            s.update(matcher_median_um=float(m.median()), matcher_p90_um=float(m.quantile(.9)),
                     matcher_frac_gt1um=float((m > 1).mean()), matcher_frac_gt2um=float((m > 2).mean()))
        if "region_unreliable" in t:
            s["frac_region_unreliable"] = float(t.region_unreliable.mean())
            s["frac_pass_in_reliable_regions"] = float(t.pass_contrast[~t.region_unreliable].mean())
        out[g] = s
    return out


# ---------------------------------------------------------------------------------------------------------- stage 2
# FROZEN on one H&E test slide (2026-10-08) and validated blind on two more; do not retune. See docs/registration.md.
STAGE2 = dict(spacing_um=20.0, lam=0.3, search_um=14.0, score_floor=0.5, clip_um=13.0, max_correction_um=20.0,
              robust_iters=2, min_scale_um=0.5, penalty_order=2, exclusion_um=8.0, n_heldout=90_000, k_folds=3, seed=1,
              tile_um=250.0, good_tile_um=0.5, bad_tile_um=1.0, min_tile_nuclei=40,
              # pass criteria of the validation (relative / absolute changes on the held-out nuclei)
              min_tail_gain=0.10, max_good_shift_change_um=0.05, max_good_contrast_change=0.03, max_good_gt2_rise=0.005,
              min_jacobian=0.3, max_jac_bad_frac=0.001, max_correction_p99_um=15.0)


def stage2_vectors(res1, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind=None, moving_kind=None,
                   fixed_pixel_size_um=None, moving_pixel_size_um=None, p2=None, workers=None):
    """Residual shift of EVERY Xenium nucleus under the stage-1 transform (template matching of the nucleus' DAPI in
    the hematoxylin within +-``search_um``): the data of stage 2. ``keep`` marks the reliable vectors (NCC >=
    ``score_floor``, length < ``clip_um``); ``w0`` is their weight (score based, mean 1)."""
    from .nucleimatch import match_nuclei

    p2 = dict(STAGE2, **(p2 or {}))
    f = match_nuclei(res1, fixed_path, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                     fixed_pixel_size_um, moving_pixel_size_um, workers=workers, search_um=p2["search_um"])
    f["mag"] = np.hypot(f.dx_um, f.dy_um)
    d = f[["cell_id", "x_um", "y_um", "dx_um", "dy_um", "score", "mag"]].copy()
    d["keep"] = ((f.score >= p2["score_floor"]) & (f.mag < p2["clip_um"])).values
    w = np.where(d.keep, np.clip(d.score - (p2["score_floor"] - 0.1), 0.05, None), 0.0)
    d["w0"] = w / max(w[d.keep.values].mean(), 1e-9)
    return d


def stage2_fit(res1, d, extent_um, p2=None, mask=None):
    """Stage-2 transform: ``res1`` plus a B-spline correction of ``spacing_um`` fitted to the reliable vectors
    (``mask``: only these rows), fading to zero between 1 and 2 control spacings from the nearest reliable vector."""
    p2 = dict(STAGE2, **(p2 or {}))
    box = (0.0, 0.0, float(extent_um[1]), float(extent_um[0]))
    tr = d.keep.values if mask is None else (d.keep.values & mask)
    pp = dict(DEFAULTS, robust_iters=p2["robust_iters"], min_scale_um=p2["min_scale_um"],
              penalty_order=p2["penalty_order"], max_correction_um=p2["max_correction_um"])
    return correction_for(res1, d, tr, box, p2["spacing_um"], p2["lam"], pp, extent_um)


def deformation_stats(res_a, res_b, d, max_points=300_000, seed=0):
    """How much does the stage-2 field warp? At the positions of the reliable vectors: the Jacobian determinant of both
    transforms (``jac_*``; 1 = area preserved, below ~0.3 = near fold-over) and the length of the displacement stage 2 adds
    (``corr_*`` um)."""
    from .qc import jacobian_at

    q = d[d.keep]
    if len(q) > max_points:
        q = q.sample(max_points, random_state=seed)
    x, y = q.x_um.values, q.y_um.values
    out = {}
    for name, r in (("stage1", res_a), ("stage2", res_b)):
        J = jacobian_at(r.field, x, y)
        out["jac_" + name] = dict(min=float(J.min()), p0_1=float(np.percentile(J, 0.1)), p99_9=float(np.percentile(J, 99.9)),
                                  max=float(J.max()), frac_lt_0_5=float((J < 0.5).mean()), frac_gt_2=float((J > 2).mean()))
    ax, ay = res_a.field(x, y)
    bx, by = res_b.field(x, y)
    c = np.hypot(bx - ax, by - ay)
    out["corr_um"] = dict(median=float(np.median(c)), p90=float(np.percentile(c, 90)), p99=float(np.percentile(c, 99)),
                          max=float(c.max()))
    return out


def _shift_stats(shift, contrast):
    s = np.asarray(shift)
    return dict(n=int(len(s)), median_um=float(np.median(s)), p90_um=float(np.percentile(s, 90)),
                frac_gt1um=float((s > 1).mean()), frac_gt2um=float((s > 2).mean()),
                contrast_median=float(np.nanmedian(contrast)))


def stage2_qc(res1, d, fixed_path, moving_path, fixed_channel, moving_channel, extent_um, fixed_kind=None, moving_kind=None,
              fixed_pixel_size_um=None, moving_pixel_size_um=None, p2=None, workers=None):
    """Interleaved held-out QC of stage 2. ``n_heldout`` random nuclei are dealt into ``k_folds``; for each fold the field
    is refitted WITHOUT the vectors of the fold's nuclei and of every nucleus within ``exclusion_um`` of them (the matcher
    template is ~8 um wide, so no fit patch shares pixels with a QC nucleus), and the fold's nuclei are measured again
    (matcher) and scored with the outline contrast (independent of the fit) under the stage-1 and the refitted transform.
    Tiles (``tile_um``) are classed from stage 1 alone: 'good' = median stage-1 shift of their reliable nuclei below
    ``good_tile_um``, 'bad' = above ``bad_tile_um`` (at least ``min_tile_nuclei`` nuclei). Returns (per-nucleus table,
    summary dict). The held-out nuclei are interleaved with the fit nuclei: this validates the interpolation of nucleus
    vectors, NOT prediction into areas without any data (the blocked cross-fit of stage 1 does that)."""
    import pandas as pd
    from scipy.spatial import cKDTree

    from .apply import load_xenium_polygons
    from .loaders import open_pyramid
    from .nucleimatch import match_nuclei

    p2 = dict(STAGE2, **(p2 or {}))
    rng = np.random.default_rng(p2["seed"])
    sub = rng.permutation(len(d))[:p2["n_heldout"]]
    hold = np.full(len(d), -1)
    hold[sub] = rng.integers(0, p2["k_folds"], len(sub))
    P = d[["x_um", "y_um"]].values
    tree = cKDTree(P)
    nuc = load_xenium_polygons(fixed_path, "nucleus")
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    parts = []
    for k in range(p2["k_folds"]):
        near = np.zeros(len(d), bool)
        for ix in cKDTree(P[hold == k]).query_ball_tree(tree, p2["exclusion_um"]):
            near[ix] = True
        res_k, _, _ = stage2_fit(res1, d, extent_um, p2, mask=~near)
        df = match_nuclei(res_k, fixed_path, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind,
                          moving_kind, fixed_pixel_size_um, moving_pixel_size_um, workers=workers,
                          nuclei=nuc[nuc.cell_id.isin(d.cell_id.values[hold == k])], search_um=p2["search_um"])
        c = nuclear_contrast_for(res_k, fixed_path, m_img, moving_channel, df.cell_id.values, workers)
        df["shift2"] = np.hypot(df.dx_um, df.dy_um)
        parts.append(df.merge(c[["cell_id", "contrast"]].rename(columns={"contrast": "contrast2"}), on="cell_id", how="left"))
        log.info("stage-2 QC fold %d: %d held-out nuclei", k, len(df))
    t = pd.concat(parts)[["cell_id", "x_um", "y_um", "score", "shift2", "contrast2"]].rename(columns={"score": "score2"})
    t = t.merge(d[["cell_id", "mag", "score"]].rename(columns={"mag": "shift1", "score": "score1"}), on="cell_id")
    c1 = nuclear_contrast_for(res1, fixed_path, m_img, moving_channel, t.cell_id.values, workers)
    t = t.merge(c1[["cell_id", "contrast"]].rename(columns={"contrast": "contrast1"}), on="cell_id", how="left")
    t = t[(t.score1 >= p2["score_floor"]) & (t.score2 >= p2["score_floor"])].copy()
    # tile classes from stage 1 only
    T = p2["tile_um"]
    key = lambda x, y: (x // T).astype(np.int64) * 1_000_000 + (y // T).astype(np.int64)
    dk = d[d.keep]
    g = dk.groupby(key(dk.x_um.values, dk.y_um.values)).mag.agg(["median", "size"])
    g["cls"] = np.where(g["size"] < p2["min_tile_nuclei"], "", np.where(g["median"] < p2["good_tile_um"], "good",
                        np.where(g["median"] > p2["bad_tile_um"], "bad", "")))
    t["tile_class"] = g["cls"].reindex(key(t.x_um.values, t.y_um.values)).fillna("").values
    summ = {}
    for name, q in (("all", t), ("good_tiles", t[t.tile_class == "good"]), ("bad_tiles", t[t.tile_class == "bad"])):
        if len(q) >= 20:
            summ[name] = dict(stage1=_shift_stats(q.shift1, q.contrast1), stage2=_shift_stats(q.shift2, q.contrast2))
    summ["n_good_tiles"] = int((g.cls == "good").sum())
    summ["n_bad_tiles"] = int((g.cls == "bad").sum())
    return t, summ


def nuclear_contrast_for(res, fixed_path, m_img, moving_channel, cell_ids, workers=None):
    """Outline contrast of the given nuclei (``qc.nuclear_contrast`` restricted to ``cell_ids``)."""
    return _contrast_for(res, fixed_path, m_img, moving_channel, cell_ids, dict(n=len(cell_ids), seed=0, workers=workers))


def stage2_verdict(summ, deform, p2=None):
    """The pre-registered success criteria (all must hold): upper tail (p90 and fraction > 2 um) improves by at least
    ``min_tail_gain`` (relative) over all held-out nuclei and the outline contrast does not drop; where the stage-1
    error is already small ('good' tiles) the median shift, the contrast and the fraction > 2 um stay essentially
    unchanged; no near fold-over (Jacobian) and no extreme correction."""
    p2 = dict(STAGE2, **(p2 or {}))
    a, g, b = summ.get("all"), summ.get("good_tiles"), summ.get("bad_tiles")
    rel = lambda x1, x2: (x1 - x2) / max(x1, 1e-9)
    chk = {}
    if a:
        chk["tail_p90_improves"] = rel(a["stage1"]["p90_um"], a["stage2"]["p90_um"]) >= p2["min_tail_gain"]
        chk["tail_gt2_improves"] = rel(a["stage1"]["frac_gt2um"], a["stage2"]["frac_gt2um"]) >= p2["min_tail_gain"]
        chk["contrast_not_worse"] = a["stage2"]["contrast_median"] >= a["stage1"]["contrast_median"] - 1e-3
    if g:
        chk["good_tiles_shift_unchanged"] = abs(g["stage2"]["median_um"] - g["stage1"]["median_um"]) <= p2["max_good_shift_change_um"]
        chk["good_tiles_contrast_unchanged"] = abs(g["stage2"]["contrast_median"] - g["stage1"]["contrast_median"]) <= p2["max_good_contrast_change"]
        chk["good_tiles_gt2_not_up"] = g["stage2"]["frac_gt2um"] - g["stage1"]["frac_gt2um"] <= p2["max_good_gt2_rise"]
    if b:
        chk["bad_tiles_improve"] = (b["stage2"]["median_um"] < b["stage1"]["median_um"]
                                    and b["stage2"]["contrast_median"] > b["stage1"]["contrast_median"])
    j = deform["jac_stage2"]
    chk["no_foldover"] = j["min"] >= p2["min_jacobian"] and (j["frac_lt_0_5"] + j["frac_gt_2"]) <= p2["max_jac_bad_frac"]
    chk["no_extreme_correction"] = deform["corr_um"]["p99"] <= p2["max_correction_p99_um"]
    return dict(passed=bool(chk and all(chk.values())), checks={k: bool(v) for k, v in chk.items()})


def refine_stage2(res1, fixed_path, moving_path, fixed_channel, moving_channel, out_dir, fixed_kind=None, moving_kind=None,
                  fixed_pixel_size_um=None, moving_pixel_size_um=None, p2=None, workers=None, reuse_vectors=True):
    """Stage 2: fit the frozen ``STAGE2`` B-spline to the per-nucleus residual vectors under ``res1`` (stage 1, left
    unchanged), save the stage-2 transform to ``out_dir/transform`` and the report to ``out_dir/stage2.json``; the
    held-out nucleus table is ``out_dir/stage2_heldout.parquet``. Returns (stage-2 result, report)."""
    import pandas as pd

    p2 = dict(STAGE2, **(p2 or {}))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    vp = out / "vectors.parquet"
    if vp.exists() and reuse_vectors:
        d = pd.read_parquet(vp)
    else:
        d = stage2_vectors(res1, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                           fixed_pixel_size_um, moving_pixel_size_um, p2, workers)
        d.to_parquet(vp)
    log.info("stage 2: %d nuclei, %.1f%% reliable", len(d), 100 * d.keep.mean())
    extent = res1.fixed_extent_um
    res2, info, _ = stage2_fit(res1, d, extent, p2)
    res2.preset = res1.preset + "+stage2"
    res2.refinement = dict(res1.refinement, stage2=dict(p2, n_vectors=int(d.keep.sum())))
    res2.save(out)
    deform = deformation_stats(res1, res2, d)
    t1 = time.time()
    tab, summ = stage2_qc(res1, d, fixed_path, moving_path, fixed_channel, moving_channel, extent, fixed_kind, moving_kind,
                          fixed_pixel_size_um, moving_pixel_size_um, p2, workers)
    tab.to_parquet(out / "stage2_heldout.parquet")
    rep = dict(params=p2, n_nuclei=int(len(d)), frac_reliable=float(d.keep.mean()), heldout=summ, deformation=deform,
               verdict=stage2_verdict(summ, deform, p2), timings=dict(vectors_fit_s=t1 - t0, qc_s=time.time() - t1))
    (out / "stage2.json").write_text(json.dumps(rep, indent=1, default=float))
    return res2, rep


def _register_nuclei_codex(fixed_path, moving_path, out, fixed_kind, moving_kind, fixed_pixel_size_um,
                           moving_pixel_size_um, workers, affine_dir, stage2, cache_dir):
    """CODEX (DAPI vs DAPI): affine (orientation search, ``dapi_affine``) -> B-spline (100 um) -> fine B-spline (30 um),
    both fitted to per-nucleus vectors with interleaved held-out QC (``codexreg``). ``out/stage1`` and ``out/stage2``
    hold the composed transforms; ``out/stage2`` is the input of ``export-final``."""
    import json

    from .codexreg import register_codex_two_stage
    from .register import load_result, register_paths

    if not affine_dir:
        affine_dir = out / "affine"
        if not (affine_dir / "transform" / "transform.json").exists():
            register_paths(fixed_path, moving_path, "dapi_affine", out_dir=affine_dir, fixed_kind=fixed_kind,
                           moving_kind=moving_kind, fixed_pixel_size_um=fixed_pixel_size_um,
                           moving_pixel_size_um=moving_pixel_size_um, workers=workers, cache_dir=cache_dir)
    rep = register_codex_two_stage(fixed_path, moving_path, affine_dir, out, fixed_kind, moving_kind, fixed_pixel_size_um,
                                   moving_pixel_size_um, workers=workers, stage2=stage2)
    rep["modality"] = "codex"
    (out / "nucleus_registration.json").write_text(json.dumps(rep, indent=1, default=float))
    return load_result(out / ("stage2" if stage2 else "stage1")), None, rep


# ---------------------------------------------------------------------------------------------------------- driver
def register_nuclei(fixed_path, moving_path, out_dir, geojson=None, no_crop=False, fixed_kind=None, moving_kind=None,
                    fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                    cache_dir=None, workers=None, affine_dir=None, refit_all=False, qc_max_nuclei=100_000,
                    matcher_diagnostic=True, reuse_measurements=True, stage2=True, modality=None, mapping=None,
                    allow_unverified=False, **params):
    """Run the nucleus-level pipeline. ``geojson`` (sample polygons) + not ``no_crop``: per-sample affine and stitching
    (``register_samples`` with the ``he_dapi_affine`` preset); otherwise the whole slide is one sample. ``affine_dir``:
    reuse the output of an earlier affine stage. ``mapping``: CSV that gives the polygons of ``geojson`` their sample ids
    (``mapping.read_mapping``; the named polygons are written to ``out_dir/samples.geojson``). ``params`` override ``DEFAULTS``. Writes ``out_dir/transform`` (the
    delivered transform, usable by every other command), ``out_dir/nucleus_qc.parquet`` (per-nucleus QC),
    ``out_dir/anchors.parquet`` and ``out_dir/nucleus_registration.json``."""
    from .presets import get_preset
    from .register import load_result, register_paths

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if mapping:
        from .mapping import apply_mapping

        if not geojson:
            raise ValueError("mapping needs the GeoJSON with the tissue pieces")
        apply_mapping(geojson, mapping, out / "samples.geojson", allow_unverified)
        geojson = out / "samples.geojson"
    if modality is None:                       # colour target = H&E, fluorescence target = CODEX-like DAPI
        from .loaders import open_pyramid

        modality = "he" if open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0].rgb else "codex"
    if modality == "codex":
        return _register_nuclei_codex(fixed_path, moving_path, out, fixed_kind, moving_kind, fixed_pixel_size_um,
                                      moving_pixel_size_um, workers, affine_dir, stage2, cache_dir)
    p = dict(DEFAULTS, **params)
    pre = get_preset("he_dapi_affine")
    fch = fixed_channel if fixed_channel is not None else pre.fixed_channel
    mch = moving_channel if moving_channel is not None else pre.moving_channel
    nw = resolve_workers(workers)
    cache_dir = Path(cache_dir) if cache_dir else out / "cache"
    timings = {}

    # 1. affine -------------------------------------------------------------------------------------------------
    t0 = time.time()
    if affine_dir:
        res0 = load_result(affine_dir)
    elif geojson and not no_crop:
        from .samples import register_samples

        res0 = register_samples(fixed_path, moving_path, geojson, out / "affine", "he_dapi_affine", fixed_kind,
                                moving_kind, fch, mch, fixed_pixel_size_um, moving_pixel_size_um, workers=nw,
                                cache_dir=cache_dir)
    else:
        res0 = register_paths(fixed_path, moving_path, "he_dapi_affine", out_dir=out / "affine", fixed_kind=fixed_kind,
                              moving_kind=moving_kind, fixed_channel=fch, moving_channel=mch,
                              fixed_pixel_size_um=fixed_pixel_size_um, moving_pixel_size_um=moving_pixel_size_um,
                              workers=nw, cache_dir=cache_dir)
    timings["affine_s"] = time.time() - t0
    extent = res0.fixed_extent_um
    if res0.field.spacing_um > NODE_UM + 1e-9:
        res0 = copy.deepcopy(res0)
        res0.field = res0.field.resampled(NODE_UM)

    # 2. cell-centred patch offsets -----------------------------------------------------------------------------
    t0 = time.time()
    ids, cen = nucleus_centroids(fixed_path)
    anchors = select_anchors(ids, cen, p["anchor_um"], p["patch_um"], p["min_nuclei"])
    log.info("%d anchors from %d nuclei", len(anchors), len(ids))
    cached = out / "anchors_measured.parquet"
    if cached.exists() and reuse_measurements:
        import pandas as pd

        d = pd.read_parquet(cached)
        log.info("reusing %d measured anchors from %s", len(d), cached)
    else:
        d = measure_anchors(res0, anchors, fixed_path, moving_path, fch, mch, fixed_kind, moving_kind,
                            fixed_pixel_size_um, moving_pixel_size_um, p["patch_um"], nw)
        d.to_parquet(cached)
    timings["match_s"] = time.time() - t0

    # 3. reliability filter -------------------------------------------------------------------------------------
    d = filter_offsets(d, p["ncc_floor"], p["clip_um"], p["min_nuclei"])
    log.info("%d of %d anchor offsets are reliable (%.0f%%)", int(d.keep.sum()), len(d), 100 * d.keep.mean())
    folds_a, blocks = assign_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["holdout_frac"], p["k_folds"],
                                    p["seed"])
    folds_n, _ = assign_blocks(cen[:, 0], cen[:, 1], p["block_um"], p["holdout_frac"], p["k_folds"], p["seed"])
    p["_blocks"] = blocks
    d["fold"] = folds_a

    # 4. B-spline fit -------------------------------------------------------------------------------------------
    t0 = time.time()
    k = d.keep.values
    box = (0.0, 0.0, float(extent[1]), float(extent[0]))
    (h, lam), cv_table = choose_hyperparameters(d, box, folds_a, blocks, p)
    p["h_chosen"] = h
    ub, fold_of = blocks
    hold_keys = set(ub[fold_of == -1].tolist())
    ex_hold = near_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["buffer_um"], hold_keys)
    delivered, info, dist = correction_for(res0, d, k & ~ex_hold, box, h, lam, p, extent)
    log.info("B-spline: control spacing %.0f um, lambda %.2g; %d offsets used", h, lam, info["n_fit"])
    by_fold = {}
    for kf in range(p["k_folds"]):
        held = set(ub[(fold_of == kf) | (fold_of == -1)].tolist())
        ex = near_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["buffer_um"], held)
        by_fold[kf], _, _ = correction_for(res0, d, k & ~ex, box, h, lam, p, extent)
    timings["fit_s"] = time.time() - t0

    # 5. cell-level QC ------------------------------------------------------------------------------------------
    t0 = time.time()
    tab = cross_fit_qc(res0, by_fold, delivered, ids, cen, folds_n, moving_path, mch, moving_kind,
                       moving_pixel_size_um, fixed_path, fch, fixed_kind, fixed_pixel_size_um, dist, p,
                       qc_max_nuclei, matcher=matcher_diagnostic, workers=nw)
    timings["qc_s"] = time.time() - t0
    tab = flag_unreliable_regions(tab, d)
    summary = summarise_qc(tab)
    final = delivered
    if refit_all:
        final, info, dist = correction_for(res0, d, k, box, h, lam, p, extent)
    final.refinement = dict(res0.refinement, nucleus_registration=dict(
        spacing_um=h, lam=lam, anchors=int(len(d)), reliable=int(k.sum()), refit_all=bool(refit_all)))
    final.preset = "he_dapi_affine+nuclei"
    final.save(out)
    d.to_parquet(out / "anchors.parquet")
    tab.to_parquet(out / "nucleus_qc.parquet")
    rep = dict(params={k_: v for k_, v in p.items() if not k_.startswith("_")}, chosen=dict(spacing_um=h, lam=lam),
               cv=cv_table, n_anchors=int(len(d)), n_reliable=int(k.sum()), qc=summary, timings=timings)
    if stage2:
        _, rep["stage2"] = refine_stage2(final, fixed_path, moving_path, fch, mch, out / "stage2", fixed_kind, moving_kind,
                                         fixed_pixel_size_um, moving_pixel_size_um, workers=nw)
    (out / "nucleus_registration.json").write_text(json.dumps(rep, indent=1, default=float))
    return final, tab, rep
