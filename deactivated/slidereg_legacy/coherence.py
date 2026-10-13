"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use register-nuclei stage 2.

Is the displacement left after registration a coherent field, or noise / content mismatch?

Input: per-nucleus residual shifts (``nucleimatch.match_nuclei``: positions P (N, 2) um and vectors V (N, 2) um).
If neighbouring nuclei share a displacement (direction and magnitude) the residual is a smooth deformation that a finer
transform could remove; if they do not, no geometric model can use it (the two images do not show the same nuclei, or
the measurement is noise there).

Measures (all on the same nuclei, with a permutation null that shuffles the vectors over the positions):
 * ``loo_r2``       share of the displacement energy sum |v|^2 predicted by the mean vector of the other nuclei within
                    ``radius`` (leave-one-out); ``loo_rms`` the energy left after that prediction (um);
 * ``coherent_um``  median length of that neighbour mean (the part a smooth field could remove);
 * ``morans_i``     Moran's I of dx and of dy (binary weights within ``radius``), averaged, with a permutation p-value;
 * ``autocorr``     vector autocorrelation C(h) = E[(v_i - m).(v_j - m)] / E|v - m|^2 over pairs in distance bins;
 * ``local_dir``     mean resultant length of the neighbours' directions (1 = all point the same way), with its null.
"""
from __future__ import annotations

from ._deprecated import deprecated

import numpy as np
from scipy.spatial import cKDTree

BINS_UM = (0.0, 10.0, 20.0, 40.0, 80.0)


def neighbour_mean(P, V, radius=20.0, min_nb=3, leave_self_out=True):
    """Mean vector of the neighbours within ``radius`` of each point (NaN with fewer than ``min_nb``) and their count."""
    tree = cKDTree(P)
    nb = tree.query_ball_point(P, radius)
    M = np.full(V.shape, np.nan)
    cnt = np.zeros(len(P), int)
    for i, ix in enumerate(nb):
        ix = np.asarray(ix)
        if leave_self_out:
            ix = ix[ix != i]
        cnt[i] = len(ix)
        if len(ix) >= min_nb:
            M[i] = V[ix].mean(axis=0)
    return M, cnt


def morans_i(P, z, radius=25.0):
    """Moran's I with binary weights within ``radius`` (self excluded)."""
    tree = cKDTree(P)
    pairs = tree.query_pairs(radius, output_type="ndarray")
    if len(pairs) == 0:
        return np.nan
    zc = z - z.mean()
    den = (zc ** 2).sum()
    if den <= 0:
        return np.nan
    num = 2.0 * (zc[pairs[:, 0]] * zc[pairs[:, 1]]).sum()
    return float(len(z) / (2.0 * len(pairs)) * num / den)


def autocorr(P, V, bins=BINS_UM):
    """Vector autocorrelation about the mean per distance bin; NaN where a bin has fewer than 20 pairs."""
    tree = cKDTree(P)
    pairs = tree.query_pairs(bins[-1], output_type="ndarray")
    out = np.full(len(bins) - 1, np.nan)
    if len(pairs) == 0:
        return out
    Vc = V - V.mean(axis=0)
    den = (Vc ** 2).sum(axis=1).mean()
    if den <= 0:
        return out
    d = np.hypot(*(P[pairs[:, 0]] - P[pairs[:, 1]]).T)
    dot = (Vc[pairs[:, 0]] * Vc[pairs[:, 1]]).sum(axis=1)
    for k in range(len(bins) - 1):
        m = (d >= bins[k]) & (d < bins[k + 1])
        if m.sum() >= 20:
            out[k] = dot[m].mean() / den
    return out


def local_direction(P, V, radius=20.0, min_len=0.5, min_nb=5):
    """Mean over nuclei of the resultant length of the unit vectors of their neighbours (|v| >= ``min_len`` only)."""
    keep = np.hypot(*V.T) >= min_len
    if keep.sum() < min_nb + 1:
        return np.nan
    Pk, Vk = P[keep], V[keep]
    U = Vk / np.hypot(*Vk.T)[:, None]
    nb = cKDTree(Pk).query_ball_point(Pk, radius)
    R = [np.hypot(*U[[j for j in ix if j != i]].mean(axis=0)) for i, ix in enumerate(nb) if len(ix) - 1 >= min_nb]
    return float(np.mean(R)) if R else np.nan


@deprecated("register-nuclei stage 2")
def coherence_summary(P, V, radius=20.0, n_perm=199, seed=0):
    """All measures above for one region, with permutation null (mean over shuffles) and p-values (one-sided)."""
    P, V = np.asarray(P, float), np.asarray(V, float)
    rng = np.random.default_rng(seed)
    out = dict(n=int(len(P)), median_um=float(np.median(np.hypot(*V.T))), rms_um=float(np.sqrt((V ** 2).sum(axis=1).mean())))
    if len(P) < 30:
        return out
    M, _ = neighbour_mean(P, V, radius)
    ok = ~np.isnan(M[:, 0])
    e0 = (V[ok] ** 2).sum()
    out["loo_r2"] = float(1 - ((V[ok] - M[ok]) ** 2).sum() / max(e0, 1e-12))
    out["loo_rms_um"] = float(np.sqrt(((V[ok] - M[ok]) ** 2).sum(axis=1).mean()))
    out["coherent_um"] = float(np.median(np.hypot(*M[ok].T)))
    mi = lambda VV: 0.5 * (morans_i(P, VV[:, 0]) + morans_i(P, VV[:, 1]))
    ac = lambda VV: autocorr(P, VV)
    ld = lambda VV: local_direction(P, VV, radius)
    obs_mi, obs_ac, obs_ld = mi(V), ac(V), ld(V)
    null_mi, null_ac, null_ld = [], [], []
    for _ in range(n_perm):
        Vp = V[rng.permutation(len(V))]
        null_mi.append(mi(Vp)); null_ac.append(ac(Vp)); null_ld.append(ld(Vp))
    out["morans_i"], out["morans_i_null"] = float(obs_mi), float(np.nanmean(null_mi))
    out["morans_p"] = float((1 + np.sum(np.asarray(null_mi) >= obs_mi)) / (n_perm + 1))
    out["autocorr"], out["autocorr_null"] = obs_ac.tolist(), np.nanmean(null_ac, axis=0).tolist()
    out["local_dir"], out["local_dir_null"] = obs_ld, float(np.nanmean(null_ld))
    return out


def is_coherent(s, min_moran_p=0.01, min_c=0.4, min_r2=0.4, min_coherent_um=0.8):
    """A region holds a coherent smooth field if neighbours predict a substantial part of the displacement energy, the
    autocorrelation at 10-20 um is high, Moran's I is significant and the predictable part is at least ``min_coherent_um``."""
    try:
        return bool(s["morans_p"] <= min_moran_p and s["autocorr"][1] >= min_c and s["loo_r2"] >= min_r2
                    and s["coherent_um"] >= min_coherent_um)
    except (KeyError, TypeError):
        return False


@deprecated("register-nuclei stage 2")
def finer_bspline_cv(P, V, w, spacings=(20.0, 30.0, 45.0, 60.0, 90.0), lams=(0.3, 1.0), block_um=60.0, buffer_um=15.0,
                     k_folds=3, seed=0):
    """Does a finer B-spline remove more of the residual than a coarse one, on held-out blocks of THIS region?
    Fits the vectors (weights ``w``) with the P-spline of ``nucleusreg.fit_bspline`` without the blocks of a fold (and a
    ``buffer_um`` ring), scores the held-out nuclei by the length of (v - prediction) (no prediction = 0, i.e. the residual
    itself where no training nucleus lies within 2 control spacings). Returns a list of dicts and the error with no fit."""
    from . import nucleusreg as nr

    P = np.asarray(P, float)
    x, y = P[:, 0], P[:, 1]
    folds, (ub, fold_of) = nr.assign_blocks(x, y, block_um, 0.0, k_folds, seed)
    box = (x.min() - 1, y.min() - 1, x.max() + 1, y.max() + 1)
    base = float(np.median(np.hypot(*V.T)))
    rows = []
    for h in spacings:
        for lam in lams:
            errs = []
            for k in range(k_folds):
                held = set(ub[fold_of == k].tolist())
                ex = nr.near_blocks(x, y, block_um, buffer_um, held)
                tr, te = ~ex, folds == k
                if tr.sum() < 20 or te.sum() < 5:
                    continue
                lat, coef, _ = nr.fit_bspline(x[tr], y[tr], V[tr, 0], V[tr, 1], w[tr], box, h, lam, 2, 0.5)
                A = lat.design(x[te], y[te])
                near = nr._support(x[tr], y[tr], x[te], y[te], 2 * h)
                px, py = np.where(near, A @ coef[0], 0.0), np.where(near, A @ coef[1], 0.0)
                errs.append(np.hypot(V[te, 0] - px, V[te, 1] - py))
            if errs:
                rows.append(dict(spacing_um=h, lam=lam, held_out_median_um=float(np.median(np.concatenate(errs)))))
    return rows, base
