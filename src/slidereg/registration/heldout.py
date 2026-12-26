"""Spatially blocked validation of the first B-spline: which nuclei may judge which fit.

The slide is cut into ``block_um`` squares. ``holdout_frac`` of them are a **permanent holdout** (never used for fitting, for
choosing hyper-parameters or for any decision); the others are dealt into ``k_folds``. For every fold the correction is
refitted WITHOUT the anchors in the fold's blocks and in the holdout blocks, nor within ``buffer_um`` of them (so no fit patch
touches a QC nucleus), and the nuclei of the fold's blocks are checked with that fit. The permanent holdout is checked with
the delivered transform, which was fitted without it. A nucleus' pass flag comes from the inside-vs-ring contrast of its outline
on the moving image (a signal the fit did not use); the shift measured by the per-nucleus matcher is reported next to it as a
diagnostic.
"""
from __future__ import annotations

import copy
import logging

import numpy as np

from ..io.xenium import load_xenium_polygons
from ..qc.contrast import nuclear_contrast
from .bspline import NODE_UM, fit_bspline, has_support
from .matching import match_nuclei

log = logging.getLogger("slidereg")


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
                near = has_support(d.x_um.values[tr], d.y_um.values[tr], d.x_um.values[te], d.y_um.values[te], 2 * h)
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


def shifted(res, dx, dy):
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


def cross_fit_qc(res0, results_by_fold, delivered, nuc_ids, nuc_cen, fold_nuc, pair, support_dist, p, max_nuclei=100_000,
                 null_um=8.0, matcher=True, workers=None):
    """Per-nucleus QC table on nuclei that took no part in the fit of the transform used for them.

    ``results_by_fold``: {k: result fitted without fold k (and the holdout)}; ``delivered``: the transform fitted
    without the permanent holdout; ``fold_nuc``: the fold (-1 = holdout) of every nucleus in ``nuc_ids``. Returns a
    DataFrame cell_id, x_um, y_um, fold, group ('crossfit'|'holdout'), contrast_before (affine), contrast_after,
    null floor flags, shift_um (matcher diagnostic, NaN near block borders), reliable_support, passed."""
    import pandas as pd

    rng = np.random.default_rng(p["seed"] + 1)
    sel = np.sort(rng.permutation(len(nuc_ids))[:max_nuclei])
    ids, cen, fold = nuc_ids[sel], nuc_cen[sel], fold_nuc[sel]
    m_img = pair.moving.full()
    contrast = lambda res, cell_ids, kw: nuclear_contrast(res, pair.nuclei_dir, m_img, pair.moving.channel, cell_ids=cell_ids, **kw)
    parts = []
    for k in sorted(set(fold.tolist())):
        m = fold == k
        r_after = delivered if k == -1 else results_by_fold[k]
        kw = dict(n=int(m.sum()), seed=0, workers=workers)
        ca = contrast(r_after, ids[m], kw)
        cb = contrast(res0, ids[m], kw)
        nulls = [contrast(shifted(r_after, null_um * np.cos(a), null_um * np.sin(a)),
                          ids[m][:max(2000, int(m.sum()) // 20)], dict(kw, n=2000))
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
        tab = _add_matcher_shift(tab, results_by_fold, delivered, pair, p, workers)
    return tab


def _add_matcher_shift(tab, results_by_fold, delivered, pair, p, workers):
    """Diagnostic: the per-nucleus matcher's residual shift under the composite of the cross-fitted fields."""
    ub, fold_of = p["_blocks"]
    lut = dict(zip(ub.tolist(), fold_of.tolist()))

    def fold_of_node(X, Y):
        key = (X // p["block_um"]).astype(np.int64) * 100_000 + (Y // p["block_um"]).astype(np.int64)
        return np.vectorize(lambda k: lut.get(int(k), -1))(key)

    comp = composite_result({**results_by_fold, -1: delivered}, fold_of_node)
    nuc = load_xenium_polygons(pair.nuclei_dir, "nucleus")
    nuc = nuc[nuc.cell_id.isin(tab.cell_id.values)]
    df = match_nuclei(comp, pair, workers=workers, nuclei=nuc)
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
