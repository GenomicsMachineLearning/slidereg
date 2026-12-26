"""Registration of two images with different nuclear stains: hematoxylin (H&E) against DAPI.

A mutual-information B-spline is unreliable at nucleus scale for H&E vs DAPI, so both B-splines are **fitted to image offsets
measured on patches and nuclei** of the fixed image:

 1. ``affine``   per sample (or the whole slide) with the ``he_dapi_affine`` preset: similarity -> affine, silhouette
                 pre-alignment, global sub-pixel shift;
 2. ``match``    anchors = one nucleus per ``anchor_um`` square (with at least ``min_nuclei`` nuclei in the patch); the DAPI
                 patch (``patch_um``) centred on it is phase-correlated with the hematoxylin pulled through the affine
                 (``qc.windows.fine_patch_qc``): one offset (dx, dy), an NCC as registered and an NCC after applying the offset;
 3. ``filter``   hard: too few nuclei, NCC after the shift below ``ncc_floor``, offset above ``clip_um``;
                 soft: robust (Tukey) weights from the residual to the smooth fit of the neighbouring offsets;
 4. ``fit``      a penalised cubic B-spline displacement correction (``bspline``), control spacing and penalty chosen by
                 spatially blocked cross-validation; where no reliable anchor lies within one control spacing the correction
                 fades out to the affine (those cells are flagged);
 5. ``qc``       independent per-nucleus check on nuclei that took no part in the fit (``heldout``);
 6. ``stage 2``  a 20 um B-spline fitted to the shift of every nucleus (``fine``).
"""
from __future__ import annotations

import copy
import logging
import time
from pathlib import Path

from ..core.parallel import resolve_workers
from ..core.polygons import XENIUM_PX_UM
from ..core.record import load_table, save_table, write_json
from ..core.result import load_result
from .anchors import filter_offsets, measure_anchors, nucleus_centroids, select_anchors
from .bspline import MIN_POINTS, NODE_UM, correction_for
from .fine import refine_stage2
from .heldout import assign_blocks, choose_hyperparameters, cross_fit_qc, flag_unreliable_regions, near_blocks, summarise_qc
from .samples import affine_step

log = logging.getLogger("slidereg")

DEFAULTS = dict(anchor_um=20.0, patch_um=40.0, min_nuclei=3, ncc_floor=0.5, clip_um=8.0, max_correction_um=15.0,
                penalty_order=2,
                spacings_um=(30.0, 45.0, 60.0, 90.0, 120.0, 180.0), lams=(0.3, 1.0, 3.0), robust_iters=2, min_scale_um=0.5,
                block_um=120.0, buffer_um=40.0, k_folds=4, holdout_frac=0.1, seed=0)
MIN_RELIABLE = 0.2          # a smaller share of reliable anchor offsets is reported as a failed affine step


def register_cross_stain(pair, out_dir, geojson=None, in_px_um=XENIUM_PX_UM, workers=None, affine_dir=None, stage2=True, cache_dir=None,
                         refit_all=False, qc_max_nuclei=100_000, matcher_diagnostic=True, reuse_measurements=True, **params):
    """The whole recipe. ``geojson``: one affine per sample polygon, stitched, instead of one for the slide. ``affine_dir``:
    reuse the output of an earlier affine step. ``refit_all``: deliver a fit that also uses the permanent holdout (which then
    describes the transform before that refit). ``params`` override ``DEFAULTS``. Returns (result, QC table, report)."""
    out = Path(out_dir)
    p = dict(DEFAULTS, **params)
    nw = resolve_workers(workers)
    cache_dir = Path(cache_dir) if cache_dir else out / "cache"
    timings = {}

    # 1. affine -------------------------------------------------------------------------------------------------
    t0 = time.time()
    res0 = load_result(affine_dir) if affine_dir else affine_step(pair, "he_dapi_affine", out / "affine", geojson, in_px_um, nw, cache_dir,
                                                                  reuse_measurements)
    timings["affine_s"] = time.time() - t0
    inputs = dict(pair.identity(), transform=res0.fingerprint(), **{k: p[k] for k in ("anchor_um", "patch_um", "min_nuclei")})
    extent = res0.fixed_extent_um
    if res0.field.spacing_um > NODE_UM + 1e-9:
        res0 = copy.deepcopy(res0)
        res0.field = res0.field.resampled(NODE_UM)

    # 2. cell-centred patch offsets -----------------------------------------------------------------------------
    t0 = time.time()
    ids, cen = nucleus_centroids(pair.nuclei_dir)
    anchors = select_anchors(ids, cen, p["anchor_um"], p["patch_um"], p["min_nuclei"])
    log.info("%d anchors from %d nuclei", len(anchors), len(ids))
    measured = out / "anchors_measured.parquet"
    d = load_table(measured, inputs) if reuse_measurements else None
    if d is None:
        d = measure_anchors(res0, anchors, pair, p["patch_um"], nw)
        save_table(measured, d, inputs)
    else:
        log.info("using the %d measured anchors in %s again", len(d), measured)
    timings["match_s"] = time.time() - t0

    # 3. reliability filter -------------------------------------------------------------------------------------
    d = filter_offsets(d, p["ncc_floor"], p["clip_um"], p["min_nuclei"])
    log.info("%d of %d anchor offsets are reliable (%.0f%%)", int(d.keep.sum()), len(d), 100 * d.keep.mean())
    if d.keep.mean() < MIN_RELIABLE:
        log.warning("hardly any anchor offset is reliable (good slides: 65 to 98%). Most likely the affine step found a wrong "
                    "position, or the two images show different tissue")
    if d.keep.sum() < MIN_POINTS:
        return _affine_only(pair, out, res0, d, p, timings, stage2, nw)
    folds_a, blocks = assign_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["holdout_frac"], p["k_folds"],
                                    p["seed"])
    ub, fold_of = blocks
    held_out = lambda fold: near_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["buffer_um"],
                                        set(ub[(fold_of == fold) | (fold_of == -1)].tolist()))
    train = [d.keep.values & ~held_out(kf) for kf in range(p["k_folds"])]
    if min(t.sum() for t in train) < MIN_POINTS:
        return _affine_only(pair, out, res0, d, p, timings, stage2, nw)
    folds_n, _ = assign_blocks(cen[:, 0], cen[:, 1], p["block_um"], p["holdout_frac"], p["k_folds"], p["seed"])
    p["_blocks"] = blocks
    d["fold"] = folds_a

    # 4. B-spline fit -------------------------------------------------------------------------------------------
    t0 = time.time()
    k = d.keep.values
    box = (0.0, 0.0, float(extent[1]), float(extent[0]))
    (h, lam), cv_table = choose_hyperparameters(d, box, folds_a, blocks, p)
    p["h_chosen"] = h
    hold_keys = set(ub[fold_of == -1].tolist())
    ex_hold = near_blocks(d.x_um.values, d.y_um.values, p["block_um"], p["buffer_um"], hold_keys)
    delivered, info, dist = correction_for(res0, d, k & ~ex_hold, box, h, lam, p, extent)
    log.info("B-spline: control spacing %.0f um, lambda %.2g; %d offsets used", h, lam, info["n_fit"])
    by_fold = {kf: correction_for(res0, d, t, box, h, lam, p, extent)[0] for kf, t in enumerate(train)}
    timings["fit_s"] = time.time() - t0

    # 5. cell-level QC ------------------------------------------------------------------------------------------
    t0 = time.time()
    tab = cross_fit_qc(res0, by_fold, delivered, ids, cen, folds_n, pair, dist, p, qc_max_nuclei, matcher=matcher_diagnostic,
                       workers=nw)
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
        _, rep["stage2"] = refine_stage2(final, pair, out / "stage2", workers=nw, reuse_vectors=reuse_measurements)
    write_json(out / "nucleus_registration.json", rep)
    return final, tab, rep


def _affine_only(pair, out, res0, d, p, timings, stage2, workers):
    """The images share too few nuclei for a B-spline: the affine is delivered as it is, and the report says so."""
    log.warning("only %d reliable offsets, too few for this step: no B-spline is fitted, the affine is kept", int(d.keep.sum()))
    res0.preset = "he_dapi_affine"
    res0.save(out)
    d.to_parquet(out / "anchors.parquet")
    rep = dict(params=p, chosen=None, cv=[], n_anchors=int(len(d)), n_reliable=int(d.keep.sum()), qc={}, timings=timings)
    if stage2:
        _, rep["stage2"] = refine_stage2(res0, pair, out / "stage2", workers=workers)
    write_json(out / "nucleus_registration.json", rep)
    return res0, None, rep
