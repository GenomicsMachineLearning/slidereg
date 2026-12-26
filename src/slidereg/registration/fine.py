"""The per-nucleus B-spline: one shift per nucleus, a B-spline fitted to all of them, a check on held-out nuclei.

Used on top of any transform. ``refine_stage2`` measures (``stage2_vectors``), fits (``stage2_fit``) and validates
(``stage2_qc``, ``stage2_verdict``) one such stage and writes it to a folder.
"""
from __future__ import annotations

import logging
import time
from pathlib import Path

import numpy as np

from ..core.record import load_table, plain, read_json, save_table, write_json
from ..core.result import has_result, load_result
from ..io.xenium import load_xenium_polygons
from ..qc.contrast import nuclear_contrast
from ..qc.windows import jacobian_at
from .bspline import MIN_POINTS, correction_for
from .matching import match_nuclei

log = logging.getLogger("slidereg")

# FROZEN on one H&E test slide (2026-10-08) and validated blind on two more; do not retune. See docs/methods/validation.md.
STAGE2 = dict(spacing_um=20.0, lam=0.3, search_um=14.0, score_floor=0.5, clip_um=13.0, max_correction_um=20.0,
              robust_iters=2, min_scale_um=0.5, penalty_order=2, exclusion_um=8.0, n_heldout=90_000, k_folds=3, seed=1,
              tile_um=250.0, good_tile_um=0.5, bad_tile_um=1.0, min_tile_nuclei=40,
              # pass criteria of the validation (relative / absolute changes on the held-out nuclei)
              min_tail_gain=0.10, max_good_shift_change_um=0.05, max_good_contrast_change=0.03, max_good_gt2_rise=0.005,
              min_jacobian=0.3, max_jac_bad_frac=0.001, max_correction_p99_um=15.0)


def stage2_vectors(res1, pair, p2=None, workers=None):
    """Residual shift of EVERY nucleus under the stage-1 transform (template matching within +-``search_um``,
    ``matching.match_nuclei``): the data of stage 2. ``keep`` marks the reliable vectors (NCC >=
    ``score_floor``, length < ``clip_um``); ``w0`` is their weight (score based, mean 1)."""
    p2 = dict(STAGE2, **(p2 or {}))
    f = match_nuclei(res1, pair, workers=workers, search_um=p2["search_um"])
    f["mag"] = np.hypot(f.dx_um, f.dy_um)
    d = f[["cell_id", "x_um", "y_um", "dx_um", "dy_um", "score", "mag"]].copy()
    d["keep"] = ((f.score >= p2["score_floor"]) & (f.mag < p2["clip_um"])).values
    w = np.where(d.keep, np.clip(d.score - (p2["score_floor"] - 0.1), 0.05, None), 0.0)
    d["w0"] = w / w[d.keep.values].mean() if d.keep.any() else w
    return d


def stage2_fit(res1, d, extent_um, p2=None, mask=None):
    """Stage-2 transform: ``res1`` plus a B-spline correction of ``spacing_um`` fitted to the reliable vectors
    (``mask``: only these rows), fading to zero between 1 and 2 control spacings from the nearest reliable vector."""
    p2 = dict(STAGE2, **(p2 or {}))
    box = (0.0, 0.0, float(extent_um[1]), float(extent_um[0]))
    tr = d.keep.values if mask is None else (d.keep.values & mask)
    return correction_for(res1, d, tr, box, p2["spacing_um"], p2["lam"], p2, extent_um)


def deformation_stats(res_a, res_b, d, max_points=300_000, seed=0):
    """How much does the stage-2 field warp? At the positions of the reliable vectors: the Jacobian determinant of both
    transforms (``jac_*``; 1 = area preserved, below ~0.3 = near fold-over) and the length of the displacement stage 2 adds
    (``corr_*`` um)."""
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


def stage2_qc(res1, d, pair, extent_um, p2=None, workers=None):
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

    p2 = dict(STAGE2, **(p2 or {}))
    rng = np.random.default_rng(p2["seed"])
    sub = rng.permutation(len(d))[:p2["n_heldout"]]
    hold = np.full(len(d), -1)
    hold[sub] = rng.integers(0, p2["k_folds"], len(sub))
    P = d[["x_um", "y_um"]].values
    tree = cKDTree(P)
    nuc = load_xenium_polygons(pair.nuclei_dir, "nucleus")
    m_img = pair.moving.full()
    contrast = lambda res, cell_ids: nuclear_contrast(res, pair.nuclei_dir, m_img, pair.moving.channel, n=len(cell_ids),
                                                      workers=workers, cell_ids=cell_ids)[["cell_id", "contrast"]]
    parts = []
    for k in range(p2["k_folds"]):
        near = np.zeros(len(d), bool)
        for ix in cKDTree(P[hold == k]).query_ball_tree(tree, p2["exclusion_um"]):
            near[ix] = True
        res_k, _, _ = stage2_fit(res1, d, extent_um, p2, mask=~near)
        df = match_nuclei(res_k, pair, workers=workers, nuclei=nuc[nuc.cell_id.isin(d.cell_id.values[hold == k])],
                          search_um=p2["search_um"])
        c = contrast(res_k, df.cell_id.values)
        df["shift2"] = np.hypot(df.dx_um, df.dy_um)
        parts.append(df.merge(c.rename(columns={"contrast": "contrast2"}), on="cell_id", how="left"))
        log.info("stage-2 QC fold %d: %d held-out nuclei", k, len(df))
    t = pd.concat(parts)[["cell_id", "x_um", "y_um", "score", "shift2", "contrast2"]].rename(columns={"score": "score2"})
    t = t.merge(d[["cell_id", "mag", "score"]].rename(columns={"mag": "shift1", "score": "score1"}), on="cell_id")
    c1 = contrast(res1, t.cell_id.values)
    t = t.merge(c1.rename(columns={"contrast": "contrast1"}), on="cell_id", how="left")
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


def refine_stage2(res1, pair, out_dir, p2=None, workers=None, reuse_vectors=True):
    """Stage 2: fit the frozen ``STAGE2`` B-spline to the per-nucleus residual vectors under ``res1`` (stage 1, left
    unchanged), save the stage-2 transform to ``out_dir/transform`` and the report to ``out_dir/stage2.json``; the
    held-out nucleus table is ``out_dir/stage2_heldout.parquet``. Returns (stage-2 result, report). With ``reuse_vectors``,
    what an earlier run finished here is used again if it was measured under the same transform. With fewer than
    ``bspline.MIN_POINTS`` reliable vectors ``res1`` is delivered as it is."""
    p2 = dict(STAGE2, **(p2 or {}))
    out, report = Path(out_dir), Path(out_dir) / "stage2.json"
    out.mkdir(parents=True, exist_ok=True)
    measured_with = {k: p2[k] for k in ("search_um", "score_floor", "clip_um")}
    inputs = plain(dict(pair.identity(), transform=res1.fingerprint(), params=p2))
    old = read_json(report)
    if reuse_vectors and old and has_result(out) and {**inputs, "params": old["params"], **old.get("inputs", {})} == inputs:
        log.info("using the finished stage in %s again", out)
        return load_result(out), old
    report.unlink(missing_ok=True)                                              # written last: it marks the stage as finished
    t0 = time.time()
    vectors = out / "vectors.parquet"
    d = load_table(vectors, dict(inputs, params=measured_with)) if reuse_vectors else None
    if d is None:
        d = stage2_vectors(res1, pair, p2, workers)
        save_table(vectors, d, dict(inputs, params=measured_with))
    n = int(d.keep.sum())
    log.info("stage 2: %d nuclei, %.1f%% reliable", len(d), 100 * n / max(len(d), 1))
    if n < MIN_POINTS:
        log.warning("only %d nuclei were found again: no B-spline is fitted, the transform before it is kept", n)
        res1.save(out)
        rep = dict(params=p2, n_nuclei=int(len(d)), frac_reliable=n / max(len(d), 1), heldout={}, deformation=None, inputs=inputs,
                   verdict=dict(passed=False, checks=dict(enough_nuclei=False)), timings=dict(vectors_fit_s=time.time() - t0, qc_s=0.0))
        write_json(report, rep)
        return res1, rep
    extent = res1.fixed_extent_um
    res2, _, _ = stage2_fit(res1, d, extent, p2)
    res2.preset = res1.preset + "+stage2"
    res2.refinement = dict(res1.refinement, stage2=dict(p2, n_vectors=int(d.keep.sum())))
    res2.save(out)
    deform = deformation_stats(res1, res2, d)
    t1 = time.time()
    tab, summ = stage2_qc(res1, d, pair, extent, p2, workers)
    tab.to_parquet(out / "stage2_heldout.parquet")
    rep = dict(params=p2, n_nuclei=int(len(d)), frac_reliable=float(d.keep.mean()), heldout=summ, deformation=deform,
               verdict=stage2_verdict(summ, deform, p2), timings=dict(vectors_fit_s=t1 - t0, qc_s=time.time() - t1), inputs=inputs)
    write_json(report, rep)
    return res2, rep
