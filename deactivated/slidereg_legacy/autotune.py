"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use register-nuclei (H&E) or register --preset xenium_codex + codex-residual (CODEX).

Choose registration settings from the data, scored on nuclei at full resolution.

Candidate settings (registration resolution x final B-spline grid) are each run, scored on a fixed set
of tune windows, and the best is kept; then the local image-feedback correction (whose own smoothing
scale is chosen by cross-validation) is applied to it, and the final result is compared with the
pre-correction one two ways: on a spatially held-out half of the grid windows (conservative) and on random
windows (optimistic: they overlap the windows the correction was fitted on).

What it cannot do: a more flexible B-spline is not automatically better. On H&E-to-Xenium (different
stains) grids finer than ~125 um made the nuclear alignment worse, because the intensity metric is
unreliable at that scale; the candidates therefore stay coarse by default, and the local correction
supplies the nucleus-scale flexibility.
"""
from __future__ import annotations

from ._deprecated import deprecated

import copy
import itertools
import json
import logging
import time
from pathlib import Path

import numpy as np

from .loaders import load_level
from .presets import get_preset
from .qc import fine_summary, jacobian_at, refine_translation, run_fine_qc
from .register import register

log = logging.getLogger("slidereg")


def _objective(df, clip_um=10.0):
    """Mean of the shift, clipped at ``clip_um``: every window counts, a few wild windows cannot
    dominate, and large errors are penalised in proportion."""
    return float(np.minimum(df.shift_um.values, clip_um).mean())


@deprecated("register-nuclei (H&E) or register --preset xenium_codex + codex-residual (CODEX)")
def autotune(fixed_path, moving_path, preset="he_dapi", out_dir=None, targets_um=(1.7, 0.85),
             grids_um=(250.0, 125.0), n_windows=500, local=True, fixed_kind=None, moving_kind=None,
             fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None,
             moving_pixel_size_um=None, cache_dir=None, workers=None, min_jacobian=0.5):
    """Run the candidates, return ``(best_result, trials DataFrame, summary dict)``.

    Candidates: every combination of ``targets_um`` (registration pixel size) and ``grids_um`` (final
    B-spline control-point spacing; ignored for presets without a B-spline stage).
    """
    import pandas as pd

    pre = get_preset(preset)
    fch = fixed_channel if fixed_channel is not None else pre.fixed_channel
    mch = moving_channel if moving_channel is not None else pre.moving_channel
    out_dir = Path(out_dir) if out_dir else None
    if cache_dir is None and out_dir:
        cache_dir = out_dir / "cache"
    has_bs = any(s.kind == "bspline" for s in pre.stages)
    grids = grids_um if has_bs else (None,)
    qc_kw = dict(fixed_kind=fixed_kind, moving_kind=moving_kind,
                 fixed_pixel_size_um=fixed_pixel_size_um,
                 moving_pixel_size_um=moving_pixel_size_um, workers=workers)
    rows, results = [], {}
    levels = {}
    for tgt, grid in itertools.product(targets_um, grids):
        t0 = time.time()
        if tgt not in levels:
            levels[tgt] = (
                load_level(fixed_path, fixed_kind, tgt, fch, fixed_pixel_size_um,
                           cache_dir=cache_dir, workers=workers),
                load_level(moving_path, moving_kind, tgt, mch, moving_pixel_size_um,
                           cache_dir=cache_dir, workers=workers))
        stages = copy.deepcopy(pre.stages)
        for s in stages:
            if s.kind == "bspline" and grid is not None:
                s.grid_um = float(grid)
        res = register(*levels[tgt], pre, stages=stages, qc=False)
        if pre.refine:
            res = refine_translation(res, fixed_path, moving_path, fch, mch, fixed_kind,
                                     moving_kind, fixed_pixel_size_um, moving_pixel_size_um,
                                     workers=workers)
        d = run_fine_qc(res, fixed_path, moving_path, fch, mch, n=n_windows, seed=0, **{
            k: v for k, v in qc_kw.items() if k not in ("workers",)}, workers=workers)
        jm = float(jacobian_at(res.field, d.x_um.values, d.y_um.values).min())
        row = dict(target_um=tgt, grid_um=grid, objective=_objective(d), jacobian_min=jm,
                   seconds=round(time.time() - t0), **fine_summary(d))
        rows.append(row)
        results[(tgt, grid)] = res
        log.info("autotune trial target %.2f um, grid %s um: objective %.3f um, median %.2f, "
                 ">2um %.3f, jacobian min %.2f", tgt, grid, row["objective"], row["median_um"],
                 row["frac_gt2um"], jm)
    trials = pd.DataFrame(rows)
    ok = trials[trials.jacobian_min >= min_jacobian]
    if ok.empty:
        raise RuntimeError("every candidate folded the transform (Jacobian < %.2f)" % min_jacobian)
    best_row = ok.loc[ok.objective.idxmin()]
    key = (best_row.target_um, None if pd.isna(best_row.grid_um) else best_row.grid_um)
    best = results[key]
    summary = dict(best=dict(target_um=float(best_row.target_um),
                             grid_um=None if key[1] is None else float(key[1])),
                   trials=rows, objective="mean shift clipped at 10 um, on %d tune windows"
                   % n_windows)
    if local:
        from .localrefine import refine_local, validate_holdout

        # same-windows numbers (random windows overlap the windows the correction was fitted on:
        # optimistic) and the conservative spatially held-out estimate
        before = run_fine_qc(best, fixed_path, moving_path, fch, mch, n=n_windows, seed=1,
                             **qc_kw)
        holdout = validate_holdout(best, fixed_path, moving_path, fch, mch, fixed_kind,
                                   moving_kind, fixed_pixel_size_um, moving_pixel_size_um,
                                   workers=workers)
        best = refine_local(best, fixed_path, moving_path, fch, mch, fixed_kind, moving_kind,
                            fixed_pixel_size_um, moving_pixel_size_um, workers=workers)
        after = run_fine_qc(best, fixed_path, moving_path, fch, mch, n=n_windows, seed=1, **qc_kw)
        summary["validation"] = dict(
            spatial_holdout=dict(
                note=("fit on half of the grid windows, scored on the other half (>= 20 um from "
                      "every fitting window): the conservative estimate"), stages=holdout),
            random_windows=dict(
                note=("random windows at new positions that still overlap the fitting windows: "
                      "optimistic"), before_local=fine_summary(before),
                after_local=fine_summary(after)),
            local_iterations=best.refinement.get("local", []))
        log.info("autotune held-out validation: %s", [
            (h["stage"], round(h["median_um"], 3), round(h["frac_gt1um"], 3)) for h in holdout])
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        trials.to_csv(out_dir / "autotune_trials.csv", index=False)
        (out_dir / "autotune_summary.json").write_text(json.dumps(summary, indent=1, default=float))
        best.save(out_dir / "best")
        import yaml

        (out_dir / "best_config.yaml").write_text(yaml.safe_dump(dict(
            preset=pre.name, target_um=summary["best"]["target_um"],
            stages=[s.to_dict() for s in best_stages(pre, summary["best"]["grid_um"])])))
    return best, trials, summary


@deprecated("register-nuclei (H&E) or register --preset xenium_codex + codex-residual (CODEX)")
def best_stages(pre, grid_um):
    stages = copy.deepcopy(pre.stages)
    for s in stages:
        if s.kind == "bspline" and grid_um is not None:
            s.grid_um = float(grid_um)
    return stages
