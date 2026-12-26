"""Registration of two images with the same kind of nuclear stain (DAPI vs DAPI, or hematoxylin vs hematoxylin).

affine (orientation search) -> coarse B-spline (100 um) -> fine B-spline (30 um). Both B-splines are fitted to the residual
vector of every nucleus (template matching under the preceding transform, ``fine.refine_stage2``) and checked on held-out
nuclei. The recipe of ``register-nuclei`` for a CODEX target; ``out/stage2`` is the input of ``export-final``.
"""
from __future__ import annotations

import logging
import time
from pathlib import Path

import numpy as np

from ..core.parallel import resolve_workers
from ..core.polygons import XENIUM_PX_UM
from ..core.record import write_json
from ..core.result import load_result
from .fine import refine_stage2
from .samples import affine_step

log = logging.getLogger("slidereg")

# Coarse B-spline: broad, smooth, regional residual field on the affine (100 um control spacing).
CODEX_STAGE1 = dict(spacing_um=100.0, lam=1.0, search_um=8.0, score_floor=0.5, clip_um=7.0, max_correction_um=8.0,
                    n_heldout=60_000, k_folds=3, exclusion_um=8.0, max_correction_p99_um=8.0)
# Fine B-spline: small and smooth on purpose (30 um control spacing, residuals above ``clip_um`` are not trusted).
CODEX_RESIDUAL = dict(spacing_um=30.0, lam=1.0, search_um=8.0, score_floor=0.5, clip_um=7.0, max_correction_um=8.0,
                      n_heldout=60_000, k_folds=3, exclusion_um=8.0, max_correction_p99_um=8.0)


def save_residual_field(res_prev, res_next, path):
    """The residual field alone: ``res_next``'s displacement minus ``res_prev``'s (um, on ``res_next``'s node grid)."""
    f1 = res_next.field
    f0 = res_prev.field.resampled(f1.spacing_um)
    np.savez_compressed(path, dx=(f1.dx - f0.dx).astype(np.float32), dy=(f1.dy - f0.dy).astype(np.float32),
                        spacing_um=f1.spacing_um, origin_um=np.asarray(f1.origin_um),
                        note="residual displacement (fixed-frame um) added to the preceding transform: T'(p) = T(p) + r(p)")
    return float(np.hypot(f1.dx - f0.dx, f1.dy - f0.dy).max())


def stage_qc_row(rep, name):
    """The QC of one residual stage in one dict (before = preceding transform, after = this stage; held-out nuclei)."""
    h, warp = rep["heldout"], rep["deformation"] or {}                          # no B-spline was fitted: nothing to report
    row = dict(stage=name, spacing_um=rep["params"]["spacing_um"], n_nuclei=rep["n_nuclei"], frac_reliable_matches=rep["frac_reliable"],
               added_displacement_um=warp.get("corr_um"), jacobian=warp.get("jac_stage2"), jacobian_before=warp.get("jac_stage1"),
               verdict=rep["verdict"], timings=rep["timings"])
    for k in ("all", "good_tiles", "bad_tiles"):
        if k in h:
            row[k] = dict(before=h[k]["stage1"], after=h[k]["stage2"])
    return row


def fit_two_bsplines(pair, base_dir, out_dir, workers=None, p1=None, p2=None, stage2=True, reuse=True):
    """affine (``base_dir``) -> coarse B-spline (``out_dir/stage1``) -> fine B-spline (``out_dir/stage2``, vectors recomputed
    after the coarse one). Every stage is a separate residual on the preceding transform: its dir holds the composed transform
    (``transform``), the residual field alone (``residual_field.npz``), the nucleus vectors, the held-out QC and the report.
    Writes ``out_dir/codex_two_stage.json``."""
    p1 = dict(CODEX_STAGE1, **(p1 or {}))
    p2 = dict(CODEX_RESIDUAL, **(p2 or {}))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    nw = resolve_workers(workers)
    T = {}
    prev = load_result(base_dir)
    stages = {}
    for name, par in [("stage1", p1)] + ([("stage2", p2)] if stage2 else []):
        sd = out / name
        t0 = time.time()
        res, rep = refine_stage2(prev, pair, sd, p2=par, workers=nw, reuse_vectors=reuse)
        T[name + "_s"] = time.time() - t0
        T[name + "_max_added_um"] = save_residual_field(prev, res, sd / "residual_field.npz")
        stages[name] = stage_qc_row(rep, name)
        prev = res
    rep = dict(final_transform=name, stages=stages, timings=T)
    write_json(out / "codex_two_stage.json", rep)
    return rep


def register_same_stain(pair, out_dir, geojson=None, in_px_um=XENIUM_PX_UM, workers=None, affine_dir=None, stage2=True, cache_dir=None,
                        reuse_measurements=True):
    """The whole recipe. ``geojson``: one affine per sample polygon, stitched, instead of one for the slide. ``out_dir/stage1``
    and ``out_dir/stage2`` hold the composed transforms. Returns (result, None, report)."""
    out = Path(out_dir)
    if not affine_dir:
        affine_dir = out / "affine"
        affine_step(pair, "dapi_affine", affine_dir, geojson, in_px_um, workers, cache_dir, reuse_measurements)
    rep = fit_two_bsplines(pair, affine_dir, out, workers, stage2=stage2, reuse=reuse_measurements)
    rep["modality"] = "codex"
    write_json(out / "nucleus_registration.json", rep)
    return load_result(out / ("stage2" if stage2 else "stage1")), None, rep
