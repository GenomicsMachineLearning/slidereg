"""Local image-feedback refinement: correct what the registration leaves, measured on nuclei.

A B-spline fitted by mutual information at ~1 um/px cannot resolve the remaining 1-10 um local
deformation between two stains (making the grid finer made H&E-to-Xenium results *worse*: the
metric is not reliable at nucleus scale). This step measures the residual shift directly on a regular
grid of windows at full resolution (the same phase-correlation measurement ``slidereg qc`` reports),
fits a smooth, robust correction field, and folds it into the transform. It repeats once or twice.

The amount of smoothing is chosen automatically by cross-validation: the windows are split like a
checkerboard, the field is fitted on one half for each candidate smoothing scale and its prediction is
scored on the other half; the scale with the smallest held-out error wins, and nothing is applied if
no scale beats "no correction" by ``min_gain``.
"""
from __future__ import annotations

from ._deprecated import deprecated

import copy
import logging

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from .loaders import open_pyramid
from .qc import fine_patch_qc, jacobian_at
from .register import RegistrationResult

log = logging.getLogger("slidereg")


def _grid_centres(f_levels, fixed_channel, extent_um, spacing_um):
    """Centres of a regular grid (spacing ``spacing_um``) that fall on tissue of the fixed image.
    Returns (centres (N, 2) um, (ny, nx) grid shape, boolean tissue mask on the grid)."""
    from skimage.filters import threshold_otsu

    coarse = min(f_levels, key=lambda im: abs(np.log(im.px_um / 6.8)))
    a = gaussian_filter(coarse.read(fixed_channel).astype(np.float32), 1.5)
    mask = a > threshold_otsu(a) * 0.5
    ny, nx = int(extent_um[0] // spacing_um), int(extent_um[1] // spacing_um)
    gy, gx = np.mgrid[0:ny, 0:nx]
    cx, cy = (gx + .5) * spacing_um, (gy + .5) * spacing_um
    iy = np.clip((cy / coarse.px_um).astype(int), 0, mask.shape[0] - 1)
    ix = np.clip((cx / coarse.px_um).astype(int), 0, mask.shape[1] - 1)
    on = mask[iy, ix]
    return np.column_stack([cx[on], cy[on]]), (ny, nx), on


def _weights(d, ncc_floor, clip_um, weight_by="registered", aligned_floor=0.5):
    """Per-window weight. ``registered``: max(ncc - ncc_floor, 0) with the NCC of the window as
    registered (low for any misaligned window, so it silences exactly the windows that need the most
    correction). ``aligned``: max(ncc_aligned - aligned_floor, 0) with the NCC after applying the
    measured shift (high = a real, measurable misalignment; low = nothing shared to measure).
    Windows measuring a shift larger than ``clip_um`` get weight 0."""
    if weight_by == "aligned":
        w = np.clip(np.nan_to_num(d.ncc_aligned.values, nan=0.0) - aligned_floor, 0, None)
    else:
        w = np.clip(d.ncc.values - ncc_floor, 0, None)
    return w * (d.shift_um.values < clip_um)


def _splat(d, shape, spacing_um, ncc_floor, clip_um, keep=None, weight_by="registered",
           aligned_floor=0.5):
    """Weighted sums of window shifts on the grid: (sum w*dy, sum w*dx, sum w) per cell.
    Weights = max(ncc - ncc_floor, 0); windows whose shift exceeds ``clip_um`` get weight 0 (a
    window that far off is nearly always a content mismatch, not a deformation)."""
    ny, nx = shape
    jj = np.clip((d.y_um.values / spacing_um - .5).round().astype(int), 0, ny - 1)
    ii = np.clip((d.x_um.values / spacing_um - .5).round().astype(int), 0, nx - 1)
    w = _weights(d, ncc_floor, clip_um, weight_by, aligned_floor)
    if keep is not None:
        w = w * keep
    sy, sx, sw = (np.zeros(shape) for _ in range(3))
    np.add.at(sy, (jj, ii), w * d.dy_um.values)
    np.add.at(sx, (jj, ii), w * d.dx_um.values)
    np.add.at(sw, (jj, ii), w)
    return sy, sx, sw, jj, ii, w


def _smooth(sy, sx, sw, sigma_cells, evidence=0.15):
    """Normalised convolution; the correction fades out where there is little evidence."""
    ny_, nx_, den = (gaussian_filter(a, sigma_cells, mode="constant") for a in (sy, sx, sw))
    ok = den > 1e-3
    cy = np.where(ok, ny_ / np.maximum(den, 1e-9), 0.0)
    cx = np.where(ok, nx_ / np.maximum(den, 1e-9), 0.0)
    fade = np.clip(den / evidence, 0, 1)
    return cx * fade, cy * fade


def _cv_error(d, shape, spacing_um, sigma_cells, ncc_floor, clip_um, fold_by="checkerboard",
              weight_by="registered", aligned_floor=0.5):
    """Held-out error of the smoothed field (two folds) and of 'no correction'. The folds are a
    checkerboard of grid cells, or ``fold_by='column'`` (column parity) when the windows are
    themselves a checkerboard half (then every window has the same checkerboard parity)."""
    jj = np.clip((d.y_um.values / spacing_um - .5).round().astype(int), 0, shape[0] - 1)
    ii = np.clip((d.x_um.values / spacing_um - .5).round().astype(int), 0, shape[1] - 1)
    fold = (ii % 2) if fold_by == "column" else (ii + jj) % 2
    w_all = _weights(d, ncc_floor, clip_um, weight_by, aligned_floor)
    err_fit = err_none = wsum = 0.0
    for test in (0, 1):
        train = fold != test
        sy, sx, sw, *_ = _splat(d, shape, spacing_um, ncc_floor, clip_um, keep=train.astype(float),
                                weight_by=weight_by, aligned_floor=aligned_floor)
        cx, cy = _smooth(sy, sx, sw, sigma_cells)
        sel = (fold == test) & (w_all > 0)
        px, py = cx[jj[sel], ii[sel]], cy[jj[sel], ii[sel]]
        rx, ry = d.dx_um.values[sel] - px, d.dy_um.values[sel] - py
        w = w_all[sel]
        err_fit += float((w * np.minimum(np.hypot(rx, ry), clip_um)).sum())
        err_none += float((w * np.minimum(d.shift_um.values[sel], clip_um)).sum())
        wsum += float(w.sum())
    return err_fit / max(wsum, 1e-9), err_none / max(wsum, 1e-9)


def _apply(res: RegistrationResult, cx, cy, spacing_um, max_correction_um):
    """T'(p) = T(p - s(p)): D' = D - s, with s interpolated from the window grid onto the field."""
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


DEFAULT_SIGMAS = (40.0, 60.0, 80.0, 120.0, 200.0, 300.0)


@deprecated("register-nuclei (nucleus-level stage 1 + stage 2)")
def multiscale_schedule(coarse=(60.0, 80.0), fine=(40.0, 40.0), finer=(30.0, 30.0)):
    """The stages of a finer local correction: the usual 60 um windows on an 80 um grid, then 40 um windows
    on a 40 um grid, then 30 um windows on a 30 um grid, each with smoothing scales matched to its grid and
    its own cross-validation (windows never overlap, so the folds stay independent)."""
    return [dict(win_um=coarse[0], spacing_um=coarse[1], sigmas_um=(60.0, 80.0, 120.0, 200.0), iterations=1),
            dict(win_um=fine[0], spacing_um=fine[1], sigmas_um=(20.0, 30.0, 40.0, 60.0, 90.0), iterations=2),
            dict(win_um=finer[0], spacing_um=finer[1], sigmas_um=(15.0, 20.0, 30.0, 45.0, 70.0), iterations=2)]


def _stage_list(schedule, win_um, spacing_um, sigmas_um, iterations):
    return [dict(s) for s in schedule] if schedule else [dict(win_um=win_um, spacing_um=spacing_um,
                                                              sigmas_um=sigmas_um, iterations=iterations)]


@deprecated("register-nuclei (nucleus-level stage 1 + stage 2)")
def refine_local(res: RegistrationResult, fixed_path, moving_path, fixed_channel, moving_channel,
                 fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None,
                 moving_pixel_size_um=None, win_um=60.0, spacing_um=80.0,
                 sigmas_um=DEFAULT_SIGMAS, iterations=2, ncc_floor=0.3,
                 clip_um=6.0, max_correction_um=8.0, min_gain=0.05, workers=None,
                 weight_by="registered", aligned_floor=0.5, quality_mask=None, min_good_frac=0.5,
                 cell_mask=None, cell_mask_he=True, schedule=None, field_spacing_um=None, min_cell_frac=0.05):
    """Correct the local residual shift measured on nuclei (see the module docstring).

    win_um / spacing_um: size and spacing of the measurement windows (spacing >= size, so windows
        do not overlap). sigmas_um: candidate smoothing scales; the best is chosen by cross-
        validation each iteration. ncc_floor: windows with a lower correlation carry no weight.
        clip_um: windows measuring a larger shift are treated as content mismatches. min_gain:
        required relative reduction of the held-out error, else the iteration is skipped.
        quality_mask: a ``slidereg.masking.QualityMask``; windows with less than ``min_good_frac`` of their
        area inside the good region are not measured.
    cell_mask: a ``slidereg.cellmask.CellMask``: measure on the cell-structure images (both windows
        multiplied by the cell mask; the moving one only if ``cell_mask_he``); windows with less than
        ``min_cell_frac`` of cells are not measured.
    schedule: a list of stages (dicts with win_um, spacing_um, sigmas_um, iterations and optionally clip_um,
        max_correction_um) run one after the other, each on the result of the previous one, for a **finer
        correction**: see ``multiscale_schedule``. ``field_spacing_um``: node spacing of the transform before the
        correction (default: with a schedule, half the finest window spacing, at most the current one; the
        20 um nodes of a transform cannot follow a 25 um structure).
    Returns a new ``RegistrationResult``; ``refinement['local']`` lists what each iteration did.
    """
    stages = _stage_list(schedule, win_um, spacing_um, sigmas_um, iterations)
    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    f_img = min(f_levels, key=lambda im: abs(np.log(im.px_um / 0.425)))
    f_img.calibrate()
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    out, history = res, []
    if schedule or field_spacing_um:
        fs = field_spacing_um or min(res.field.spacing_um, min(s["spacing_um"] for s in stages) / 2)
        if fs < out.field.spacing_um - 1e-9:
            out = copy.deepcopy(out)
            out.field = out.field.resampled(fs)
            log.info("local refinement: transform field resampled to %.0f um nodes", fs)
    for si, st in enumerate(stages):
        win, sp, sigmas = st["win_um"], st["spacing_um"], st["sigmas_um"]
        s_clip, s_max = st.get("clip_um", clip_um), st.get("max_correction_um", max_correction_um)
        centres, shape, _ = _grid_centres(f_levels, fixed_channel, res.fixed_extent_um, sp)
        if quality_mask is not None:
            n_all = len(centres)
            centres = centres[quality_mask.frac_in_window(centres[:, 0], centres[:, 1], win) >= min_good_frac]
            log.info("local refinement: %d of %d windows are inside the quality mask", len(centres), n_all)
        log.info("local refinement%s: %d windows of %.0f um on a %.0f um grid",
                 f" stage {si + 1}/{len(stages)}" if len(stages) > 1 else "", len(centres), win, sp)
        for it in range(1, st.get("iterations", 1) + 1):
            d = fine_patch_qc(out, f_img, fixed_channel, m_img, moving_channel, centres, win_um=win,
                              workers=workers, cell_mask=cell_mask, cell_mask_he=cell_mask_he,
                              min_cell_frac=min_cell_frac)
            d = d[d.content > 0.05].reset_index(drop=True)
            cv = {s: _cv_error(d, shape, sp, s / sp, ncc_floor, s_clip, weight_by=weight_by,
                               aligned_floor=aligned_floor) for s in sigmas}
            best = min(cv, key=lambda s: cv[s][0])
            err_fit, err_none = cv[best]
            info = dict(stage=si + 1, iteration=it, win_um=win, spacing_um=sp, n_windows=len(d), sigma_um=best,
                        cv_error_um=err_fit, cv_error_uncorrected_um=err_none,
                        cv_by_sigma={str(k): v[0] for k, v in cv.items()}, applied=False)
            if err_fit > (1 - min_gain) * err_none:
                log.info("local refinement stage %d iteration %d: no smoothing scale beats 'no correction' "
                         "(%.3f vs %.3f um held out); next stage", si + 1, it, err_fit, err_none)
                history.append(info)
                break
            sy, sx, sw, *_ = _splat(d, shape, sp, ncc_floor, s_clip, weight_by=weight_by,
                                    aligned_floor=aligned_floor)
            cx, cy = _smooth(sy, sx, sw, best / sp)
            cand = _apply(out, cx, cy, sp, s_max)
            jmin = float(jacobian_at(cand.field, centres[:, 0], centres[:, 1]).min())
            if jmin < 0.5:
                log.warning("local refinement stage %d iteration %d would fold the transform (Jacobian min "
                            "%.2f); stopped", si + 1, it, jmin)
                history.append(info)
                break
            info.update(applied=True, jacobian_min=jmin)
            history.append(info)
            out = cand
            log.info("local refinement stage %d iteration %d: sigma %.0f um, held-out error %.3f -> %.3f um",
                     si + 1, it, best, err_none, err_fit)
    out = copy.deepcopy(out)
    out.refinement = dict(res.refinement, local=history)
    return out


@deprecated("register-nuclei (nucleus-level stage 1 + stage 2)")
def validate_holdout(res: RegistrationResult, fixed_path, moving_path, fixed_channel,
                     moving_channel, fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None,
                     moving_pixel_size_um=None, win_um=60.0, spacing_um=80.0,
                     sigmas_um=DEFAULT_SIGMAS, iterations=2,
                     ncc_floor=0.3, clip_um=6.0, max_correction_um=8.0, workers=None,
                     weight_by="registered", aligned_floor=0.5, schedule=None, cell_mask=None,
                     cell_mask_he=True, holdout_um=80.0, test_win_um=60.0, field_spacing_um=None,
                     min_gain=0.05, min_cell_frac=0.05):
    """Honest, spatially held-out estimate of what ``refine_local`` achieves.

    The slide is cut into ``holdout_um`` squares coloured like a checkerboard. The correction is fitted using
    only windows that lie wholly inside the *training* squares (any ``schedule`` of stages, measured on the
    cell-structure images if ``cell_mask`` is given); the held-out windows are ``test_win_um`` windows at the centres
    of the *test* squares, always measured on the RAW images (so the check is independent of the images
    used to fit), before and after each iteration. Scoring random windows after a fit on a grid is
    optimistic, because a random window overlaps the fitting windows whose shift the field was just fitted to
    cancel; this is the conservative figure (it also uses half the data, so a full-data fit does somewhat
    better between windows). Returns a list of dicts: one for 'before' and one per iteration of every stage,
    with median/p90/fractions over the held-out windows.
    """
    stages = _stage_list(schedule, win_um, spacing_um, sigmas_um, iterations)
    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    f_img = min(f_levels, key=lambda im: abs(np.log(im.px_um / 0.425)))
    f_img.calibrate()
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    tc, _, _ = _grid_centres(f_levels, fixed_channel, res.fixed_extent_um, holdout_um)
    par = lambda c: (np.floor(c[:, 0] / holdout_um) + np.floor(c[:, 1] / holdout_um)).astype(int) % 2
    test_c = tc[par(tc) == 1]

    def measure_test(r):
        d = fine_patch_qc(r, f_img, fixed_channel, m_img, moving_channel, test_c, win_um=test_win_um,
                          workers=workers)
        return d[d.content > 0.05].reset_index(drop=True)

    def summary(label, d):
        s = d.shift_um
        return dict(stage=label, n=len(d), median_um=float(s.median()),
                    p90_um=float(s.quantile(.9)), frac_gt1um=float((s > 1).mean()),
                    frac_gt2um=float((s > 2).mean()), median_ncc=float(d.ncc.median()))

    out = [summary("before", measure_test(res))]
    cur = res
    if schedule or field_spacing_um:
        fs = field_spacing_um or min(res.field.spacing_um, min(s["spacing_um"] for s in stages) / 2)
        if fs < cur.field.spacing_um - 1e-9:
            cur = copy.deepcopy(cur)
            cur.field = cur.field.resampled(fs)
    for si, st in enumerate(stages):
        win, sp, sigmas = st["win_um"], st["spacing_um"], st["sigmas_um"]
        s_clip, s_max = st.get("clip_um", clip_um), st.get("max_correction_um", max_correction_um)
        centres, shape, _ = _grid_centres(f_levels, fixed_channel, res.fixed_extent_um, sp)
        # training windows: wholly inside a training square (a margin of half a window to its border)
        gx, gy = centres[:, 0] % holdout_um, centres[:, 1] % holdout_um
        m = win / 2
        inner = (gx >= m) & (gx <= holdout_um - m) & (gy >= m) & (gy <= holdout_um - m)
        train_c = centres[(par(centres) == 0) & inner]
        for it in range(1, st.get("iterations", 1) + 1):
            d = fine_patch_qc(cur, f_img, fixed_channel, m_img, moving_channel, train_c, win_um=win,
                              workers=workers, cell_mask=cell_mask, cell_mask_he=cell_mask_he,
                              min_cell_frac=min_cell_frac)
            d = d[d.content > 0.05].reset_index(drop=True)
            cv = {s: _cv_error(d, shape, sp, s / sp, ncc_floor, s_clip, "column", weight_by, aligned_floor)
                  for s in sigmas}
            best = min(cv, key=lambda s: cv[s][0])
            if cv[best][0] > (1 - min_gain) * cv[best][1]:
                break
            sy, sx, sw, *_ = _splat(d, shape, sp, ncc_floor, s_clip, weight_by=weight_by,
                                    aligned_floor=aligned_floor)
            cx, cy = _smooth(sy, sx, sw, best / sp)
            cur = _apply(cur, cx, cy, sp, s_max)
            out.append(dict(summary(f"after stage {si + 1} iteration {it}", measure_test(cur)), sigma_um=best,
                            win_um=win, spacing_um=sp, n_fit_windows=len(d)))
    return out
