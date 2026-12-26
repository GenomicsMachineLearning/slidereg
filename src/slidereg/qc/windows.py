"""Residual misalignment in windows of tissue, by phase correlation.

* coarse: one shift per ~435 um patch of a pyramid level (``local_shifts``; cheap, run after every elastix registration). It
  misses distortion that varies within a patch.
* fine: random 60 um windows at full resolution (``run_fine_qc``). Trust this one when comparing settings.
"""
from __future__ import annotations

import copy
import logging
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import map_coordinates, uniform_filter

from ..core.channels import rgb_tissue_mask
from ..core.image import Level, robust_normalise
from ..core.parallel import resolve_workers
from ..core.result import RegistrationResult
from ..io.images import Image, nearest_level
from ..io.source import QC_PX_UM

log = logging.getLogger("slidereg")


def warp_level(moving: Level, res: RegistrationResult, fixed: Level, order=1):
    """Moving image (a pyramid level) resampled on the fixed level grid, via field+orientation."""
    ny, nx = fixed.array.shape
    ys, xs = np.mgrid[0:ny, 0:nx]
    sx, sy = res.to_moving_px((xs + .5) * fixed.spacing_um + fixed.shift_um[0],
                              (ys + .5) * fixed.spacing_um + fixed.shift_um[1],
                              moving.spacing_um, moving.shift_um)
    coords = np.stack([(sy - .5).ravel(), (sx - .5).ravel()])
    return map_coordinates(moving.array, coords, order=order, mode="constant").reshape(ny, nx)


def local_shifts(fixed, warped, spacing_um, patch=256, step=384, min_fg=0.3):
    """Residual misalignment per tissue patch via phase correlation.

    Returns (N, 4): (row, col, dy_um, dx_um).
    """
    from skimage.registration import phase_cross_correlation

    out = []
    for y in range(0, fixed.shape[0] - patch, step):
        for x in range(0, fixed.shape[1] - patch, step):
            a, b = fixed[y:y + patch, x:x + patch], warped[y:y + patch, x:x + patch]
            if (a > 0.1).mean() < min_fg or (b > 0.1).mean() < min_fg:
                continue
            s, _, _ = phase_cross_correlation(a, b, upsample_factor=10, normalization=None)
            out.append((y, x, s[0] * spacing_um, s[1] * spacing_um))
    return np.array(out).reshape(-1, 4)


def shift_summary(shifts):
    d = np.hypot(shifts[:, 2], shifts[:, 3])
    return dict(n=len(d), median_um=float(np.median(d)), p90_um=float(np.percentile(d, 90)),
                mean_dy_um=float(shifts[:, 2].mean()), mean_dx_um=float(shifts[:, 3].mean()))


# -------------------------------------------------------------------------------------------------------------- fine QC
def normalise_patch(p):
    lo, hi = np.percentile(p, [1, 99.5])
    return np.clip((p - lo) / max(hi - lo, 1e-6), 0, 1).astype(np.float32)


def window_pair(res, fixed_img: Image, fixed_chan, moving_img: Image, moving_chan, x_um, y_um,
                win_um=60.0):
    """The fixed window centred on (x_um, y_um) and the moving window pulled through T onto the same
    pixels (both float32, same shape), or None if the window falls outside either image.
    """
    px = fixed_img.px_um
    fsx, fsy = fixed_img.shift_um
    n = int(round(win_um / px))
    r0, c0 = int((y_um - win_um / 2 - fsy) / px), int((x_um - win_um / 2 - fsx) / px)
    if r0 < 0 or c0 < 0 or r0 + n > fixed_img.shape[0] or c0 + n > fixed_img.shape[1]:
        return None
    fx = fixed_img.read(fixed_chan, r0, r0 + n, c0, c0 + n)
    ys, xs = np.mgrid[r0:r0 + n, c0:c0 + n]
    sx, sy = res.to_moving_px((xs + .5) * px + fsx, (ys + .5) * px + fsy, moving_img.px_um,
                              moving_img.shift_um)
    sx, sy = sx - .5, sy - .5
    a0, a1 = int(np.floor(sy.min())) - 2, int(np.ceil(sy.max())) + 3
    b0, b1 = int(np.floor(sx.min())) - 2, int(np.ceil(sx.max())) + 3
    if a0 < 0 or b0 < 0 or a1 > moving_img.shape[0] or b1 > moving_img.shape[1]:
        return None
    win = moving_img.read(moving_chan, a0, a1, b0, b1)
    mv = map_coordinates(win, [sy - a0, sx - b0], order=1)
    return fx, mv


def _measure_pair(fa, ma, px, upsample=20):
    """Residual shift (um), NCC, NCC after the shift and content of one window pair (see ``fine_patch_qc``)."""
    from scipy.ndimage import shift as _nd_shift
    from skimage.registration import phase_cross_correlation

    f, m = normalise_patch(fa), normalise_patch(ma)
    content = float(min(f.std(), m.std()))
    if content == 0:                                         # an empty window has no position
        return dict(dy_um=0.0, dx_um=0.0, shift_um=0.0, ncc=0.0, ncc_aligned=0.0, content=0.0)
    s, _, _ = phase_cross_correlation(f, m, upsample_factor=upsample, normalization=None)
    fz, mz = f - f.mean(), m - m.mean()
    ncc = float((fz * mz).sum() / np.sqrt((fz ** 2).sum() * (mz ** 2).sum() + 1e-12))
    # NCC AFTER applying the measured shift (interior only): high = the window really is a
    # measurable misalignment; low = the two windows share no structure, whatever the shift.
    # (``ncc`` above is the NCC as registered, which is low for any misaligned window.)
    b = int(np.ceil(np.abs(s).max())) + 2
    if min(f.shape) > 2 * b + 8:
        fq, mq = f[b:-b, b:-b], _nd_shift(m, s, order=1, mode="nearest")[b:-b, b:-b]
        fz2, mz2 = fq - fq.mean(), mq - mq.mean()
        ncc_aligned = float((fz2 * mz2).sum() / np.sqrt((fz2 ** 2).sum() * (mz2 ** 2).sum() + 1e-12))
    else:
        ncc_aligned = float("nan")
    return dict(dy_um=s[0] * px, dx_um=s[1] * px, shift_um=float(np.hypot(*s) * px), ncc=ncc,
                ncc_aligned=ncc_aligned, content=content)


def fine_patch_qc(res, fixed_img: Image, fixed_chan, moving_img: Image, moving_chan, centres_um,
                  win_um=60.0, upsample=20, workers=None, block_um=480.0):
    """Per-window residual shift and NCC at full resolution around given fixed-frame centres.

    For each centre: the fixed window and the moving window pulled through T onto the same pixels,
    phase-correlated. The windows are grouped into blocks of ``block_um``: each block is read and warped
    once and the windows are cut from it (same pixels as ``window_pair``, far fewer tile reads).
    Returns a DataFrame in the order of ``centres_um``: x_um, y_um, dy_um, dx_um, shift_um, ncc
    (NCC as registered), ncc_aligned (NCC after applying the measured shift: tells a measurable
    misalignment from windows that share no structure), content (min patch std; no nuclei = ~0).
    """
    import pandas as pd

    centres = np.asarray(centres_um, dtype=np.float64).reshape(-1, 2)
    px = fixed_img.px_um
    fsx, fsy = fixed_img.shift_um
    n = int(round(win_um / px))
    H, W = fixed_img.shape
    r0 = ((centres[:, 1] - win_um / 2 - fsy) / px).astype(int)
    c0 = ((centres[:, 0] - win_um / 2 - fsx) / px).astype(int)
    ok = (r0 >= 0) & (c0 >= 0) & (r0 + n <= H) & (c0 + n <= W)
    bp = max(int(block_um / px), n)
    key = np.where(ok, (r0 // bp) * 100000 + (c0 // bp), -1)
    blocks = [np.flatnonzero(key == k) for k in np.unique(key) if k >= 0]
    m_px, m_shift = moving_img.px_um, moving_img.shift_um

    def do_block(idx):
        R0, R1 = r0[idx].min(), r0[idx].max() + n
        C0, C1 = c0[idx].min(), c0[idx].max() + n
        fx = fixed_img.read(fixed_chan, R0, R1, C0, C1)
        ys, xs = np.mgrid[R0:R1, C0:C1]
        sx, sy = res.to_moving_px((xs + .5) * px + fsx, (ys + .5) * px + fsy, m_px, m_shift)
        sx, sy = sx - .5, sy - .5
        del ys, xs
        a0, a1 = max(int(np.floor(sy.min())) - 2, 0), min(int(np.ceil(sy.max())) + 3, moving_img.shape[0])
        b0, b1 = max(int(np.floor(sx.min())) - 2, 0), min(int(np.ceil(sx.max())) + 3, moving_img.shape[1])
        if a1 <= a0 or b1 <= b0:
            return []
        mw = moving_img.read(moving_chan, a0, a1, b0, b1)
        mv = map_coordinates(mw, [sy - a0, sx - b0], order=1)
        del mw
        rows = []
        for i in idx:
            ri, ci = r0[i] - R0, c0[i] - C0
            sys_, sxs_ = sy[ri:ri + n, ci:ci + n], sx[ri:ri + n, ci:ci + n]
            if (int(np.floor(sys_.min())) - 2 < 0 or int(np.floor(sxs_.min())) - 2 < 0
                    or int(np.ceil(sys_.max())) + 3 > moving_img.shape[0]
                    or int(np.ceil(sxs_.max())) + 3 > moving_img.shape[1]):
                continue                                     # the moving window leaves the image
            rows.append((i, _measure_pair(fx[ri:ri + n, ci:ci + n], mv[ri:ri + n, ci:ci + n], px, upsample)))
        return rows

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        done = [r for part in ex.map(do_block, blocks) for r in part]
    done.sort(key=lambda t: t[0])
    recs = [dict(x_um=centres[i, 0], y_um=centres[i, 1], **r) for i, r in done]
    cols = ["x_um", "y_um", "dy_um", "dx_um", "shift_um", "ncc", "ncc_aligned", "content"]
    return pd.DataFrame(recs, columns=cols) if recs else pd.DataFrame(columns=cols)


def tissue_mask(levels, channel, target_um=1.7):
    """(True where a coarse level of the image shows tissue: the stain, or the colour, is not background; um per pixel of that level)."""
    coarse = nearest_level(levels, target_um)
    if coarse.rgb:
        return rgb_tissue_mask(np.moveaxis(np.asarray(coarse.data[:, :, :]), 0, -1)), coarse.px_um
    arr = robust_normalise(coarse.read(channel))
    return uniform_filter((arr > 0.1).astype(np.float32), 8) > 0.5, coarse.px_um


def tissue_centres(levels, channel, n, seed=0, target_um=1.7):
    """``n`` random (x_um, y_um) positions on tissue, from a coarse level of the fixed image."""
    mask, px = tissue_mask(levels, channel, target_um)
    ys, xs = np.nonzero(mask)
    pick = np.random.default_rng(seed).choice(len(ys), min(n, len(ys)), replace=False)
    return np.column_stack([(xs[pick] + .5) * px, (ys[pick] + .5) * px])


def overlay_window(res, fixed_img: Image, fixed_chan, moving_img: Image, moving_chan, x_um, y_um,
                   size_um=100.0):
    """RGB uint8 overlay of one window: fixed = green, moving = magenta, white = they agree.

    Returns None if the window falls outside either image.
    """
    windows = window_pair(res, fixed_img, fixed_chan, moving_img, moving_chan, x_um, y_um, size_um)
    if windows is None:
        return None
    f, m = normalise_patch(windows[0]), normalise_patch(windows[1])
    return (np.stack([m, f, m], axis=-1) * 255).astype(np.uint8)


def run_fine_qc(res, pair, n=800, win_um=60.0, seed=0, fixed_px_um=QC_PX_UM, moving_px_um=None, workers=None):
    """Cell-level QC of a saved registration on ``n`` random tissue windows.

    Windows with no nuclei (content < 0.05) are dropped. ``fixed_px_um`` picks the fixed pyramid
    level closest to that pixel size (the moving image is read at its finest level unless
    ``moving_px_um`` is given).
    """
    f_levels, m_levels = pair.fixed.levels(), pair.moving.levels()
    f_img = nearest_level(f_levels, fixed_px_um)
    m_img = nearest_level(m_levels, moving_px_um or m_levels[0].px_um)
    f_img.calibrate()                   # pyramid-level grid shifts (no-op for level 0)
    m_img.calibrate()
    centres = tissue_centres(f_levels, pair.fixed.channel, n * 2, seed)
    df = fine_patch_qc(res, f_img, pair.fixed.channel, m_img, pair.moving.channel, centres,
                       win_um=win_um, workers=workers)
    df = df[df.content > 0.05].head(n).reset_index(drop=True)
    return df


def fine_summary(df):
    s = df.shift_um
    out = dict(n=len(df), median_um=float(s.median()), p90_um=float(s.quantile(.9)),
               frac_gt1um=float((s > 1).mean()), frac_gt2um=float((s > 2).mean()),
               median_ncc=float(df.ncc.median()))
    return out


def jacobian_at(field, x_um, y_um):
    """Jacobian determinant of T at fixed-frame points (1 = area preserved, <0 = fold)."""
    s = field.spacing_um
    ddx_dy, ddx_dx = np.gradient(field.dx, s)
    ddy_dy, ddy_dx = np.gradient(field.dy, s)
    det = (1 + ddx_dx) * (1 + ddy_dy) - ddx_dy * ddy_dx
    gx = (np.asarray(x_um) - field.origin_um[0]) / s
    gy = (np.asarray(y_um) - field.origin_um[1]) / s
    return map_coordinates(det, [gy, gx], order=1, mode="nearest")


def refine_translation(res, pair, n=300, win_um=60.0, seed=11, max_shift_um=3.0, workers=None):
    """Remove the global sub-pixel offset left by registering at a coarse pyramid level.

    The registration is fitted at ~1 um/px and cannot resolve a constant shift much below a pixel.
    This measures it at full resolution (median phase-correlation shift over ``n`` random tissue
    windows) and folds it into the field, T'(p) = T(p - s). A measured shift larger than
    ``max_shift_um`` is not applied (it points to a failed registration, not a sub-pixel offset).
    Returns a new ``RegistrationResult``; ``refinement`` records what was done.
    """
    df = run_fine_qc(res, pair, n=n, win_um=win_um, seed=seed, workers=workers)
    sx, sy = float(df.dx_um.median()), float(df.dy_um.median())
    out = copy.deepcopy(res)
    info = dict(n=len(df), shift_um_xy=[sx, sy], applied=False)
    if len(df) < 20:
        log.warning("refine: only %d usable windows; not applied", len(df))
    elif np.hypot(sx, sy) > max_shift_um:
        log.warning("refine: measured shift %.2f um exceeds max_shift_um=%.1f; not applied (is the registration correct?)",
                    np.hypot(sx, sy), max_shift_um)
    else:
        out.field.dx = out.field.dx - sx
        out.field.dy = out.field.dy - sy
        info["applied"] = True
        log.info("refine: removed global shift x %+.3f y %+.3f um (%d windows)", sx, sy, len(df))
    out.refinement = info
    return out


def qc_by_case(df, geojson, in_px_um=0.2125):
    """Summarise a fine-QC table per sample polygon: windows are assigned by their (x_um, y_um)
    centre. Returns a DataFrame (one row per case with windows, plus an 'unassigned' row)."""
    from ..core.polygons import assign_points_to_polygons

    case, _ = assign_points_to_polygons(df.x_um, df.y_um, geojson, in_px_um)
    d = df.assign(case=np.where(case == None, "unassigned", case))        # noqa: E711
    g = d.groupby("case")
    out = g.agg(n=("shift_um", "size"), median_um=("shift_um", "median"),
                p90_um=("shift_um", lambda s: s.quantile(.9)),
                frac_gt1um=("shift_um", lambda s: (s > 1).mean()),
                frac_gt2um=("shift_um", lambda s: (s > 2).mean()),
                mean_dy_um=("dy_um", "mean"), mean_dx_um=("dx_um", "mean"),
                median_ncc=("ncc", "median")).reset_index()
    return out.sort_values("median_um", ascending=False).reset_index(drop=True)
