"""QC of a registration.

* coarse: one phase-correlation shift per ~435 um patch of the saved field's warp (cheap, run by
  ``register``). It misses distortion that varies within a patch.
* fine: random 60 um windows at full resolution (``run_fine_qc`` / ``slidereg qc``). Trust this
  one when comparing settings.
"""
from __future__ import annotations


import numpy as np
from scipy.ndimage import map_coordinates, uniform_filter

from .image import Level
from .loaders import Image, open_pyramid
from .parallel import resolve_workers
from .register import RegistrationResult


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


# ---------------------------------------------------------------------------------- fine QC

def _norm_patch(p):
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

    f, m = _norm_patch(fa), _norm_patch(ma)
    content = float(min(f.std(), m.std()))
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
    from concurrent.futures import ThreadPoolExecutor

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


def tissue_centres(levels, channel, n, seed=0, target_um=1.7):
    """``n`` random (x_um, y_um) positions on tissue, from a coarse level of the fixed image."""
    from .image import robust_normalise

    coarse = min(levels, key=lambda im: abs(np.log(im.px_um / target_um)))
    arr = robust_normalise(coarse.read(channel))
    ys, xs = np.nonzero(uniform_filter((arr > 0.1).astype(np.float32), 8) > 0.5)
    pick = np.random.default_rng(seed).choice(len(ys), min(n, len(ys)), replace=False)
    return np.column_stack([(xs[pick] + .5) * coarse.px_um, (ys[pick] + .5) * coarse.px_um])


def overlay_window(res, fixed_img: Image, fixed_chan, moving_img: Image, moving_chan, x_um, y_um,
                   size_um=100.0):
    """RGB uint8 overlay of one window: fixed = green, moving = magenta, white = they agree.

    Returns None if the window falls outside either image.
    """
    pair = window_pair(res, fixed_img, fixed_chan, moving_img, moving_chan, x_um, y_um, size_um)
    if pair is None:
        return None
    f, m = _norm_patch(pair[0]), _norm_patch(pair[1])
    return (np.stack([m, f, m], axis=-1) * 255).astype(np.uint8)


def run_fine_qc(res, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind=None,
                moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None, n=800,
                win_um=60.0, seed=0, fixed_px_um=0.425, moving_px_um=None, workers=None):
    """Cell-level QC of a saved registration on ``n`` random tissue windows.

    Windows with no nuclei (content < 0.05) are dropped. ``fixed_px_um`` picks the fixed pyramid
    level closest to that pixel size (the moving image is read at its finest level unless
    ``moving_px_um`` is given).
    """
    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    m_levels = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)
    pick_lvl = lambda lv, t: min(lv, key=lambda im: abs(np.log(im.px_um / t)))
    f_img = pick_lvl(f_levels, fixed_px_um)
    m_img = pick_lvl(m_levels, moving_px_um or m_levels[0].px_um)
    f_img.calibrate()                   # pyramid-level grid shifts (no-op for level 0)
    m_img.calibrate()
    centres = tissue_centres(f_levels, fixed_channel, n * 2, seed)
    df = fine_patch_qc(res, f_img, fixed_channel, m_img, moving_channel, centres,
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


def refine_translation(res, fixed_path, moving_path, fixed_channel, moving_channel,
                       fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None,
                       moving_pixel_size_um=None, n=300, win_um=60.0, seed=11,
                       max_shift_um=3.0, workers=None):
    """Remove the global sub-pixel offset left by registering at a coarse pyramid level.

    The registration is fitted at ~1 um/px and cannot resolve a constant shift much below a pixel.
    This measures it at full resolution (median phase-correlation shift over ``n`` random tissue
    windows) and folds it into the field, T'(p) = T(p - s). A measured shift larger than
    ``max_shift_um`` is not applied (it points to a failed registration, not a sub-pixel offset).
    Returns a new ``RegistrationResult``; ``refinement`` records what was done.
    """
    import copy
    import logging

    df = run_fine_qc(res, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind,
                     moving_kind, fixed_pixel_size_um, moving_pixel_size_um, n=n, win_um=win_um,
                     seed=seed, workers=workers)
    sx, sy = float(df.dx_um.median()), float(df.dy_um.median())
    out = copy.deepcopy(res)
    info = dict(n=len(df), shift_um_xy=[sx, sy], applied=False)
    if len(df) < 20:
        logging.getLogger("slidereg").warning("refine: only %d usable windows; not applied",
                                              len(df))
    elif np.hypot(sx, sy) > max_shift_um:
        logging.getLogger("slidereg").warning(
            "refine: measured shift %.2f um exceeds max_shift_um=%.1f; not applied (is the "
            "registration correct?)", np.hypot(sx, sy), max_shift_um)
    else:
        out.field.dx = out.field.dx - sx
        out.field.dy = out.field.dy - sy
        info["applied"] = True
        logging.getLogger("slidereg").info("refine: removed global shift x %+.3f y %+.3f um "
                                           "(%d windows)", sx, sy, len(df))
    out.refinement = info
    return out


def qc_by_case(df, geojson, in_px_um=0.2125):
    """Summarise a fine-QC table per sample polygon: windows are assigned by their (x_um, y_um)
    centre. Returns a DataFrame (one row per case with windows, plus an 'unassigned' row)."""
    from .geo import assign_points_to_polygons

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


def nuclear_contrast(res, xenium_dir, moving_img: Image, moving_channel, n=3000, seed=0,
                     ring_um=(1.5, 4.0), workers=None, polygon=None, cell_ids=None, moving_shift_um=None):
    """Independent alignment check that does not use phase correlation.

    For ``n`` random Xenium nuclei, the nucleus outline is moved through the transform onto the
    moving image and the moving image's nuclear channel (e.g. H&E hematoxylin) is compared inside the
    outline and in a ring ``ring_um`` outside it: contrast = (mean inside - mean ring) / std of the
    local window (``moving_shift_um``: a DataFrame cell_id, tx_um, ty_um, a translation in moving-image um
    added to each outline after the transform, for the cell-anchor refinement; ``polygon``: only nuclei inside this shapely polygon, in fixed um). If the transform
    puts the outlines on the nuclei the contrast is clearly positive;
    a shifted transform lowers it. Returns a DataFrame (cell_id, contrast, mean_in, mean_ring).
    """
    from concurrent.futures import ThreadPoolExecutor

    import pandas as pd
    from scipy.ndimage import distance_transform_edt
    from skimage.draw import polygon as draw_polygon

    from .apply import load_xenium_polygons

    polys = load_xenium_polygons(xenium_dir, "nucleus")
    if cell_ids is not None:                      # only these nuclei (a QC set chosen by the caller)
        polys = polys[polys.cell_id.isin(cell_ids)]
    if polygon is not None:                       # only nuclei whose centroid is inside (fixed um)
        import shapely

        c = shapely.get_coordinates(shapely.centroid(polys.geometry.values))
        polys = polys[shapely.contains_xy(polygon, c[:, 0], c[:, 1])]
    tshift = None
    if moving_shift_um is not None:
        tshift = moving_shift_um.drop_duplicates("cell_id").set_index("cell_id")[["tx_um", "ty_um"]].reindex(polys.cell_id.values).fillna(0.0).to_numpy()
    pick = np.random.default_rng(seed).permutation(len(polys))[:int(n * 1.3)]
    px = moving_img.px_um
    pad = int(np.ceil(ring_um[1] / px)) + 3

    def one(i):
        import shapely

        xy = shapely.get_coordinates(polys.geometry.values[i])
        mx, my = res.to_moving_px(xy[:, 0], xy[:, 1], px, moving_img.shift_um)
        if tshift is not None:
            mx, my = mx + tshift[i, 0] / px, my + tshift[i, 1] / px
        c0, c1 = int(mx.min()) - pad, int(mx.max()) + pad + 1
        r0, r1 = int(my.min()) - pad, int(my.max()) + pad + 1
        if r0 < 0 or c0 < 0 or r1 > moving_img.shape[0] or c1 > moving_img.shape[1]:
            return None
        win = moving_img.read(moving_channel, r0, r1, c0, c1)
        inside = np.zeros(win.shape, bool)
        rr, cc = draw_polygon(my - r0 - .5, mx - c0 - .5, win.shape)
        inside[rr, cc] = True
        if inside.sum() < 8:
            return None
        dist = distance_transform_edt(~inside) * px
        ring = (dist >= ring_um[0]) & (dist <= ring_um[1])
        sd = win.std()
        if ring.sum() < 8 or sd < 1e-6:
            return None
        return dict(cell_id=polys.cell_id.values[i], mean_in=float(win[inside].mean()),
                    mean_ring=float(win[ring].mean()),
                    contrast=float((win[inside].mean() - win[ring].mean()) / sd))

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        rows = [r for r in ex.map(one, pick) if r is not None]
    return pd.DataFrame(rows).head(n)
