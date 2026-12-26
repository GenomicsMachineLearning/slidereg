"""Per-nucleus matching: where does each nucleus of the fixed image sit in the moving image?

One shift per **nucleus** (about 100 000 to 500 000 per slide): the nuclear stain of the fixed image around a nucleus (the box of
its polygon plus a margin) is a template that is searched, by normalised cross-correlation, in the nuclear channel of the
moving image pulled through the current transform, within +-``search_um``. The result for each nucleus is

    dx_um, dy_um   the shift s that registers the moving image to the fixed one there: T'(p) = T(p - s), as in ``qc.windows``
    score          the best NCC;  ncc0: the NCC at zero shift (as registered);  peak2: the best NCC away from the main peak
"""
from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..core.parallel import resolve_workers
from ..io.source import QC_PX_UM
from ..io.xenium import load_xenium_polygons
from ..qc.windows import normalise_patch

log = logging.getLogger("slidereg")

SEARCH_UM = 8.0
MARGIN_UM = 3.0


def _match_one(d, h, box, S, offset_px=None):
    """NCC map of the template d[box] over h[box +- S]; returns best sub-pixel offset (rows, cols in px), score, ncc at
    zero and (if given) at ``offset_px``."""
    from scipy.ndimage import map_coordinates
    from skimage.feature import match_template

    a0, a1, b0, b1 = box
    T = d[a0:a1, b0:b1]
    m = match_template(h[a0 - S:a1 + S, b0 - S:b1 + S], T)
    pr, pc = np.unravel_index(np.argmax(m), m.shape)
    score = float(m[pr, pc])
    if 1 <= pr < m.shape[0] - 1 and 1 <= pc < m.shape[1] - 1:
        dr = 0.5 * (m[pr - 1, pc] - m[pr + 1, pc]) / (m[pr - 1, pc] - 2 * m[pr, pc] + m[pr + 1, pc] + 1e-12)
        dc = 0.5 * (m[pr, pc - 1] - m[pr, pc + 1]) / (m[pr, pc - 1] - 2 * m[pr, pc] + m[pr, pc + 1] + 1e-12)
    else:
        dr = dc = 0.0
    out = [pr + dr - S, pc + dc - S, score, float(m[S, S])]
    rr, cc = np.ogrid[:m.shape[0], :m.shape[1]]
    far = (rr - pr) ** 2 + (cc - pc) ** 2 > max(3.0 * S / 8.0, 2.0) ** 2        # outside the main peak (~1.5 um at 8 um)
    peak2 = float(m[far].max()) if far.any() else float("nan")
    if offset_px is not None:
        yy, xx = np.mgrid[a0:a1, b0:b1]
        P = map_coordinates(h, [yy + offset_px[0], xx + offset_px[1]], order=1, mode="nearest")
        Tz, Pz = T - T.mean(), P - P.mean()
        out.append(float((Tz * Pz).sum() / np.sqrt((Tz ** 2).sum() * (Pz ** 2).sum() + 1e-12)))
    out.append(peak2)                                  # always LAST: the best NCC away from the main peak
    return out


def _tile_windows(res, f_img, fixed_channel, m_img, moving_channel, r0, c0, shape):
    """The fixed window at (r0, c0) and the moving image pulled onto it, both normalised, and where the moving image ends
    (a mask of the pixels it covers, None = everywhere). None if the moving image does not reach this window."""
    from scipy.ndimage import map_coordinates

    px, (fsx, fsy) = f_img.px_um, f_img.shift_um
    ys, xs = np.mgrid[r0:r0 + shape[0], c0:c0 + shape[1]]
    sx, sy = res.to_moving_px((xs + .5) * px + fsx, (ys + .5) * px + fsy, m_img.px_um, m_img.shift_um)
    sx, sy = sx - .5, sy - .5
    H, W = m_img.shape
    a0, a1 = max(int(np.floor(sy.min())) - 2, 0), min(int(np.ceil(sy.max())) + 3, H)
    b0, b1 = max(int(np.floor(sx.min())) - 2, 0), min(int(np.ceil(sx.max())) + 3, W)
    if a1 <= a0 or b1 <= b0:
        return None
    moving = map_coordinates(m_img.read(moving_channel, a0, a1, b0, b1), [sy - a0, sx - b0], order=1)
    fixed = normalise_patch(f_img.read(fixed_channel, r0, r0 + shape[0], c0, c0 + shape[1]))
    covered = (sx >= 0) & (sy >= 0) & (sx <= W - 1) & (sy <= H - 1)
    if covered.all():
        return fixed, normalise_patch(moving), None
    if not covered.any():
        return None
    lo, hi = np.percentile(moving[covered], [1, 99.5])                       # as in normalise_patch, without the empty part
    return fixed, (np.clip((moving - lo) / max(hi - lo, 1e-6), 0, 1) * covered).astype(np.float32), covered


def match_nuclei(res, pair, tile_um=800.0, step_um=700.0, search_um=SEARCH_UM, margin_um=MARGIN_UM, workers=None,
                 region_um=None, nuclei=None, predicted=None, min_std=0.02):
    """Match every nucleus of the fixed image (or of ``region_um`` = (x0, y0, x1, y1), or of the rows of ``nuclei``
    (a GeoDataFrame from ``load_xenium_polygons(..., 'nucleus')``)) to the moving image. Returns a DataFrame: cell_id, x_um,
    y_um (the nucleus centroid), dx_um, dy_um, score, ncc0 (and ``ncc_pred`` if ``predicted`` = a DataFrame with
    cell_id, dx_um, dy_um is given: the NCC of each of those nuclei at that shift).

    The images are read in tiles of ``tile_um`` every ``step_um``; a tile that would leave the fixed image is moved inside. A
    nucleus is left out when its search area leaves one of the images.
    """
    import pandas as pd
    import shapely

    f_img, m_img = pair.fixed.near(QC_PX_UM), pair.moving.full()
    px = f_img.px_um
    fsx, fsy = f_img.shift_um
    S = int(round(search_um / px))
    pad = int(round(margin_um / px))
    nr, nc = (min(int(round(tile_um / px)), size) for size in f_img.shape)
    nuc = load_xenium_polygons(pair.nuclei_dir, "nucleus") if nuclei is None else nuclei
    cen = shapely.get_coordinates(shapely.centroid(nuc.geometry.values))
    keep = np.ones(len(nuc), bool)
    if region_um is not None:
        x0, y0, x1, y1 = region_um
        keep = (cen[:, 0] >= x0) & (cen[:, 0] < x1) & (cen[:, 1] >= y0) & (cen[:, 1] < y1)
    nuc, cen = nuc[keep], cen[keep]
    pred = None
    if predicted is not None:
        pred = predicted.set_index("cell_id")
    ti, tj = (cen[:, 1] // step_um).astype(int), (cen[:, 0] // step_um).astype(int)
    tiles = {}
    for k, key in enumerate(zip(ti, tj)):
        tiles.setdefault(key, []).append(k)
    geoms = nuc.geometry.values
    cids = nuc.cell_id.values

    def do_tile(item):
        (i, j), idx = item
        cx, cy = (j + 0.5) * step_um, (i + 0.5) * step_um
        r0 = max(min(int((cy - tile_um / 2 - fsy) / px), f_img.shape[0] - nr), 0)
        c0 = max(min(int((cx - tile_um / 2 - fsx) / px), f_img.shape[1] - nc), 0)
        windows = _tile_windows(res, f_img, pair.fixed.channel, m_img, pair.moving.channel, r0, c0, (nr, nc))
        if windows is None:
            return []
        d, h, covered = windows
        ox, oy = c0 * px + fsx, r0 * px + fsy
        rows = []
        for k in idx:
            xy = shapely.get_coordinates(geoms[k])
            X, Y = (xy[:, 0] - ox) / px, (xy[:, 1] - oy) / px
            a0, a1 = int(Y.min()) - pad, int(Y.max()) + pad + 1
            b0, b1 = int(X.min()) - pad, int(X.max()) + pad + 1
            if a0 - S < 0 or b0 - S < 0 or a1 + S > nr or b1 + S > nc:
                continue
            if covered is not None and not covered[a0 - S:a1 + S, b0 - S:b1 + S].all():
                continue
            if d[a0:a1, b0:b1].std() < min_std:
                continue
            offp = None
            if pred is not None:
                if cids[k] not in pred.index:
                    continue
                p = pred.loc[cids[k]]
                offp = (-p.dy_um / px, -p.dx_um / px)                 # offset = - shift
            o = _match_one(d, h, (a0, a1, b0, b1), S, offp)
            row = dict(cell_id=cids[k], x_um=cen[k, 0], y_um=cen[k, 1], dy_um=-o[0] * px, dx_um=-o[1] * px,
                       score=o[2], ncc0=o[3])
            row["peak2"] = o[-1]
            if pred is not None:
                row["ncc_pred"] = o[4]
            rows.append(row)
        return rows

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        parts = list(ex.map(do_tile, tiles.items()))
    columns = ["cell_id", "x_um", "y_um", "dy_um", "dx_um", "score", "ncc0", "peak2"] + (["ncc_pred"] if pred is not None else [])
    df = pd.DataFrame([r for p in parts for r in p], columns=columns)
    log.info("nucleus matching: %d of %d nuclei matched", len(df), len(nuc))
    return df
