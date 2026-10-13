"""Per-nucleus matching: where does each Xenium nucleus sit in the H&E?

The window-based local correction measures ONE shift per 40 to 60 um window. This module measures one shift
per **nucleus** (about 100 000 to 500 000 per slide): the DAPI of a Xenium nucleus (its polygon box, plus a margin) is a
template that is searched, by normalised cross-correlation, in the hematoxylin of the H&E pulled through the
current transform, within +-8 um. The result for each nucleus is

    dx_um, dy_um   the shift that registers the H&E to the DAPI there (the same sign as ``slidereg.qc`` and
                   ``refine_local``: T'(p) = T(p - s))
    score          the best NCC;  ncc0: the NCC at zero shift (as registered)

``match_nuclei`` does the matching tile by tile; ``nucleus_field`` smooths the shifts of the nuclei into a correction
field; ``refine_nuclei`` folds it into the transform; ``holdout_nuclei`` predicts the nuclei of some blocks from the
nuclei of the others and scores the prediction on the nucleus's own image (an independent check).
"""
from __future__ import annotations


import logging
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

SEARCH_UM = 8.0
MARGIN_UM = 3.0


def _match_one(d, h, box, S, offset_px=None, pad_px=0):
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


def match_nuclei(res, xenium_dir, fixed_path, moving_path, fixed_channel=0, moving_channel="hematoxylin",
                 fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                 tile_um=800.0, step_um=700.0, search_um=SEARCH_UM, margin_um=MARGIN_UM, workers=None,
                 region_um=None, nuclei=None, predicted=None, min_std=0.02):
    """Match every nucleus of the Xenium run (or of ``region_um`` = (x0, y0, x1, y1), or of the rows of ``nuclei``
    (a GeoDataFrame from ``load_xenium_polygons(..., 'nucleus')``)) to the H&E. Returns a DataFrame: cell_id, x_um,
    y_um (the nucleus centroid), dx_um, dy_um, score, ncc0 (and ``ncc_pred`` if ``predicted`` = a DataFrame with
    cell_id, dx_um, dy_um is given: the NCC of each of those nuclei at that shift).
    """
    import pandas as pd
    import shapely

    from .apply import load_xenium_polygons
    from .loaders import open_pyramid
    from .qc import _norm_patch, window_pair

    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    f_img = min(f_levels, key=lambda im: abs(np.log(im.px_um / 0.425)))
    f_img.calibrate()
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    px = f_img.px_um
    fsx, fsy = f_img.shift_um
    S = int(round(search_um / px))
    pad = int(round(margin_um / px))
    nuc = load_xenium_polygons(xenium_dir, "nucleus") if nuclei is None else nuclei
    cen = shapely.get_coordinates(shapely.centroid(nuc.geometry.values))
    keep = np.ones(len(nuc), bool)
    if region_um is not None:
        x0, y0, x1, y1 = region_um
        keep = (cen[:, 0] >= x0) & (cen[:, 0] < x1) & (cen[:, 1] >= y0) & (cen[:, 1] < y1)
    nuc, cen = nuc[keep], cen[keep]
    pred = None
    if predicted is not None:
        pred = predicted.set_index("cell_id")
    ey, ex = res.fixed_extent_um
    ti, tj = (cen[:, 1] // step_um).astype(int), (cen[:, 0] // step_um).astype(int)
    tiles = {}
    for k, key in enumerate(zip(ti, tj)):
        tiles.setdefault(key, []).append(k)
    geoms = nuc.geometry.values
    cids = nuc.cell_id.values

    def do_tile(item):
        (i, j), idx = item
        cx, cy = (j + 0.5) * step_um, (i + 0.5) * step_um
        pair = window_pair(res, f_img, fixed_channel, m_img, moving_channel, cx, cy, tile_um)
        if pair is None:
            return []
        n = pair[0].shape[0]
        r0 = int((cy - tile_um / 2 - fsy) / px)
        c0 = int((cx - tile_um / 2 - fsx) / px)
        ox, oy = c0 * px + fsx, r0 * px + fsy
        d, h = _norm_patch(pair[0]), _norm_patch(pair[1])
        rows = []
        for k in idx:
            xy = shapely.get_coordinates(geoms[k])
            X, Y = (xy[:, 0] - ox) / px, (xy[:, 1] - oy) / px
            a0, a1 = int(Y.min()) - pad, int(Y.max()) + pad + 1
            b0, b1 = int(X.min()) - pad, int(X.max()) + pad + 1
            if a0 - S < 0 or b0 - S < 0 or a1 + S > n or b1 + S > n:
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
    df = pd.DataFrame([r for p in parts for r in p])
    log.info("nucleus matching: %d of %d nuclei matched", len(df), len(nuc))
    return df


