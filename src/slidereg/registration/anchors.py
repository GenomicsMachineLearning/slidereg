"""Cell-centred patch offsets: where the first B-spline is measured, and which measurements are trusted."""
from __future__ import annotations

import numpy as np

from ..io.source import QC_PX_UM
from ..io.xenium import load_xenium_polygons
from ..qc.windows import fine_patch_qc


def nucleus_centroids(nuclei_dir):
    """(cell_ids, centroids (N, 2) in fixed um) of the nucleus polygons."""
    import shapely

    nuc = load_xenium_polygons(nuclei_dir, "nucleus")
    return nuc.cell_id.values, shapely.get_coordinates(shapely.centroid(nuc.geometry.values))


def select_anchors(cell_ids, cen, anchor_um=20.0, patch_um=40.0, min_nuclei=3):
    """One cell-centred anchor per ``anchor_um`` square: the nucleus nearest to the square's centre among the squares
    whose nucleus has at least ``min_nuclei`` nuclei (itself included) within ``patch_um / 2``. Returns a DataFrame
    cell_id, x_um, y_um, n_nuclei. Anchors follow the tissue; squares without enough nuclei have none."""
    import pandas as pd
    from scipy.spatial import cKDTree

    n = cKDTree(cen).query_ball_point(cen, patch_um / 2, return_length=True)
    ok = np.flatnonzero(n >= min_nuclei)
    bi, bj = (cen[ok, 0] // anchor_um).astype(np.int64), (cen[ok, 1] // anchor_um).astype(np.int64)
    d = np.hypot(cen[ok, 0] - (bi + .5) * anchor_um, cen[ok, 1] - (bj + .5) * anchor_um)
    key = bi * 1_000_000 + bj
    order = np.lexsort((d, key))
    first = order[np.unique(key[order], return_index=True)[1]]
    sel = ok[first]
    return pd.DataFrame(dict(cell_id=cell_ids[sel], x_um=cen[sel, 0], y_um=cen[sel, 1], n_nuclei=n[sel]))


def measure_anchors(res, anchors, pair, patch_um=40.0, workers=None):
    """Offset of each anchor patch: the nuclear stain of the fixed image around the anchor, phase-correlated with the moving
    image pulled through ``res``. Returns the anchors with dx_um, dy_um (the shift s of T'(p) = T(p - s)), shift_um, ncc,
    ncc_aligned, content. Anchors whose patch cannot be read are dropped."""
    f_img, m_img = pair.fixed.near(QC_PX_UM), pair.moving.full()
    d = fine_patch_qc(res, f_img, pair.fixed.channel, m_img, pair.moving.channel, anchors[["x_um", "y_um"]].values,
                      win_um=patch_um, workers=workers)
    return anchors.merge(d if len(d) else d.astype(float), on=["x_um", "y_um"], how="inner")


def filter_offsets(d, ncc_floor=0.5, clip_um=8.0, min_nuclei=3, content_min=0.05):
    """Hard reliability criteria. Adds ``w0`` (prior weight, 0 = removed, mean of the kept = 1) and ``keep``."""
    ok = ((d.n_nuclei.values >= min_nuclei) & (d.ncc_aligned.fillna(0).values >= ncc_floor)
          & (d.shift_um.values < clip_um) & (d.content.values > content_min))
    w = np.where(ok, np.clip(d.ncc_aligned.fillna(0).values - ncc_floor, 0, None) + 0.05, 0.0)
    out = d.copy()
    out["keep"] = ok
    out["w0"] = w / max(w[ok].mean(), 1e-9) if ok.any() else w
    return out
