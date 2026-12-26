"""Do the outlines of the nuclei enclose nuclei on the other image? A check that uses no correlation."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..core.parallel import resolve_workers
from ..io.images import Image
from ..io.xenium import load_xenium_polygons


def nuclear_contrast(res, nuclei_dir, moving_img: Image, moving_channel, n=3000, seed=0,
                     ring_um=(1.5, 4.0), workers=None, polygon=None, cell_ids=None, moving_shift_um=None):
    """Independent alignment check that does not use phase correlation.

    For ``n`` random nuclei of the fixed image, the outline is moved through the transform onto the moving image, whose
    nuclear channel (e.g. hematoxylin) is compared inside the outline and in a ring ``ring_um`` outside it: contrast =
    (mean inside - mean ring) / std of the local window. If the transform puts the outlines on the nuclei the contrast is
    clearly positive; a shifted transform lowers it. Returns a DataFrame (cell_id, contrast, mean_in, mean_ring).

    ``polygon``: only nuclei inside this shapely polygon (fixed um). ``cell_ids``: only these nuclei. ``moving_shift_um``: a
    DataFrame cell_id, tx_um, ty_um, a translation (moving um) added to each outline after the transform.
    """
    import pandas as pd
    from scipy.ndimage import distance_transform_edt
    from skimage.draw import polygon as draw_polygon

    polys = load_xenium_polygons(nuclei_dir, "nucleus")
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
    return pd.DataFrame(rows, columns=["cell_id", "mean_in", "mean_ring", "contrast"]).head(n)
