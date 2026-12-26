"""Cell and nucleus outlines traced from a label mask."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..core.labels import owner_jobs
from ..core.parallel import resolve_workers


def polygons_from_labels(z, bbox, n_px, cell_ids, state, tile=4096, halo=512, workers=None):
    """Exact pixel-edge outlines (``rasterio.features.shapes``, 4-connectivity) of every label of the mask ``z``, in
    target pixels (x = column, y = row, edge based). One feature per label: a Polygon, or a MultiPolygon if the mask is
    in several pieces (``n_parts``). Columns: label_id, cell_id, state, n_parts, geometry."""
    import geopandas as gpd
    import shapely
    from rasterio import features
    from rasterio.transform import Affine

    def do(job):
        (r0, r1, c0, c1), owned = job
        lab = np.asarray(z[r0:r1, c0:c1]).astype(np.int32)
        flag = np.zeros(int(lab.max()) + 1, bool)
        flag[owned[owned <= lab.max()]] = True
        geoms = {}
        for g, v in features.shapes(lab, mask=flag[lab], connectivity=4, transform=Affine.translation(c0, r0)):
            geoms.setdefault(int(v), []).append(shapely.geometry.shape(g))
        return [(k, gs[0] if len(gs) == 1 else shapely.MultiPolygon(gs), len(gs)) for k, gs in geoms.items()]

    rows = []
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for part in ex.map(do, owner_jobs(bbox, n_px, z.shape, tile, halo)):
            rows.extend(part)
    lab = np.array([r[0] for r in rows], np.int64)
    gdf = gpd.GeoDataFrame(dict(label_id=lab, cell_id=np.asarray(cell_ids)[lab - 1], state=state,
                                n_parts=np.array([r[2] for r in rows], np.int16)), geometry=[r[1] for r in rows])
    gdf = gdf.sort_values("label_id")
    gdf.index = gdf.label_id.values
    return gdf
