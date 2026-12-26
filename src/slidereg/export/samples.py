"""The samples of an export: which cells belong to which, and one archive per sample, cut from the whole-slide SpatialData."""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

from ..core.names import check_names
from ..core.polygons import assign_cells, sample_polygons
from ..core.record import INPUTS, emptied, plain, read_json, write_json
from ..io.archive import build_zarr_targz
from .sdata import META_FILE
from .transcripts import split_points

log = logging.getLogger("slidereg")


def assign_samples(cells, geojson, in_px_um):
    """The sample of every cell, the first polygon that contains its centroid (a table with ``sample_id`` and ``n_polygons``),
    and the samples themselves, {name: geometry in um}."""
    import pandas as pd

    samples = sample_polygons(geojson, in_px_um)
    check_names(samples)
    who, n = assign_cells(cells, samples)
    empty = [k for k in samples if not (who == k).any()]
    if len(empty) == len(samples):
        raise ValueError("no cell lies in any of the sample polygons. They must be drawn on the Xenium image of this run, and one unit is "
                         f"taken as {in_px_um} um (0.2125: pixels of that image; 1: um)")
    if empty:
        log.warning("no cell lies in the polygon of %s: no archive is written for it", ", ".join(empty))
    return pd.DataFrame(dict(sample_id=np.where(who == None, "", who).astype(str), n_polygons=n)), samples                    # noqa: E711


def sample_boxes(samples, res2, px_um, margin_um, unit):
    """{sample: (polygon in target pixels, its box [x0, y0, x1, y1] with the margin)}. The box begins and ends at whole multiples of
    ``unit`` pixels, so that every image and mask is cut exactly there at all of its scales."""
    import shapely

    out = {}
    for name, g in samples.items():
        polygon = shapely.transform(g, lambda xy: np.column_stack(res2.to_moving_um(xy[:, 0], xy[:, 1])) / px_um)
        box, margin = np.array(polygon.bounds), margin_um / px_um
        lo = np.maximum(np.floor((box[:2] - margin) / unit), 0) * unit
        out[name] = polygon, [int(v) for v in (*lo, *(np.ceil((box[2:] + margin) / unit) * unit))]
    return out


def sample_rows(t, boxes, folder):
    """One row per sample, also written to ``samples/<slide>__samples.csv``; ``file`` is None where the target shows no cell of it."""
    import pandas as pd

    rows, index = [], folder.out / "samples" / f"{folder.now['slide']}__samples.csv"
    for name, (_, box) in boxes.items():
        q, f = t[t.sample_id == name], folder.sample_file(name)
        low = q.qc_contrast_status == "fail"
        rows.append(dict(sample_id=name, file=f.name if (q.cell_stage2_n_px > 0).any() else None, n_cells=int(len(q)),
                         n_shifted=int(q.cell_shifted.sum()), n_low_contrast=int(low.sum()),
                         frac_low_contrast=float(low.mean()) if len(q) else None, box_px=box))
    index.parent.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(index, index=False)
    return rows


def cut_samples(slide_zarr, folder, boxes, t, px_um, points_parquet, features, workers=None):
    """One ``<slide>__<sample>.zarr.tar.gz`` per sample in ``boxes``: every element of the slide cropped to the box
    (``spatialdata.bounding_box_query``; labels and transcripts in the box are kept as they are), the tables and cell polygons
    reduced to the sample's cells (centroid in the polygon), and the sample polygon added."""
    import dask.dataframe as dd
    import geopandas as gpd
    import pandas as pd
    import spatialdata as sd
    from spatialdata.models import PointsModel, ShapesModel
    from spatialdata.transformations import Identity, Scale

    tr = {"global": Identity(), "um": Scale([px_um, px_um], axes=("x", "y"))}
    parts = points_of_samples(points_parquet, {k: box for k, (_, box) in boxes.items()})
    whole = sd.read_zarr(str(slide_zarr))
    whole = whole.subset([*whole.images, *whole.labels, *whole.shapes, *whole.tables])          # the points come from ``parts``
    for name, (polygon, box) in boxes.items():
        crop = sd.bounding_box_query(whole, axes=("x", "y"), min_coordinate=box[:2], max_coordinate=box[2:],
                                     target_coordinate_system="global", filter_table=False)
        if (parts / f"{name}.parquet").exists():
            pts = dd.read_parquet(str(parts / f"{name}.parquet"))
            pts["feature_name"] = pts.feature_name.astype(str).astype(pd.CategoricalDtype(features))
            crop.points["transcripts"] = PointsModel.parse(pts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                           instance_key="label_id", transformations=tr, sort=True)
        mine = set(t.label_id[t.sample_id == name].tolist())
        for k in list(crop.tables):
            crop.tables[k] = crop.tables[k][crop.tables[k].obs.label_id.isin(mine).values].copy()
        for k in list(crop.shapes):
            crop.shapes[k] = crop.shapes[k][crop.shapes[k].label_id.isin(mine)]
        crop.shapes["sample_polygon"] = ShapesModel.parse(
            gpd.GeoDataFrame({"sample_id": [name]}, geometry=[polygon], index=[name]), transformations=tr)
        meta = dict(json.loads((Path(slide_zarr) / META_FILE).read_text()), sample_id=name, box_px=box,
                    cell_assignment="first sample polygon containing the Xenium cell centroid")

        def build(zdir, crop=crop, meta=meta):
            crop.write(str(zdir))
            (Path(zdir) / META_FILE).write_text(json.dumps(meta, indent=1, default=str))

        f = folder.sample_file(name)
        build_zarr_targz(build, f, workers=workers)
        folder.note(f)
        log.info("sample %s: %d cells -> %s", name, len(mine), f.name)


def points_of_samples(points_parquet, boxes):
    """The transcripts of each box in a file of its own, all written in one pass. Returns their folder."""
    folder = Path(points_parquet).with_name("sample_points")
    if any((read_json(folder / INPUTS) or {}).get(k) != plain(box) for k, box in boxes.items()):
        split_points(points_parquet, boxes, emptied(folder))
        write_json(folder / INPUTS, boxes)
    return folder
