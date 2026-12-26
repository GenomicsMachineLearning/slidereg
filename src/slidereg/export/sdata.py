"""One SpatialData zarr per slide."""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

META_FILE = "slidereg_final_export.json"                          # in every zarr: what it holds and how it was made
STAINS = "xenium_stains"                                          # image element with the Xenium stains


@dataclass
class MovedImage:
    """An image written on the target grid (``warp.write_image``), or on a grid ``factor`` times as coarse."""

    path: Path
    channels: list
    factor: int = 1


def digest(arr, rows=2048):
    """sha256 of a (C, Y, X) array (zarr or dask), read in row bands: the same value means the same pixels."""
    import hashlib

    h = hashlib.sha256()
    for r in range(0, arr.shape[1], rows):
        band = arr[:, r:r + rows]
        band = band.compute() if hasattr(band, "compute") else np.asarray(band)
        h.update(np.ascontiguousarray(band).tobytes())
    return h.hexdigest()


def write_spatialdata(path, target, channels, work, adata, polygons, points_parquet, features, px_um, scale_factors, meta,
                      moved=None, cell_tables=None):
    """Write the zarr. Coordinate systems: ``global`` = target pixels (identity), ``um`` = target um.

    ``target``: level 0 of the target as a dask array; ``moved``: {element name: ``MovedImage``}; ``cell_tables``: {table
    name: AnnData}, further tables with one row per cell (``obs.label_id``)."""
    import dask.array as da
    import dask.dataframe as dd
    import pandas as pd
    import spatialdata as sd
    from spatialdata.models import Image2DModel, Labels2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import Identity, Scale

    tr = {"global": Identity(), "um": Scale([px_um, px_um], axes=("x", "y"))}
    sf = list(scale_factors)
    dims, chunks = ("c", "y", "x"), (1, 1024, 1024)
    images = dict(
        target=Image2DModel.parse(target, dims=dims, c_coords=list(channels), transformations=tr, scale_factors=sf, chunks=chunks),
        xenium_dapi_stage2=Image2DModel.parse(da.from_zarr(str(work / "xenium_dapi_stage2.zarr"))[None], dims=dims,
                                              c_coords=["DAPI"], transformations=tr, scale_factors=sf, chunks=chunks))
    for name, m in (moved or {}).items():
        to_px = tr if m.factor == 1 else {"global": Scale([m.factor] * 2, axes=("x", "y")),
                                          "um": Scale([m.factor * px_um] * 2, axes=("x", "y"))}
        images[name] = Image2DModel.parse(da.from_zarr(str(m.path)), dims=dims, c_coords=list(m.channels), transformations=to_px,
                                          scale_factors=sf, chunks=chunks)
    labels = {f"{k}_{s}": Labels2DModel.parse(da.from_zarr(str(work / f"{s}_{k}.zarr")), dims=("y", "x"), transformations=tr,
                                              scale_factors=sf, chunks=(1024, 1024))
              for s in ("stage2", "final") for k in ("cell", "nucleus")}
    shapes = {name: ShapesModel.parse(g, transformations=tr) for name, g in polygons.items()}
    pts = dd.read_parquet(str(points_parquet))
    pts["feature_name"] = pts.feature_name.astype(str).astype(pd.CategoricalDtype(features))   # known categories
    points = dict(transcripts=PointsModel.parse(pts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                instance_key="label_id", transformations=tr, sort=True))
    tables = {}
    for name, a in dict(table=adata, **(cell_tables or {})).items():
        a.obs["region"] = pd.Categorical(["cell_final"] * a.n_obs)
        tables[name] = TableModel.parse(a, region="cell_final", region_key="region", instance_key="label_id")
    sdata = sd.SpatialData(images=images, labels=labels, shapes=shapes, points=points, tables=tables)
    sdata.write(str(path), overwrite=True)
    (Path(path) / META_FILE).write_text(json.dumps(meta, indent=1, default=str))
    return sdata
