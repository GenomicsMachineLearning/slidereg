"""Xenium cell / nucleus boundary polygons (cells.parquet-aligned GeoDataFrames) from a Xenium output dir."""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")


# ---------------------------------------------------------------------------- points / polygons



def load_xenium_polygons(xenium_dir, boundaries="cell"):
    """Xenium cell (or nucleus) boundaries as a GeoDataFrame in Xenium um, with a ``cell_id`` column
    (the same ids also label the index, so ``gdf.loc[cell_id]`` works).

    Reads ``cell_boundaries.parquet`` directly (vertices of a cell are consecutive rows).
    """
    import geopandas as gpd
    import pyarrow.parquet as pq
    import shapely

    name = {"cell": "cell_boundaries", "nucleus": "nucleus_boundaries"}[boundaries]
    t = pq.read_table(Path(xenium_dir) / f"{name}.parquet",
                      columns=["cell_id", "vertex_x", "vertex_y"])
    ids = t.column("cell_id").to_pandas()
    codes, uniq = ids.factorize()
    if np.any(np.diff(codes) < 0):                      # vertices of a cell must be contiguous
        order = np.argsort(codes, kind="stable")
        codes = codes[order]
    else:
        order = slice(None)
    xy = np.column_stack([t.column("vertex_x").to_numpy()[order],
                          t.column("vertex_y").to_numpy()[order]])
    rings = shapely.linearrings(xy, indices=codes)
    gdf = gpd.GeoDataFrame({"cell_id": uniq}, geometry=shapely.polygons(rings))
    gdf.index = np.asarray(uniq)
    return gdf


# ------------------------------------------------------------------------------------- imaging



