"""Annotations and cells: move GeoJSON polygons through a transform, assign cells to them.

Typical use: ``SampleCoordinates.geojson`` (one polygon per case/sample on a multiplexed slide,
drawn in QuPath on the Xenium image) -> the same polygons on the H&E; and a table saying which
case every Xenium cell belongs to.
"""
from __future__ import annotations


import json
import logging
from pathlib import Path

import numpy as np


log = logging.getLogger("slidereg")

XENIUM_PX_UM = 0.2125


def load_xenium_cells(xenium_dir, columns=("cell_id", "x_centroid", "y_centroid")):
    """Xenium ``cells.parquet`` (centroids in um) as a DataFrame."""
    import pyarrow.parquet as pq

    return pq.read_table(Path(xenium_dir) / "cells.parquet", columns=list(columns)).to_pandas()


def _shapes(geojson, in_px_um):
    """(names, shapely geometries in um) of the features of a parsed GeoJSON dict."""
    import shapely
    from shapely.geometry import shape

    names, geoms = [], []
    for i, f in enumerate(geojson["features"]):
        g = shape(f["geometry"])
        if in_px_um != 1.0:
            g = shapely.transform(g, lambda xy: xy * in_px_um)
        geoms.append(g)
        names.append((f.get("properties") or {}).get("name") or f"feature_{i}")
    return names, geoms


def sample_polygons(geojson, in_px_um=XENIUM_PX_UM):
    """{sample: geometry in um}; the polygons of a sample that has several are united."""
    import shapely

    parts = {}
    for name, g in zip(*_shapes(geojson, in_px_um)):
        parts.setdefault(name, []).append(g)
    return {k: v[0] if len(v) == 1 else shapely.union_all(v) for k, v in parts.items()}


def single_polygons(geojson, in_px_um=XENIUM_PX_UM):
    """{unique name: one Polygon in um}: the polygons of a sample that has several are <sample>_part1, _part2, ..."""
    import shapely

    out = {}
    for name, g in sample_polygons(geojson, in_px_um).items():
        parts = shapely.get_parts(g)
        out.update({name: g} if g.geom_type == "Polygon" else {f"{name}_part{i}": p for i, p in enumerate(parts, 1)})
    return out


def assign_cells(cells, polys_by_name):
    """sample id (first polygon containing the centroid; None if none) and the number of polygons that
    contain it, for every row of ``cells`` (x_centroid, y_centroid in um)."""
    import shapely

    x, y = cells["x_centroid"].to_numpy(), cells["y_centroid"].to_numpy()
    name = np.full(len(cells), None, dtype=object)
    n = np.zeros(len(cells), np.int16)
    for nm, g in polys_by_name.items():
        inside = shapely.contains_xy(g, x, y)
        name[inside & (name == None)] = nm              # noqa: E711  (elementwise on an object array)
        n += inside
    return name, n


def assign_points_to_polygons(x_um, y_um, geojson, in_px_um=XENIUM_PX_UM):
    """Name of the (first) polygon containing each point (None outside every polygon).

    ``geojson``: a path or a parsed dict; its coordinates are in ``in_px_um`` um per unit
    (0.2125 for QuPath annotations drawn on a Xenium image; 1.0 if already um).
    Returns (names array of object, n_overlapping_points).
    """
    import shapely

    gj = json.loads(Path(geojson).read_text()) if not isinstance(geojson, dict) else geojson
    names, geoms = _shapes(gj, in_px_um)
    x, y = np.asarray(x_um, dtype=np.float64), np.asarray(y_um, dtype=np.float64)
    out = np.full(len(x), None, dtype=object)
    hits = np.zeros(len(x), dtype=np.int16)
    for name, g in zip(names, geoms):
        inside = shapely.contains_xy(g, x, y)
        hits += inside
        out[inside & (out == None)] = name                      # noqa: E711  (elementwise on object)
    return out, int((hits > 1).sum())


