"""Sample polygons (GeoJSON) and which sample a cell belongs to.

Typical input: one polygon per sample on a multiplexed slide, drawn in QuPath or the Xenium Explorer on the Xenium image, or
made by ``segment-tissues``. Coordinates are full-resolution pixels of that image; everything here returns um.
"""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

XENIUM_PX_UM = 0.2125


def read_polygons(geojson):
    """The features of a GeoJSON: a path or parsed; a FeatureCollection, a list of features or a single one. Each has a name in
    ``properties.name``: its own, else its class in QuPath (several of one class are numbered: Tumour_1, Tumour_2, ...), else
    feature_<i>."""
    where = "the polygons"
    if not isinstance(geojson, (dict, list)):
        where, text = geojson, Path(geojson).read_text(encoding="utf-8-sig")
        try:
            geojson = json.loads(text)
        except json.JSONDecodeError as e:
            raise ValueError(f"{where} is no GeoJSON: {e}") from None
    if isinstance(geojson, dict):
        geojson = [geojson] if geojson.get("type") == "Feature" else geojson.get("features")
    if not geojson or not all(isinstance(f, dict) and (f.get("geometry") or {}).get("type") in ("Polygon", "MultiPolygon") for f in geojson):
        raise ValueError(f"{where}: expected a GeoJSON with one or more polygons, and nothing else")
    properties = [f.get("properties") or {} for f in geojson]
    classes = [p.get("name") in (None, "") and (p.get("classification") or {}).get("name") for p in properties]
    count, seen, out = Counter(classes), Counter(), []
    for i, (f, p, c) in enumerate(zip(geojson, properties, classes)):
        seen[c] += 1
        name = (f"{c}_{seen[c]}" if count[c] > 1 else c) if c else f"feature_{i}" if p.get("name") in (None, "") else p["name"]
        out.append(dict(f, properties=dict(p, name=str(name))))
    return out


def _shapes(geojson, in_px_um):
    """(names, shapely geometries in um) of the features of a GeoJSON (``read_polygons``)."""
    import shapely
    from shapely.geometry import shape

    features = read_polygons(geojson)
    geoms = [shapely.transform(shape(f["geometry"]), lambda xy: xy * in_px_um) for f in features]
    return [f["properties"]["name"] for f in features], geoms


def sample_polygons(geojson, in_px_um=XENIUM_PX_UM):
    """{sample: geometry in um}; the polygons of a sample that has several are united."""
    import shapely

    parts = {}
    for name, g in zip(*_shapes(geojson, in_px_um)):
        parts.setdefault(name, []).append(g)
    return {k: v[0] if len(v) == 1 else shapely.union_all(v) for k, v in parts.items()}


def outline_ids(samples):
    """{sample: a short text that changes when its outline does}, for the result of ``sample_polygons``."""
    return {k: hashlib.sha1(_outline(g).encode()).hexdigest()[:16] for k, g in samples.items()}


def polygons_id(geojson, in_px_um=XENIUM_PX_UM):
    """A short text that changes when the outline of a sample changes, not when a sample is renamed. None without polygons."""
    if not geojson:
        return None
    outlines = map(_outline, sample_polygons(geojson, in_px_um).values())
    return hashlib.sha1("|".join(sorted(outlines)).encode()).hexdigest()[:16]


def _outline(geometry):
    """The corners as text, to 0.1 um, wherever the outline begins."""
    import shapely

    return shapely.to_wkt(shapely.normalize(geometry), rounding_precision=1)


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

    names, geoms = _shapes(geojson, in_px_um)
    x, y = np.asarray(x_um, dtype=np.float64), np.asarray(y_um, dtype=np.float64)
    out = np.full(len(x), None, dtype=object)
    hits = np.zeros(len(x), dtype=np.int16)
    for name, g in zip(names, geoms):
        inside = shapely.contains_xy(g, x, y)
        hits += inside
        out[inside & (out == None)] = name                      # noqa: E711  (elementwise on object)
    return out, int((hits > 1).sum())
