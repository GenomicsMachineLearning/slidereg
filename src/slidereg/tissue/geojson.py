"""The tissue GeoJSON: names of the pieces, checks of the polygons, safe writing."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np


def piece_name(feature):
    """Name of a piece as shown in the Xenium Explorer and QuPath (``classification.name``, else ``name``)."""
    p = feature.get("properties") or {}
    return (p.get("classification") or {}).get("name") or p.get("name")


def piece_key(v):
    """Piece number as written in the file: 3, "3" and "003" are the same piece."""
    v = str(v).strip()
    return v.zfill(3) if v.isdigit() else v


def load_pieces(geojson):
    """The FeatureCollection and {piece number: [polygons]}."""
    from shapely.geometry import shape

    fc = json.loads(Path(geojson).read_text())
    pieces = {}
    for f in fc["features"]:
        name = piece_name(f)
        if name is None:
            raise ValueError(f"{geojson}: a feature has no name")
        pieces.setdefault(piece_key(name), []).append(shape(f["geometry"]))
    return fc, pieces


def label_point(polygons):
    """(x, y) of a point inside the largest polygon of a piece."""
    p = max(polygons, key=lambda g: g.area).representative_point()
    return round(p.x), round(p.y)


def problems(text, shape0, tissue, names):
    """Checks of the serialised GeoJSON against the image shape, the geometry that must be covered and the expected
    piece names; returns a list of violations (empty = valid)."""
    import shapely
    from shapely.geometry import shape

    feats = json.loads(text)["features"]
    geoms = np.array([shape(x["geometry"]) for x in feats], dtype=object)
    bad = []
    if len({x["id"] for x in feats}) != len(feats):
        bad.append("feature ids are not unique")
    if any(g.geom_type != "Polygon" or len(g.interiors) or not g.is_valid or not g.exterior.is_simple or g.area <= 0
           for g in geoms):
        return bad + ["a feature is not a simple polygon with positive area"]
    b = shapely.total_bounds(geoms)
    if b[0] < 0 or b[1] < 0 or b[2] > shape0[1] or b[3] > shape0[0]:
        bad.append("a polygon leaves the image")
    i, j = shapely.STRtree(geoms).query(geoms, predicate="intersects")
    i, j = i[i < j], j[i < j]
    over = float(shapely.area(shapely.intersection(geoms[i], geoms[j])).sum())      # also non-zero for containment
    if over > 0:
        bad.append(f"polygons overlap by {over} px2")
    t, g = shapely.STRtree(geoms).query(tissue, predicate="intersects")
    missed = float(sum(shapely.area(shapely.difference(tissue[k], shapely.union_all(geoms[g[t == k]])))
                       for k in range(len(tissue))))
    if missed > 1e-6 * sum(t.area for t in tissue):
        bad.append(f"{missed:.0f} px2 of the detected tissue is not covered")
    if {x["properties"]["classification"]["name"] for x in feats} != set(names):
        bad.append("a piece has no polygon")
    return bad


def write_text(out, text):
    """Write a file in one step, so that an interrupted run leaves no half-written file."""
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, out)
