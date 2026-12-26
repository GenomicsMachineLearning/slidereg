"""Correct the tissue polygons after the review: cut a polygon that holds several tissues, merge polygons."""
from __future__ import annotations

import json
import logging
import uuid
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from ..core.extras import need
from ..core.parallel import resolve_workers
from .geojson import piece_key, piece_name, problems, write_text
from .segment import SMOOTH_UM, WORK_UM
from .stack import NOMINAL_PX_UM, Stack

log = logging.getLogger("slidereg")

NOTCH_UM = 60.0             # length of the open way into a notch of the outline, at least
RIM_UM = 25.0               # a cut does not run along the empty margin of the outline


def _notches(poly, step, um):
    """Vertex numbers of the notches of the outline, and the length (px) of the open way into each, longest first.

    A notch is the inner end of a cleft or bay: a local maximum along the outline of the shortest way from outside the
    convex hull through the background."""
    from skimage.graph import MCP_Geometric

    x0, y0, x1, y1 = poly.bounds
    corner = np.array([x0, y0]) - 3 * step
    shape = (int((y1 - y0) / step) + 7, int((x1 - x0) / step) + 7)
    body, hull = _raster(poly, corner, step, shape), _raster(poly.convex_hull, corner, step, shape)
    way, _ = MCP_Geometric(np.where(ndi.binary_erosion(body), np.inf, 1.0)).find_costs(
        list(zip(*np.nonzero(~hull & ndi.binary_dilation(hull)))))
    way = ndi.minimum_filter(way, 3) * step                               # a vertex may lie on a body pixel
    xy = np.asarray(poly.exterior.coords)[:-1]
    c, r = ((xy - corner) / step).astype(int).T
    depth = way[r, c]
    depth[~np.isfinite(depth)] = 0
    ring = np.r_[0, np.cumsum(np.hypot(*np.diff(np.asarray(poly.exterior.coords), axis=0).T))]
    out = []
    for i in np.argsort(-depth, kind="stable"):
        if depth[i] * um < NOTCH_UM or len(out) == 30:
            break
        arc = abs(ring[:-1] - ring[i])
        near = np.minimum(arc, ring[-1] - arc) * um < 150                 # along the outline: the two notches of a
        if depth[i] >= depth[near].max() and not near[out].any():         # narrow contact are close in space
            out.append(int(i))
    return out, [float(depth[i]) for i in out]


def _raster(poly, origin, step, shape):
    """Pixels of a grid (corner ``origin``, pixel ``step``, both in full-resolution px) whose centre is in ``poly``."""
    from rasterio.features import rasterize
    from rasterio.transform import Affine

    return rasterize([(poly, 1)], out_shape=shape, transform=Affine(step, 0, origin[0], 0, step, origin[1])) > 0


def _cut_cost(poly, img, origin, step, um):
    """Cost of a cut through each pixel: low where the stain is dark, infinite outside the polygon."""
    m = _raster(poly, origin, step, img.shape[1:])
    inner = ndi.binary_erosion(m)
    if inner.any():
        m = inner                                                         # keeps the line off the outline
    c = np.mean([np.clip(a / max(np.median(a[m]), 1e-6), 0.3, 1.5) for a in img], axis=0)
    rim = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1] * step * um < RIM_UM
    return np.where(m, np.where(rim, np.maximum(c, 1), c), np.inf)


def _starts(poly, cost, points, origin, step):
    """Pixel in which a cut from each outline point starts: the nearest one that is reached without leaving ``poly``
    (the very nearest can lie across a narrow cleft). None if there is none close by."""
    import shapely

    ok = np.argwhere(np.isfinite(cost))
    if len(ok) == 0:
        return [None] * len(points)
    at = (ok[:, ::-1] + 0.5) * step + origin
    out = []
    for p in points:
        near = np.argsort(((at - p) ** 2).sum(1))[:40]
        way = shapely.linestrings(np.stack([np.broadcast_to(p, (len(near), 2)), at[near]], 1))
        # inside, and on the outline only at p
        seen = shapely.covers(poly, way) & (shapely.get_type_id(shapely.intersection(way, poly.exterior)) == 0)
        out.append(tuple(ok[near[np.argmax(seen)]]) if seen.any() else None)
    return out


def _path(poly, cost, a, b, origin, step):
    """Cheapest line between two outline points as full-resolution (x, y) pixel centres, or None."""
    from skimage.graph import MCP_Geometric

    ends = _starts(poly, cost, (a, b), origin, step)
    if None in ends:
        return None
    mcp = MCP_Geometric(cost)
    total, _ = mcp.find_costs([ends[0]], [ends[1]])
    if not np.isfinite(total[ends[1]]):
        return None
    return (np.array(mcp.traceback(ends[1]))[:, ::-1] + 0.5) * step + origin


def _cut_ring(poly, i, j, line):
    """Two polygons of the outline cut from vertex i to vertex j along ``line``. No overlay operation: every vertex is
    kept, so the two share the cut exactly and the neighbours are not touched. None if the line leaves the polygon."""
    from shapely.geometry import LineString, Polygon

    xy = [tuple(p) for p in np.asarray(poly.exterior.coords)[:-1]]
    for tol in (4, 0):                                                    # working-pixel steps -> straight runs
        mid = [tuple(p) for p in np.round(np.asarray(LineString(line).simplify(tol * 4).coords))] if len(line) > 1 \
            else [tuple(np.round(line[0]))]
        mid = [p for p in dict.fromkeys(mid) if p not in (xy[i], xy[j])]
        a, b = min(i, j), max(i, j)
        m = mid if i < j else mid[::-1]                                   # from vertex a to vertex b
        cut = LineString([xy[a], *m, xy[b]])
        one, two = Polygon(xy[a:b + 1] + m[::-1]), Polygon(xy[b:] + xy[:a + 1] + m)
        if cut.is_simple and one.is_valid and two.is_valid and poly.covers(cut) and one.area and two.area \
                and one.intersection(two).area == 0:
            return one, two
    return None


def _best_cut(poly, st, px0, min_area_um2):
    """(score, two parts, found at notches) of the best cut of one polygon in two, or None.

    Two pieces that touch leave a notch in the outline at both ends of the contact. A cut joins two notches along the
    darkest way. Its score is the part of the whole dividing line that is already open, plus how much more convex the two
    parts are than the whole. Without two notches the cheapest cut relative to the size of the smaller part is used."""
    from shapely.geometry import LineString
    from skimage.graph import MCP_Geometric

    level, k = st.level_for(px0, WORK_UM)
    f = st.factors[level] * k
    s = max(1, int(round(14 / (f * px0))))                                # coarse grid for the search
    x0, y0, x1, y1 = poly.bounds
    h, w = (-(-n // k) for n in st.levels[level].shape[-2:])
    c0, r0 = max(int(x0 / f) - 2, 0), max(int(y0 / f) - 2, 0)
    c1, r1 = min(int(np.ceil(x1 / f)) + 2, w), min(int(np.ceil(y1 / f)) + 2, h)
    img = np.array([ndi.gaussian_filter(st.read(g, level, k, (r0, r1, c0, c1)), SMOOTH_UM / (f * px0))
                    for g in st.channels])
    origin = np.array([c0 * f, r0 * f])
    small = np.pad(img, [(0, 0), (0, -img.shape[1] % s), (0, -img.shape[2] % s)], mode="edge")
    small = small.reshape(len(img), small.shape[1] // s, s, small.shape[2] // s, s).mean((2, 4))
    step = f * s
    cost, fine = _cut_cost(poly, small, origin, step, px0), None
    xy = np.asarray(poly.exterior.coords)[:-1]

    def cuts(points, opened):
        found = []
        at = _starts(poly, cost, xy[points], origin, step)
        for a in range(len(points)):
            if at[a] is None:
                continue
            mcp = MCP_Geometric(cost)
            total, _ = mcp.find_costs([at[a]])
            for b in range(a + 1, len(points)):
                if at[b] is None or at[a] == at[b] or not np.isfinite(total[at[b]]):
                    continue
                line = (np.array(mcp.traceback(at[b]))[:, ::-1] + 0.5) * step + origin
                parts = _cut_ring(poly, points[a], points[b], line)
                if parts is None or min(p.area for p in parts) * px0 ** 2 < min_area_um2:
                    continue
                if opened is None:
                    score = -total[at[b]] / np.sqrt(min(p.area for p in parts))
                else:
                    o = 2 * min(opened[a], opened[b])
                    score = o / (o + LineString([xy[points[a]], *line, xy[points[b]]]).length)
                    score += poly.area / sum(p.convex_hull.area for p in parts) - poly.area / poly.convex_hull.area
                found.append((score, points[a], points[b], parts))
        return sorted(found, key=lambda x: -x[0])

    points, opened = _notches(poly, step, px0)
    found, notched = cuts(points, opened), True
    if not found:
        ring = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]      # 32 vertices spread along the outline
        points = sorted({int(np.argmin(abs(ring - d))) for d in np.linspace(0, ring[-1], 32, endpoint=False)})
        found, notched = cuts(points, None), False
    for score, i, j, parts in found:                                      # redraw the best cut at working resolution
        fine = _cut_cost(poly, img, origin, f, px0) if fine is None else fine
        line = _path(poly, fine, xy[i], xy[j], origin, f)
        better = None if line is None else _cut_ring(poly, i, j, line)
        if better and min(p.area for p in better) * px0 ** 2 >= min_area_um2:
            parts = better
        return score, parts, notched
    return None


def _join_polygons(geoms, others):
    """Union of polygons as simple polygons. A hole is filled, unless a piece of ``others`` lies in it: the polygons are
    then left as they are. Polygons that do not touch stay separate."""
    import shapely
    from shapely.geometry import Polygon

    whole = shapely.union_all(np.array(geoms, dtype=object))
    parts = [g for g in shapely.get_parts(whole)]
    filled = [Polygon(g.exterior) for g in parts]
    for g, f in zip(parts, filled):
        if len(g.interiors) and any(f.intersection(o).area > g.intersection(o).area for o in others):
            return list(geoms)
    return filled


def edit_tissues(geojson, tiff=None, split=None, merge=None, out=None, min_area_um2=250_000.0, renumber=True,
                 workers=None):
    """Correct the polygons of ``segment_tissues`` after the review: cut some, merge others.

    ``split``: {piece: number of tissues in it}, e.g. ``{"003": 2, "069": 3}``; needs ``tiff``, the morphology TIFF. The
    cuts join notches of the outline along the darkest way and leave no part below ``min_area_um2``. ``merge``: groups
    of pieces, e.g. ``[("010", "011"), ("020", "021", "022")]``. Merged polygons that do not touch stay separate polygons
    with the same number. All numbers are those of the input file, and each can be used once.

    The other outlines are not changed. ``renumber`` numbers all pieces again from top to bottom; with False only the
    new pieces get other names (``003-1``, ``003-2``; a merged piece keeps the first name). The review flag of an edited
    piece is cleared, or set if a cut had no notches to go by. Writes ``out`` (default: <input>_edited.geojson) and
    returns the FeatureCollection.
    """
    import shapely
    from shapely.geometry import mapping, shape

    need("final", "rasterio")
    geojson = Path(geojson)
    out = Path(out) if out else geojson.with_name(geojson.stem + "_edited.geojson")
    split = {piece_key(k): int(n) for k, n in (split or {}).items()}
    merge = [[piece_key(k) for k in g] for g in (merge or [])]
    fc = json.loads(geojson.read_text())
    pieces = {}
    for x in fc["features"]:
        name = piece_name(x)
        if name is None or x["geometry"]["type"] != "Polygon":
            raise ValueError(f"{geojson}: every feature must be a Polygon with a classification name")
        pieces.setdefault(piece_key(name), []).append(x)
    used = [*split, *(k for g in merge for k in g)]
    if not used:
        raise ValueError("nothing to do: give split and/or merge")
    if missing := [k for k in used if k not in pieces]:
        raise ValueError(f"no such piece in {geojson}: {', '.join(missing)}")
    if twice := sorted({k for k in used if used.count(k) > 1}):
        raise ValueError(f"piece used more than once: {', '.join(twice)}")
    if any(n < 2 for n in split.values()) or any(len(g) < 2 for g in merge):
        raise ValueError("split needs a number of tissues of at least 2, merge at least two pieces")
    if split and tiff is None:
        raise ValueError("split needs the morphology TIFF")
    geoms = {k: [shape(x["geometry"]) for x in v] for k, v in pieces.items()}
    before = [shapely.union_all(v) for v in geoms.values()]
    new = {}                                                              # name -> (polygons, review)

    st, shape0 = (Stack(tiff, resolve_workers(workers)), None) if split else (None, (np.inf, np.inf))
    if st:
        try:
            px0, shape0 = st.px_um or NOMINAL_PX_UM, st.shape0
            for k, n in split.items():
                parts, sure = _join_polygons(geoms[k], [g for o in geoms if o != k for g in geoms[o]]), True
                if len(parts) > n:
                    raise ValueError(f"piece {k} already consists of {len(parts)} separate polygons")
                best = [_best_cut(g, st, px0, min_area_um2) for g in parts]
                while len(parts) < n:
                    # cuts at notches first, then the best score
                    i = max(range(len(parts)), key=lambda i: (-1, 0) if best[i] is None else (best[i][2], best[i][0]))
                    if best[i] is None:
                        raise ValueError(f"piece {k} cannot be cut into {n} parts of at least "
                                         f"{min_area_um2 / 1e6:g} mm2 (min_area_um2)")
                    score, two, notched = best[i]
                    log.info("split %s: %s", k, f"cut between notches, score {score:.2f}"
                             if notched else "no notches, cheapest cut used: check it")
                    sure &= notched
                    parts[i:i + 1] = two
                    if len(parts) < n:
                        best[i:i + 1] = [_best_cut(g, st, px0, min_area_um2) for g in two]
                parts.sort(key=lambda g: (g.bounds[1], g.bounds[0]))
                new.update({f"{k}-{i}": ([g], not sure) for i, g in enumerate(parts, 1)})
        finally:
            st.tf.close()
    for g in merge:
        parts = _join_polygons([x for k in g for x in geoms[k]], [x for o in geoms if o not in g for x in geoms[o]])
        if len(parts) > 1:
            log.info("merge %s: not one simple polygon, kept as %d polygons with the same number", "+".join(g), len(parts))
        new[g[0]] = (parts, False)

    for k in used:
        pieces.pop(k)
    feats = {k: [json.loads(json.dumps(x)) for x in v] for k, v in pieces.items()}
    for k, (parts, review) in new.items():
        feats[k] = [{"type": "Feature", "geometry": json.loads(json.dumps(mapping(g))),
                     "properties": {"objectType": "annotation", "review": review}} for g in parts]
    top = {k: shapely.total_bounds([shape(x["geometry"]) for x in v]) for k, v in feats.items()}
    order = sorted(feats, key=lambda k: (top[k][1], top[k][0]))
    names = {k: f"{i:03d}" if renumber else k for i, k in enumerate(order, 1)}
    features = []
    for k in order:
        for i, x in enumerate(feats[k], 1):
            p = x["properties"]
            p.update(name=names[k], classification={**(p.get("classification") or {}), "name": names[k]})
            if renumber or k in new:
                x["id"] = str(uuid.uuid5(uuid.NAMESPACE_OID, f"slidereg-tissue-{names[k]}-{i}"))
            x["geometry"]["coordinates"] = [[[int(v) if float(v).is_integer() else v for v in p] for p in r]
                                            for r in x["geometry"]["coordinates"]]
            features.append(x)
    result = {**fc, "features": features}
    text = json.dumps(result)
    if bad := problems(text, shape0, before, names.values()):
        old = problems(json.dumps(fc), shape0, before, {(x["properties"].get("classification") or {}).get("name")
                                                         for x in fc["features"]})
        if not old:
            raise RuntimeError(f"edited polygons failed the checks ({'; '.join(bad)}); nothing written")
        log.warning("%s already had problems before the edit, not repaired: %s", geojson, "; ".join(old))
    write_text(out, text)
    for k in split:
        log.info("%s -> %s", k, ", ".join(names[x] for x in order if x.startswith(f"{k}-") and x in new))
    for g in merge:
        log.info("%s -> %s", "+".join(g), names[g[0]])
    log.info("tissues: %d pieces -> %s", len(order), out)
    return result
