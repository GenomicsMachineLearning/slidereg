"""Small synthetic slides that several tests share."""
import json

import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter

from slidereg import DisplacementField, RegistrationResult


def known_result(op=(True, 1)):
    """T(p) = p + (3, -2) + small sine, fixed extent 400 x 600 um (Y, X)."""
    ny, nx, s = 30, 40, 20.0
    gy, gx = np.mgrid[0:ny, 0:nx]
    f = DisplacementField(3 + 2 * np.sin(gx * s / 150), -2 + 2 * np.cos(gy * s / 120), s, (0.0, 0.0))
    ext = (400.0, 600.0)
    moving_ext = (ext[1], ext[0]) if op[1] % 2 == 1 else ext
    if op[0] and op[1] % 2 == 0:
        moving_ext = ext[::-1]
    return RegistrationResult(op=op, field=f, fixed_extent_um=ext, moving_extent_um=moving_ext,
                              moving_px0_um=2.0, fixed_px0_um=1.0, preset="affine_only")


def mini_xenium(tmp_path, ny=1200, nx=800, px=0.2125):
    x = tmp_path / "xenium"
    (x / "morphology_focus").mkdir(parents=True)
    (x / "experiment.xenium").write_text(json.dumps({"pixel_size": px, "region_name": "R"}))
    rng = np.random.default_rng(0)
    img = (gaussian_filter(rng.random((ny, nx)).astype(np.float32), 3) * 4000).astype(np.uint16)
    with tifffile.TiffWriter(x / "morphology_focus" / "ch0000_dapi.ome.tif", ome=True) as tw:
        tw.write(img[None], metadata={"axes": "CYX", "Channel": {"Name": ["DAPI"]}},
                 subifds=1, photometric="minisblack")
        tw.write(img[None, ::2, ::2], subfiletype=1, photometric="minisblack")
    # three square cells + their centroids (um)
    ids, vx, vy, cxs, cys = [], [], [], [], []
    for k, (cx, cy) in enumerate([(40.0, 50.0), (100.0, 150.0), (120.0, 200.0)]):
        sq = [(cx - 4, cy - 4), (cx + 4, cy - 4), (cx + 4, cy + 4), (cx - 4, cy + 4)]
        ids += [f"cell{k}-1"] * 4
        vx += [p[0] for p in sq]
        vy += [p[1] for p in sq]
        cxs.append(cx); cys.append(cy)
    pd.DataFrame({"cell_id": ids, "vertex_x": vx, "vertex_y": vy, "label_id": 0}).to_parquet(
        x / "cell_boundaries.parquet")
    pd.DataFrame({"cell_id": [f"cell{k}-1" for k in range(3)], "x_centroid": cxs,
                  "y_centroid": cys}).to_parquet(x / "cells.parquet")
    return x


def write_10x(path, barcodes, genes):
    """A minimal cell_feature_matrix.h5 (10x layout): cell i has i+1 counts of every gene."""
    import h5py

    n, g = len(barcodes), len(genes)
    data = np.repeat(np.arange(1, n + 1), g).astype(np.int32)
    with h5py.File(path, "w") as f:
        m = f.create_group("matrix")
        m["barcodes"] = np.array(barcodes, dtype="S")
        m["data"] = data
        m["indices"] = np.tile(np.arange(g), n).astype(np.int64)
        m["indptr"] = (np.arange(n + 1) * g).astype(np.int64)
        m["shape"] = np.array([g, n], dtype=np.int32)
        ft = m.create_group("features")
        ft["id"] = np.array([f"ENSG{i}" for i in range(g)], dtype="S")
        ft["name"] = np.array(genes, dtype="S")
        ft["feature_type"] = np.array(["Gene Expression"] * g, dtype="S")
        ft["genome"] = np.array(["Unknown"] * g, dtype="S")


def export_fixture(tmp_path):
    """The mini Xenium run, an H&E, the known transform between them (``tmp_path/reg``) and two sample polygons (``s.geojson``)."""
    x = mini_xenium(tmp_path)
    write_10x(x / "cell_feature_matrix.h5", [f"cell{k}-1" for k in range(3)], ["G1", "G2", "G3", "G4"])
    pq = pd.read_parquet(x / "cells.parquet")
    pq["cell_area"] = [10.0, 20.0, 30.0]
    pq.to_parquet(x / "cells.parquet")
    rgb = np.full((1100, 750, 3), 235, np.uint8)
    rgb[150:950, 100:650] = (200, 90, 170)
    he = tmp_path / "he.tif"
    tifffile.imwrite(he, rgb, photometric="rgb")
    res = known_result((False, 0))
    res.fixed_extent_um, res.moving_extent_um = (255.0, 170.0), (275.0, 187.5)
    res.fixed_px0_um, res.moving_px0_um = 0.2125, 0.25
    res.save(tmp_path / "reg")
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "A"}, "geometry": {"type": "Polygon", "coordinates": [
            [[100, 100], [400, 100], [400, 400], [100, 400], [100, 100]]]}},
        {"type": "Feature", "properties": {"name": "B"}, "geometry": {"type": "Polygon", "coordinates": [
            [[400, 600], [800, 600], [800, 1100], [400, 1100], [400, 600]]]}}]}
    (tmp_path / "s.geojson").write_text(json.dumps(gj))
    return x, he, res


PX = 0.5
N = 1600                                                     # 800 um square


def nuclei_slide(tmp_path):
    rng = np.random.default_rng(1)
    pts = []
    while len(pts) < 700:                                    # nuclei at least 12 um apart
        p = rng.uniform(60, 740, 2)
        if all(np.hypot(*(p - q)) > 12 for q in pts):
            pts.append(p)
    pts = np.array(pts)
    shift = np.where(pts[:, [0]] < 400, [[3.0, -2.0]], [[0.0, 0.0]])        # hematoxylin offset o (um): left region only
    rr = rng.uniform(3.0, 4.5, len(pts))

    def draw(centres):
        img = np.zeros((N, N), np.float32)
        for (x, y), r in zip(centres, rr):
            yy, xx = np.ogrid[max(int(y / PX) - 20, 0):int(y / PX) + 20, max(int(x / PX) - 20, 0):int(x / PX) + 20]
            img[yy, xx] += np.exp(-(((xx + .5) * PX - x) ** 2 + ((yy + .5) * PX - y) ** 2) / (2 * (r / 1.6) ** 2))
        return gaussian_filter(img, 0.8)

    for name, img in (("fixed", draw(pts)), ("moving", draw(pts + shift))):
        with tifffile.TiffWriter(tmp_path / f"{name}.ome.tif", ome=True) as tw:
            tw.write((img / img.max() * 4000).astype(np.uint16)[None],
                     metadata={"axes": "CYX", "PhysicalSizeX": PX, "PhysicalSizeY": PX, "Channel": {"Name": ["DAPI"]}})
    import geopandas as gpd
    from shapely.geometry import Point

    polys = [Point(x, y).buffer(r, 8) for (x, y), r in zip(pts, rr)]
    gdf = gpd.GeoDataFrame({"cell_id": [f"c{i}-1" for i in range(len(pts))]}, geometry=polys)
    gdf.index = gdf.cell_id.values
    zero = DisplacementField(np.zeros((42, 42)), np.zeros((42, 42)), 20.0, (0.0, 0.0))
    res = RegistrationResult(op=(False, 0), field=zero, fixed_extent_um=(N * PX, N * PX), moving_extent_um=(N * PX, N * PX),
                             moving_px0_um=PX, fixed_px0_um=PX)
    return pts, shift, gdf, res
