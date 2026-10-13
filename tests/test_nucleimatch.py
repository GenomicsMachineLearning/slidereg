"""Per-nucleus matching on a synthetic slide: nuclei shifted by a known amount in two regions."""
import numpy as np
import pandas as pd
import pytest
import tifffile
from scipy.ndimage import gaussian_filter
from shapely.geometry import Point

import slidereg as sr
from slidereg import DisplacementField, RegistrationResult
from slidereg import nucleimatch as nm

PX = 0.5
N = 1600                                                     # 800 um square


def _slide(tmp_path):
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

    polys = [Point(x, y).buffer(r, 8) for (x, y), r in zip(pts, rr)]
    gdf = gpd.GeoDataFrame({"cell_id": [f"c{i}-1" for i in range(len(pts))]}, geometry=polys)
    gdf.index = gdf.cell_id.values
    zero = DisplacementField(np.zeros((42, 42)), np.zeros((42, 42)), 20.0, (0.0, 0.0))
    res = RegistrationResult(op=(False, 0), field=zero, fixed_extent_um=(N * PX, N * PX), moving_extent_um=(N * PX, N * PX),
                             moving_px0_um=PX, fixed_px0_um=PX)
    return pts, shift, gdf, res


def test_each_nucleus_gets_its_own_shift_with_the_right_sign(tmp_path):
    pts, shift, gdf, res = _slide(tmp_path)
    df = nm.match_nuclei(res, None, tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", 0, 0, nuclei=gdf,
                         tile_um=200.0, step_um=150.0, workers=2)
    assert len(df) > 400 and (df.score > 0.5).mean() > 0.95
    left, right = df[df.x_um < 380], df[df.x_um > 420]
    # the H&E content is displaced by o = (+3, -2) um, so the shift that registers it is s = -o = (-3, +2)
    assert left.dx_um.median() == pytest.approx(-3.0, abs=0.3) and left.dy_um.median() == pytest.approx(2.0, abs=0.3)
    assert abs(right.dx_um.median()) < 0.3 and abs(right.dy_um.median()) < 0.3
    assert (left.ncc0 < left.score - 0.05).mean() > 0.8                       # the shift improves the match






