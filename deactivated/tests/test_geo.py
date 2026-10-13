import json

import numpy as np
import pandas as pd
import pytest

import slidereg as sr
from slidereg.geo import XENIUM_PX_UM
from test_io_and_apply import known_result


def _geojson(tmp_path):
    # two polygons in Xenium pixels (0.2125 um/px): a square and a long thin rectangle
    sq = [[400, 400], [800, 400], [800, 800], [400, 800], [400, 400]]
    long = [[100, 2000], [2500, 2000], [2500, 2100], [100, 2100], [100, 2000]]
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [sq], "plane": {"z": 9}},
         "properties": {"name": "Case_A", "classification": {"name": "ROI"}, "color": [1, 2, 3]}},
        {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [long]},
         "properties": {"name": "Case_B", "objectType": "annotation"}}]}
    p = tmp_path / "samples.geojson"
    p.write_text(json.dumps(gj))
    return p, gj


def test_transfer_geojson_matches_the_transform(tmp_path):
    res = known_result((False, 0))
    res.moving_extent_um = res.fixed_extent_um
    p, gj = _geojson(tmp_path)
    out = tmp_path / "he.geojson"
    rep = sr.transfer_geojson(p, out, res, to="px")
    new = json.loads(out.read_text())
    # properties, order, extra keys preserved
    assert [f["properties"] for f in new["features"]] == [f["properties"] for f in gj["features"]]
    assert new["features"][0]["geometry"]["plane"] == {"z": 9}
    # a corner vertex lands where the transform puts it (px at the moving scale0 = 2 um)
    c0 = np.array(gj["features"][0]["geometry"]["coordinates"][0][0]) * XENIUM_PX_UM
    want = sr.transform_points(c0[None], res, "px")[0]
    assert np.allclose(new["features"][0]["geometry"]["coordinates"][0][0], want, atol=0.01)
    # the long edge (2400 px = 510 um) was subdivided; vertices only increase
    assert rep["vertices_after"] > rep["vertices_before"]
    assert len(new["features"][1]["geometry"]["coordinates"][0]) > 5


def test_unit_check_flags_a_wrong_unit(tmp_path, caplog):
    res = known_result((False, 0))
    res.moving_extent_um = res.fixed_extent_um
    p, _ = _geojson(tmp_path)
    xdir = tmp_path / "xen"
    xdir.mkdir()
    rng = np.random.default_rng(0)
    # cells inside the square (um: 85..170) and in the long rectangle (um: 21..530 x 425..447)
    x = np.r_[rng.uniform(90, 165, 50), rng.uniform(25, 520, 50)]
    y = np.r_[rng.uniform(90, 165, 50), rng.uniform(426, 446, 50)]
    pd.DataFrame({"cell_id": [f"c{i}" for i in range(100)], "x_centroid": x,
                  "y_centroid": y}).to_parquet(xdir / "cells.parquet")
    rep = sr.transfer_geojson(p, tmp_path / "ok.geojson", res, xenium_dir=xdir)
    assert rep["cell_coverage"] == 1.0
    with caplog.at_level("WARNING"):
        bad = sr.transfer_geojson(p, tmp_path / "bad.geojson", res, in_unit="um", xenium_dir=xdir)
    assert bad["cell_coverage"] < 0.5 and "check in_unit" in caplog.text


def test_cell_case_table(tmp_path):
    p, _ = _geojson(tmp_path)
    xdir = tmp_path / "xen"
    xdir.mkdir()
    pd.DataFrame({"cell_id": ["a", "b", "c"], "x_centroid": [100.0, 300.0, 900.0],
                  "y_centroid": [100.0, 436.0, 900.0]}).to_parquet(xdir / "cells.parquet")
    df = sr.write_cell_case_table(xdir, p, tmp_path / "cases.parquet")
    back = pd.read_parquet(tmp_path / "cases.parquet")
    assert list(back.columns) == ["cell_id", "case"]
    got = back.set_index("cell_id").case
    assert got["a"] == "Case_A" and got["b"] == "Case_B" and pd.isna(got["c"])


def test_polygon_parquet_has_cell_id_and_centroid(tmp_path):
    import geopandas as gpd
    from shapely.geometry import Polygon

    res = known_result((False, 0))
    g = gpd.GeoDataFrame({"cell_id": ["x-1", "y-1"]}, geometry=[
        Polygon([(100, 50), (110, 50), (110, 60)]), Polygon([(200, 80), (212, 80), (212, 92)])])
    out = sr.transform_polygons(g, res, "px")
    out.to_parquet(tmp_path / "cells.parquet", index=False)
    back = gpd.read_parquet(tmp_path / "cells.parquet")
    assert list(back.cell_id) == ["x-1", "y-1"] and {"x_px", "y_px"} <= set(back.columns)
    assert np.allclose(back.x_px, [p.centroid.x for p in back.geometry])
