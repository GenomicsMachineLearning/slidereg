"""Sample polygons from a GeoJSON: their names, samples with several pieces, and which sample a cell belongs to."""
import json

import pandas as pd
import pytest

from slidereg.core.polygons import assign_cells, polygons_id, sample_polygons, single_polygons


@pytest.fixture
def geojson(tmp_path):
    square = lambda x: dict(type="Polygon", coordinates=[[[x, 0], [x + 100, 0], [x + 100, 100], [x, 100], [x, 0]]])
    properties = [dict(name="A"), dict(classification=dict(name="B")), dict(name="A", classification=dict(name="ignored")), {}]
    f = tmp_path / "samples.geojson"
    f.write_text(json.dumps(dict(type="FeatureCollection", features=[
        dict(type="Feature", properties=p, geometry=square(200 * i)) for i, p in enumerate(properties)])))
    return f


def test_names_come_from_the_name_or_the_classification(geojson):
    assert list(sample_polygons(geojson)) == ["A", "B", "feature_3"]
    assert list(single_polygons(geojson)) == ["A_part1", "A_part2", "B", "feature_3"]


def test_cells_belong_to_the_polygon_that_holds_their_centre(geojson):
    cells = pd.DataFrame(dict(x_centroid=[25.0, 75.0, 125.0, 225.0], y_centroid=[25.0, 25.0, 25.0, 25.0]))
    names, n = assign_cells(cells, sample_polygons(geojson, in_px_um=0.5))      # 200 units = 100 um
    assert list(names) == ["A", None, "B", "A"] and list(n) == [1, 0, 1, 1]


def test_outlines_are_known_whatever_their_names(geojson):
    d = json.loads(geojson.read_text()) if hasattr(geojson, "read_text") else geojson
    renamed, moved, split = (json.loads(json.dumps(d)) for _ in range(3))
    for f in renamed["features"]:
        f["properties"] = dict(name="x" + str(f["properties"]))                 # other names, the same samples
    moved["features"][0]["geometry"]["coordinates"][0][1][0] += 4
    same = polygons_id(d)
    assert polygons_id(moved) != same and polygons_id(d, in_px_um=0.5) != same and polygons_id(None) is None
    split["features"][-1]["properties"] = dict(name="A")                        # a piece that now belongs to another sample
    assert polygons_id(split) != same
    whole = dict(d, features=d["features"][1:])
    assert polygons_id(dict(d, features=whole["features"][::-1])) == polygons_id(whole)                      # any order
