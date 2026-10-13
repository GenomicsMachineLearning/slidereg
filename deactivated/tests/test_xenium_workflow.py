"""A miniature Xenium (v6 per-channel morphology file) + H&E pair through the whole workflow."""
import json

import numpy as np
import pandas as pd
import pytest
import tifffile
from scipy.ndimage import gaussian_filter

import slidereg as sr
from test_io_and_apply import known_result


def test_polygons_have_cell_ids_and_cases(tmp_path):
    x = _mini_xenium(tmp_path)
    g = sr.load_xenium_polygons(x)
    assert list(g.cell_id) == ["cell0-1", "cell1-1", "cell2-1"] and len(g) == 3
    res = known_result((False, 0))
    out = sr.transform_polygons(g, res, "px")
    assert {"cell_id", "x_px", "y_px"} <= set(out.columns)
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "A"}, "geometry": {"type": "Polygon", "coordinates": [
            [[100, 100], [400, 100], [400, 400], [100, 400], [100, 100]]]}},      # px: 21..85 um
        {"type": "Feature", "properties": {"name": "B"}, "geometry": {"type": "Polygon", "coordinates": [
            [[400, 600], [800, 600], [800, 1100], [400, 1100], [400, 600]]]}}]}  # px: 85..170 x 128..234
    (tmp_path / "s.geojson").write_text(json.dumps(gj))
    df = sr.write_cell_case_table(x, tmp_path / "s.geojson", tmp_path / "c.parquet")
    assert df.set_index("cell_id").case.to_dict() == {"cell0-1": "A", "cell1-1": "B", "cell2-1": "B"}
