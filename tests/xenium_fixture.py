"""Shared test fixture: a mini Xenium run with a 10x feature matrix, an H&E TIFF, a known transform and sample polygons."""
import json

import h5py
import numpy as np
import pandas as pd
import tifffile

from test_io_and_apply import known_result
from test_xenium_workflow import _mini_xenium


def _write_10x(path, barcodes, genes):
    """A minimal cell_feature_matrix.h5 (10x layout): cell i has i+1 counts of every gene."""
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


def _fixture(tmp_path):
    x = _mini_xenium(tmp_path)
    _write_10x(x / "cell_feature_matrix.h5", [f"cell{k}-1" for k in range(3)], ["G1", "G2", "G3", "G4"])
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
