"""Per-sample SpatialData archives in H&E pixel coordinates, and the DAPI fallback to morphology.ome.tif."""
import json

import h5py
import numpy as np
import pandas as pd
import pytest
import tifffile
from shapely.geometry import box

import slidereg as sr
from slidereg.spatialdata_out import assign_cells, inverse_maps, warp_xenium_to_he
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


def test_inverse_maps_invert_the_transform_for_every_orientation():
    for op in [(False, 0), (True, 1), (False, 3), (True, 2)]:
        res = known_result(op)
        res.moving_px0_um = 1.0
        region = (60.0, 80.0, 300.0, 260.0)
        xs, ys = np.array([100.0, 180.0, 250.0]), np.array([120.0, 200.0, 220.0])
        qx, qy = res.to_moving_um(xs, ys)
        qx, qy = np.asarray(qx), np.asarray(qy)
        r0, r1 = int(qy.min()) - 20, int(qy.max()) + 20
        c0, c1 = int(qx.min()) - 20, int(qx.max()) + 20
        rows, cols, PX, PY, valid = inverse_maps(res, region, 4, (r0, r1, c0, c1))
        for x, y, u, v in zip(xs, ys, qx, qy):
            i, j = int(round((v - 0.5 - r0) / 4)), int(round((u - 0.5 - c0) / 4))
            gx, gy = (c0 + cols[j] + 0.5), (r0 + rows[i] + 0.5)
            ex, ey = res.to_moving_um(np.array([PX[i, j]]), np.array([PY[i, j]]))
            assert abs(float(ex[0]) - gx) < 0.2 and abs(float(ey[0]) - gy) < 0.2, (op, x, y)


def test_a_bright_xenium_dot_lands_on_the_matching_h_e_pixel(tmp_path):
    x, he, res = _fixture(tmp_path)
    lv = sr.open_pyramid(x)[0]
    r, c = 600, 400                                          # a Xenium pixel
    px, py = (c + 0.5) * 0.2125, (r + 0.5) * 0.2125
    base = np.zeros((1200, 800), np.uint16)
    base[r - 1:r + 2, c - 1:c + 2] = 3000
    tifffile.imwrite(x / "morphology_focus" / "ch0000_dapi.ome.tif", base[None], ome=True,
                     metadata={"axes": "CYX", "Channel": {"Name": ["DAPI"]}})
    lv = sr.open_pyramid(x)[0]
    qx, qy = res.to_moving_um(np.array([px]), np.array([py]))
    u, v = float(qx[0]) / 0.25, float(qy[0]) / 0.25
    crop = (int(v) - 60, int(v) + 60, int(u) - 60, int(u) + 60)
    out = warp_xenium_to_he(lv, res, (0.0, 0.0, 170.0, 255.0), crop)
    iy, ix = np.unravel_index(np.argmax(out[0]), out[0].shape)
    assert abs((crop[0] + iy + 0.5) - v) < 1.5 and abs((crop[2] + ix + 0.5) - u) < 1.5


def test_assign_cells_first_polygon_and_overlap_count():
    cells = pd.DataFrame({"x_centroid": [10.0, 50.0, 90.0], "y_centroid": [10.0, 10.0, 10.0]})
    who, n = assign_cells(cells, {"A": box(0, 0, 60, 20), "B": box(40, 0, 100, 20)})
    assert list(who) == ["A", "A", "B"] and list(n) == [1, 2, 1]


def test_export_one_archive_per_sample_in_he_pixels(tmp_path):
    import spatialdata as sd  # noqa: F401

    x, he, res = _fixture(tmp_path)
    out = tmp_path / "out"
    r = sr.export_samples_spatialdata(tmp_path / "reg", x, he, tmp_path / "s.geojson", out, "S1",
                                      moving_pixel_size_um=0.25, margin_um=20.0, parallel=1, workers=2,
                                      scale_factors=(2,), tmpdir=tmp_path / "tmp")
    assert sorted(p.name for p in out.glob("*.zarr.tar.gz")) == ["S1__A.zarr.tar.gz", "S1__B.zarr.tar.gz"]
    assert (out / "S1__samples.csv").exists() and all("error" not in z for z in r)
    s = sr.open_sample_targz(out / "S1__B.zarr.tar.gz", tmpdir=tmp_path / "tmp")
    assert set(s.images) == {"he", "morphology"} and set(s.shapes) == {"cell_boundaries", "sample_polygon"}
    t = s["table"]
    assert list(t.obs["cell_id"]) == ["cell1-1", "cell2-1"] and set(t.obs["sample_id"]) == {"B"}
    assert list(s["cell_boundaries"].index) == list(t.obs["cell_id"])
    assert t.n_vars == 4 and t.X[0, 0] == 2 and t.X[1, 0] == 3             # the counts of cell1 and cell2
    assert t.obs["cell_area"].tolist() == [20.0, 30.0]
    # cell centroids in H&E pixels agree with the transform, and the polygons are around them
    cx, cy = res.to_moving_um(np.array([100.0, 120.0]), np.array([150.0, 200.0]))
    assert np.allclose(t.obs["x_he_px"], np.asarray(cx) / 0.25, atol=1e-3)
    geom = s["cell_boundaries"].geometry
    assert abs(geom.iloc[0].centroid.x - float(cx[0]) / 0.25) < 1.0
    assert list(s["morphology"]["scale0"].coords["c"].values) == ["DAPI"]
    meta = json.loads((next((tmp_path / "tmp").rglob("slidereg_metadata.json"))).read_text())
    assert meta["sample_id"] == "B" and meta["he_pixel_size_um"] == 0.25


def test_dapi_falls_back_to_the_z_projection_of_morphology_ome_tif(tmp_path):
    x = tmp_path / "xenium"
    (x / "morphology_focus").mkdir(parents=True)
    (x / "experiment.xenium").write_text(json.dumps({"pixel_size": 0.2125}))
    (x / "morphology_focus" / "ch0000_dapi.ome.tif").write_bytes(b"")           # an empty file
    z = np.zeros((3, 40, 50), np.uint16)
    z[0, 5, 5], z[1, 5, 5], z[2, 20, 30] = 7, 9, 5
    tifffile.imwrite(x / "morphology.ome.tif", z, ome=True, metadata={"axes": "ZYX"})
    lv = sr.open_pyramid(x)
    assert lv[0].channel_names == ["DAPI"] and lv[0].shape == (40, 50)
    w = lv[0].read(0)
    assert w[5, 5] == 9 and w[20, 30] == 5 and w.sum() == 14                    # max over z
