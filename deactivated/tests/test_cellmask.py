"""Cell-structure images: the rasterised cell mask and its use in per-sample registration."""
import numpy as np
import pandas as pd
import pytest

from slidereg.cellmask import CellMask, build_cell_mask


def _xenium_with_cells(tmp_path):
    x = tmp_path / "xenium"
    x.mkdir()
    ids, vx, vy = [], [], []
    for k, (cx, cy) in enumerate([(50.0, 40.0), (120.0, 90.0)]):          # two 10 um squares (um)
        for px_, py_ in [(cx - 5, cy - 5), (cx + 5, cy - 5), (cx + 5, cy + 5), (cx - 5, cy + 5)]:
            ids.append(f"c{k}-1")
            vx.append(px_)
            vy.append(py_)
    pd.DataFrame({"cell_id": ids, "vertex_x": vx, "vertex_y": vy}).to_parquet(x / "cell_boundaries.parquet")
    return x


def test_the_mask_covers_the_cells_and_the_dilation_widens_them(tmp_path):
    x = _xenium_with_cells(tmp_path)
    plain = build_cell_mask(x, (200.0, 300.0), tmp_path / "a.npy", dilate_um=0.0)
    wide = build_cell_mask(x, (200.0, 300.0), tmp_path / "b.npy", dilate_um=3.0)
    a, b = plain.array(), wide.array()
    g = plain.px_um
    inside = (int(40 / g), int(50 / g))                                   # (row, col) of the first cell centre
    assert a[inside] == 1 and a[int(100 / g), int(200 / g)] == 0
    area_a, area_b = a.sum() * g ** 2, b.sum() * g ** 2
    assert area_a == pytest.approx(200.0, rel=0.15)                       # two 10 x 10 um squares
    assert area_b > 2.0 * area_a                                          # +3 um all round: (16 x 16) x 2
    assert b[int(40 / g), int((50 + 5 + 2.0) / g)] == 1                   # 2 um outside the outline: kept
    assert b[int(40 / g), int((50 + 5 + 5.0) / g)] == 0                   # 5 um outside: not


def test_crop_resamples_onto_any_grid(tmp_path):
    x = _xenium_with_cells(tmp_path)
    cm = build_cell_mask(x, (200.0, 300.0), tmp_path / "m.npy", dilate_um=0.0)
    # a 100 x 100 um window starting at (20, 10) um, sampled at 2 um per pixel (a different grid)
    w = cm.crop(20.0, 10.0, 2.0, 50, 50, soft_um=0.0)
    iy, ix = int((40.0 - 10.0) / 2), int((50.0 - 20.0) / 2)             # the first cell centre
    assert w[iy, ix] > 0.9 and w[0, 49] < 0.05 and w.shape == (50, 50)
    soft = cm.crop(20.0, 10.0, 2.0, 50, 50, soft_um=2.0)
    assert 0.0 < soft[iy, ix + 3] < w[iy, ix]                              # smoothed edge
    assert cm.crop(5000.0, 5000.0, 2.0, 10, 10).sum() == 0                 # outside the slide
    assert CellMask(tmp_path / "m.npy").crop(20.0, 10.0, 2.0, 50, 50, 0.0).sum() == pytest.approx(w.sum())


def test_per_sample_registration_runs_on_cell_structure_images(tmp_path):
    import test_samples as ts
    import slidereg as sr

    pre, _ = ts._two_region_slide(tmp_path)
    full = tmp_path / "all.npy"
    np.save(full, np.ones((800, 1600), np.uint8))                           # every pixel is "cell" at 1 um/px
    cm = CellMask(full, 1.0, {"coverage": 1.0})
    out = sr.register_samples(tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", tmp_path / "s.geojson",
                              tmp_path / "out", pre, in_px_um=1.0, global_target_um=1.0, margin_um=60,
                              feather_um=40, parallel=2, workers=4, local_refine=False, cell_mask=cm,
                              cell_mask_kwargs=dict(he=True))
    ps = out.samples["per_sample"]
    assert out.samples["n_accepted"] == 2 and out.samples["cell_mask"]["he"] is True
    assert all(v["cell_mask_coverage"] > 0.95 for v in ps.values())
