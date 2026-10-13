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


def test_cell_shifts_smooth_the_noise_and_leave_self_out_is_a_prediction(tmp_path):
    pts, shift, gdf, res = _slide(tmp_path)
    df = nm.match_nuclei(res, None, tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", 0, 0, nuclei=gdf,
                         tile_um=200.0, step_um=150.0, workers=2)
    cs = nm.cell_shifts(df, sigma_um=12.0)
    m = df.merge(cs, on="cell_id", suffixes=("", "_s"))
    left = m[m.x_um < 360]
    assert left.dx_um_s.median() == pytest.approx(-3.0, abs=0.2)
    assert left.dx_um_s.std() < left.dx_um.std() + 1e-6                       # smoothing does not add noise
    loo = nm.cell_shifts(df, sigma_um=12.0, leave_self_out=True).dropna()
    assert len(loo) > 300 and np.nanmedian(loo.dx_um[df.set_index("cell_id").loc[loo.cell_id].x_um.values < 360]) == pytest.approx(-3.0, abs=0.3)


def test_refined_transform_and_moved_polygons_remove_the_shift(tmp_path):
    pts, shift, gdf, res = _slide(tmp_path)
    kw = dict(tile_um=200.0, step_um=150.0, workers=2)
    df = nm.match_nuclei(res, None, tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", 0, 0, nuclei=gdf, **kw)
    out = nm.refine_nuclei(res, df, sigma_um=15.0, spacing_um=10.0, evidence_per_um2=2e-4)   # this slide is sparse
    assert out.field.spacing_um == 10.0 and out.refinement["nuclei"]["sigma_um"] == 15.0
    again = nm.match_nuclei(out, None, tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", 0, 0, nuclei=gdf, **kw)
    left = again[again.x_um < 340]
    assert np.hypot(left.dx_um, left.dy_um).median() < 0.5 < np.hypot(df[df.x_um < 340].dx_um, df[df.x_um < 340].dy_um).median()
    # a cell moved by its own shift: with a zero field and no rotation T(p - s) = p - s
    cs = nm.cell_shifts(df, sigma_um=12.0)
    moved = sr.transform_polygons(gdf, res, "um", add_centroid=True, cell_shifts=cs)
    row = moved.iloc[0]
    s0 = cs.set_index("cell_id").loc[row.cell_id]
    c0 = gdf.geometry.iloc[0].centroid
    if np.isfinite(s0.dx_um):
        assert row.x_um == pytest.approx(c0.x - s0.dx_um, abs=1e-6) and row.y_um == pytest.approx(c0.y - s0.dy_um, abs=1e-6)
    plain = sr.transform_polygons(gdf, res, "um", add_centroid=True)
    assert plain.x_um.iloc[0] == pytest.approx(c0.x, abs=1e-6)


def test_holdout_predictions_use_only_the_other_blocks():
    rng = np.random.default_rng(0)
    n = 4000
    df = pd.DataFrame(dict(cell_id=[f"c{i}" for i in range(n)], x_um=rng.uniform(0, 400, n), y_um=rng.uniform(0, 400, n)))
    df["dx_um"] = 2.0 * (df.x_um > 200) + rng.normal(0, 0.2, n)                   # a step in x at 200 um
    df["dy_um"] = 0.0
    df["score"] = 0.9
    pr = nm.holdout_predictions(df, (400.0, 400.0), block_um=40.0, sigma_um=15.0, spacing_um=10.0)
    far = pr[(pr.x_um < 150) | (pr.x_um > 250)]
    assert abs(far[far.x_um > 250].dx_um.median() - 2.0) < 0.3 and abs(far[far.x_um < 150].dx_um.median()) < 0.3
    assert len(pr) == n
