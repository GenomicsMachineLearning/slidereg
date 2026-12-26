import numpy as np
import pandas as pd
import pytest
import tifffile

from slidereg import DisplacementField, RegistrationResult
from slidereg.registration.anchors import filter_offsets, select_anchors
from slidereg.registration.bspline import fit_bspline, fit_field
from slidereg.registration.cross_stain import DEFAULTS
from slidereg.registration.fine import deformation_stats, stage2_fit, stage2_verdict
from slidereg.io.source import Pair
from slidereg.registration.nuclei import _check_03
from slidereg.registration.heldout import assign_blocks, choose_hyperparameters, flag_unreliable_regions, near_blocks


def _field(x, y):
    return 2.0 * np.sin(x / 150.0) + 0.5, 1.5 * np.cos(y / 120.0)


def test_select_anchors_one_per_square_and_density():
    rng = np.random.default_rng(0)
    cen = rng.uniform(0, 400, (3000, 2))
    cen = np.vstack([cen, [[5000.0, 5000.0]]])              # an isolated nucleus: no anchor
    ids = np.arange(len(cen))
    a = select_anchors(ids, cen, anchor_um=20.0, patch_um=40.0, min_nuclei=3)
    assert 5000.0 not in a.x_um.values
    key = (a.x_um // 20).astype(int) * 1000 + (a.y_um // 20).astype(int)
    assert key.is_unique and len(a) > 300
    assert (a.n_nuclei >= 3).all()


def test_filter_offsets_hard_criteria():
    d = pd.DataFrame(dict(n_nuclei=[5, 2, 5, 5, 5], ncc_aligned=[.9, .9, .3, .9, .9], shift_um=[1, 1, 1, 12, 1],
                          content=[.3] * 5))
    f = filter_offsets(d, ncc_floor=0.5, clip_um=8.0, min_nuclei=3)
    assert f.keep.tolist() == [True, False, False, False, True]
    assert f.w0[~f.keep].eq(0).all() and abs(f.w0[f.keep].mean() - 1) < 1e-9


def test_bspline_recovers_smooth_field_and_rejects_outliers():
    rng = np.random.default_rng(1)
    x, y = rng.uniform(0, 1500, 6000), rng.uniform(0, 800, 6000)
    sx, sy = _field(x, y)
    sx, sy = sx + rng.normal(0, 0.3, len(x)), sy + rng.normal(0, 0.3, len(x))
    bad = rng.random(len(x)) < 0.05
    sx[bad] += 6.0                                          # gross outliers
    lat, coef, w = fit_bspline(x, y, sx, sy, np.ones(len(x)), (0, 0, 1500, 800), 45.0, 1.0)
    xt, yt = rng.uniform(100, 1400, 500), rng.uniform(100, 700, 500)
    A = lat.design(xt, yt)
    ex, ey = _field(xt, yt)
    assert np.sqrt(np.mean((A @ coef[0] - ex) ** 2 + (A @ coef[1] - ey) ** 2)) < 0.35
    assert w[bad].mean() < 0.3 * w[~bad].mean()


def test_fit_field_matches_design_evaluation():
    rng = np.random.default_rng(2)
    x, y = rng.uniform(0, 600, 3000), rng.uniform(0, 400, 3000)
    sx, sy = _field(x, y)
    lat, coef, _ = fit_bspline(x, y, sx, sy, np.ones(len(x)), (0, 0, 600, 400), 45.0, 0.3, robust_iters=0)
    cx, cy = fit_field(lat, coef, (400.0, 600.0), 10.0)
    assert cx.shape == (40, 60)
    xs, ys = np.meshgrid((np.arange(60) + .5) * 10, (np.arange(40) + .5) * 10)
    A = lat.design(xs.ravel(), ys.ravel())
    assert np.allclose(cx.ravel(), A @ coef[0], atol=1e-6) and np.allclose(cy.ravel(), A @ coef[1], atol=1e-6)


def test_blocks_holdout_and_buffer_leave_no_fit_patch_near_qc_nuclei():
    rng = np.random.default_rng(3)
    x, y = rng.uniform(0, 2000, 20000), rng.uniform(0, 2000, 20000)
    fold, (ub, fold_of) = assign_blocks(x, y, 120.0, 0.1, 4, seed=0)
    assert abs((fold == -1).mean() - 0.1) < 0.04 and set(np.unique(fold)) == {-1, 0, 1, 2, 3}
    held = set(ub[(fold_of == 2) | (fold_of == -1)].tolist())
    excl = near_blocks(x, y, 120.0, 40.0, held)
    qc, fit = (fold == 2), ~excl
    from scipy.spatial import cKDTree
    dist, _ = cKDTree(np.column_stack([x[fit], y[fit]])).query(np.column_stack([x[qc], y[qc]]))
    assert dist.min() >= 40.0 - 1e-6                         # no fit anchor within the buffer of a QC nucleus


def test_choose_hyperparameters_prefers_a_smooth_spacing():
    rng = np.random.default_rng(4)
    x, y = rng.uniform(0, 1200, 5000), rng.uniform(0, 1200, 5000)
    sx, sy = _field(x, y)
    d = pd.DataFrame(dict(x_um=x, y_um=y, dx_um=sx + rng.normal(0, .3, len(x)), dy_um=sy + rng.normal(0, .3, len(x)),
                          keep=True, w0=1.0))
    p = dict(DEFAULTS, spacings_um=(45.0, 90.0), lams=(1.0,), k_folds=3, holdout_frac=0.1)
    folds, blocks = assign_blocks(x, y, p["block_um"], p["holdout_frac"], p["k_folds"], 0)
    (h, lam), table = choose_hyperparameters(d, (0, 0, 1200, 1200), folds, blocks, p)
    assert h in (45.0, 90.0) and len(table) == 2
    assert min(r["cv_error_um"] for r in table) < table[0]["cv_error_uncorrected_um"]


def test_flag_unreliable_regions_flags_incoherent_tiles_only():
    rng = np.random.default_rng(5)
    n = 400
    x = np.r_[rng.uniform(0, 100, n), rng.uniform(100, 200, n)]
    y = rng.uniform(0, 100, 2 * n)
    dx = np.r_[rng.normal(1.0, 0.2, n), rng.normal(0, 6, n)]               # coherent tile, incoherent tile
    d = pd.DataFrame(dict(x_um=x, y_um=y, dx_um=dx, dy_um=np.zeros(2 * n), keep=True, ncc_aligned=0.8))
    tab = pd.DataFrame(dict(x_um=[50.0, 150.0], y_um=[50.0, 50.0]))
    out = flag_unreliable_regions(tab, d)
    assert out.region_unreliable.tolist() == [False, True]


def _res(extent=(600.0, 800.0)):
    ny, nx = int(extent[0] / 10) + 2, int(extent[1] / 10) + 2
    return RegistrationResult(op=(False, 0), field=DisplacementField(np.zeros((ny, nx)), np.zeros((ny, nx)), 10.0, (0.0, 0.0)),
                              fixed_extent_um=extent, moving_extent_um=extent, moving_px0_um=0.25, fixed_px0_um=0.2125)


def test_stage2_fit_removes_a_fine_field_without_folding_and_stays_put_elsewhere():
    rng = np.random.default_rng(8)
    n = 6000
    x, y = rng.uniform(20, 780, n), rng.uniform(20, 580, n)
    sx = np.where(x < 400, 4.0 * np.sin(x / 30.0), 0.0)         # a fine deformation on the left half only
    d = pd.DataFrame(dict(cell_id=np.arange(n), x_um=x, y_um=y, dx_um=sx + rng.normal(0, .2, n),
                          dy_um=rng.normal(0, .2, n), score=0.8, mag=0.0))
    d["keep"], d["w0"] = True, 1.0
    r1 = _res()
    r2, info, _ = stage2_fit(r1, d, (600.0, 800.0))
    dm = deformation_stats(r1, r2, d)
    assert dm["jac_stage2"]["min"] > 0.3 and dm["jac_stage2"]["frac_lt_0_5"] == 0.0
    # the correction cancels the shift on the left and leaves the right half alone
    cx, _ = r2.field(x, y)
    left = x < 380
    assert np.abs((cx - x)[left] + sx[left]).mean() < 0.6 * np.abs(sx[left]).mean()
    assert np.abs((cx - x)[x > 450]).mean() < 0.25


def test_stage2_verdict_requires_tail_gain_good_tiles_unchanged_and_no_fold():
    st = lambda med, p90, g2, c: dict(n=500, median_um=med, p90_um=p90, frac_gt1um=0.1, frac_gt2um=g2, contrast_median=c)
    summ = dict(all=dict(stage1=st(.43, 1.8, .094, 1.17), stage2=st(.38, 1.2, .065, 1.21)),
                good_tiles=dict(stage1=st(.30, .8, .01, 1.20), stage2=st(.30, .8, .01, 1.20)),
                bad_tiles=dict(stage1=st(1.5, 6.0, .4, .7), stage2=st(.5, 2.0, .1, 1.1)))
    deform = dict(jac_stage2=dict(min=0.6, frac_lt_0_5=0.0, frac_gt_2=0.0), corr_um=dict(p99=6.0))
    assert stage2_verdict(summ, deform)["passed"]
    bad = dict(deform, jac_stage2=dict(min=0.1, frac_lt_0_5=0.01, frac_gt_2=0.0))
    assert not stage2_verdict(summ, bad)["passed"]
    worse_good = dict(summ, good_tiles=dict(stage1=st(.30, .8, .01, 1.20), stage2=st(.45, .9, .02, 1.10)))
    v = stage2_verdict(worse_good, deform)
    assert not v["passed"] and not v["checks"]["good_tiles_shift_unchanged"]


@pytest.mark.parametrize("fixed, moving, recipe", [("fluo", "fluo", "codex"), ("fluo", "rgb", "he"), ("rgb", "fluo", "he"),
                                                   ("rgb", "rgb", "codex")])
def test_the_recipe_follows_from_the_stains(tmp_path, monkeypatch, fixed, moving, recipe):
    from slidereg.registration import nuclei

    paths = {}
    for side, kind in (("fixed", fixed), ("moving", moving)):
        paths[side] = tmp_path / f"{side}.ome.tif"
        if kind == "fluo":
            tifffile.imwrite(paths[side], np.zeros((2, 64, 64), np.uint16), ome=True,
                             metadata={"axes": "CYX", "PhysicalSizeX": .5, "PhysicalSizeY": .5, "Channel": {"Name": ["CD3", "Hoechst"]}})
        else:
            tifffile.imwrite(paths[side], np.zeros((64, 64, 3), np.uint8), photometric="rgb")
    pd.DataFrame(dict(cell_id=["a"] * 3, vertex_x=[0., 1, 1], vertex_y=[0., 0, 1])).to_parquet(tmp_path / "nucleus_boundaries.parquet")
    seen = {}
    monkeypatch.setattr(nuclei, "register_same_stain", lambda pair, out, **k: seen.update(recipe="codex", pair=pair))
    monkeypatch.setattr(nuclei, "register_cross_stain", lambda pair, out, **k: seen.update(recipe="he", pair=pair))
    nuclei.register_nuclei(paths["fixed"], paths["moving"], tmp_path / "out", nuclei=tmp_path, fixed_pixel_size_um=.5, moving_pixel_size_um=.5)
    channel = dict(fluo="Hoechst", rgb="hematoxylin")
    assert seen["recipe"] == recipe
    assert (seen["pair"].fixed.channel, seen["pair"].moving.channel) == (channel[fixed], channel[moving])


def test_settings_of_the_other_recipe_are_left_out(tmp_path, monkeypatch, caplog):
    """One command line serves H&E and CODEX images; a misspelled setting is an error for both."""
    from slidereg.registration import nuclei

    tifffile.imwrite(tmp_path / "a.ome.tif", np.zeros((64, 64), np.uint16), ome=True, metadata=dict(axes="YX", Channel=dict(Name=["DAPI"])))
    pd.DataFrame(dict(cell_id=["a"] * 3, vertex_x=[0., 1, 1], vertex_y=[0., 0, 1])).to_parquet(tmp_path / "nucleus_boundaries.parquet")
    seen = []
    monkeypatch.setattr(nuclei, "register_same_stain", lambda pair, out, **k: seen.append(k))
    call = lambda **k: nuclei.register_nuclei(tmp_path / "a.ome.tif", tmp_path / "a.ome.tif", tmp_path / "out", nuclei=tmp_path,
                                              fixed_pixel_size_um=.5, moving_pixel_size_um=.5, **k)
    call(anchor_um=30)
    assert "anchor_um" not in seen[0] and "not used, because only the he recipe has them" in caplog.text and "anchor_um" in caplog.text
    with pytest.raises(TypeError, match="anchor: no setting of the codex recipe"):
        call(anchor=30)
    with pytest.raises(FileNotFoundError):                                      # before anything is registered
        call(geojson=tmp_path / "missing.geojson")
    assert len(seen) == 1


def test_a_fixed_image_without_nuclei_is_refused(tmp_path):
    from slidereg import register_nuclei

    with pytest.raises(FileNotFoundError, match="segment-nuclei"):
        register_nuclei(tmp_path, tmp_path / "moving.tif", tmp_path / "out")


def test_polygons_and_folders_that_do_not_fit(tmp_path, caplog):
    """Checked before the registration starts."""
    import json
    import shutil

    from helpers import known_result, mini_xenium
    from slidereg import register_nuclei

    x, he = mini_xenium(tmp_path), tmp_path / "he.tif"
    shutil.copy(x / "cell_boundaries.parquet", x / "nucleus_boundaries.parquet")
    tifffile.imwrite(he, np.full((1100, 750, 3), 235, np.uint8), photometric="rgb")
    far = dict(type="Feature", properties=dict(name="A"), geometry=dict(type="Polygon", coordinates=[[[80, 120], [150, 120], [150, 240], [80, 240], [80, 120]]]))
    with pytest.raises(ValueError, match="no nucleus lies in any of the sample polygons.* 0.2125 um"):     # drawn in um
        register_nuclei(x, he, tmp_path / "reg", geojson=far, moving_pixel_size_um=0.25)

    res = known_result((False, 0))
    res.fixed_extent_um, res.moving_extent_um, res.fixed_px0_um, res.moving_px0_um = (255.0, 170.0), (275.0, 187.5), 0.2125, 0.25
    file = res.save(tmp_path / "old/stage2") / "transform.json"
    file.write_text(json.dumps(dict(json.loads(file.read_text()), slidereg_version="0.3.0")))
    _check_03(tmp_path / "old", Pair.of(x, he, moving_pixel_size_um=0.25))
    assert "made with slidereg 0.3.0. It is used as it is" in caplog.text
    with pytest.raises(ValueError, match="registration of other images"):
        _check_03(tmp_path / "old", Pair.of(x, he, moving_pixel_size_um=0.5))
    file.write_text(json.dumps(dict(json.loads(file.read_text()), moving_px0_um=0.5)))             # as large, but of coarser pixels
    with pytest.raises(ValueError, match="registration of other images"):
        _check_03(tmp_path / "old", Pair.of(x, he, moving_pixel_size_um=0.25))


def test_one_small_sample_on_a_large_slide(tmp_path):
    from slidereg.registration.nuclei import _check_polygons

    rng = np.random.default_rng(0)
    corners = np.vstack([rng.uniform(0, 1000, (400_000, 2)), [[2000, 2000], [2010, 2000], [2005, 2010]]])       # one nucleus lies apart
    pd.DataFrame(corners, columns=["vertex_x", "vertex_y"]).to_parquet(tmp_path / "nucleus_boundaries.parquet")
    square = lambda x, y: dict(type="Feature", properties=dict(name="A"), geometry=dict(type="Polygon", coordinates=[
        [[x, y], [x + 50, y], [x + 50, y + 50], [x, y + 50], [x, y]]]))
    _check_polygons([square(1980, 1980)], 1.0, tmp_path)
    with pytest.raises(ValueError, match="no nucleus lies in any of the sample polygons"):
        _check_polygons([square(3000, 3000)], 1.0, tmp_path)
