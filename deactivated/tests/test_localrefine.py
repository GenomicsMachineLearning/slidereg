import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter, map_coordinates

import slidereg as sr
from slidereg import DisplacementField, RegistrationResult
from slidereg.qc import run_fine_qc

PX = 0.5                                              # um/px
N = 2400                                              # 1200 um square


def _texture(seed=0):
    rng = np.random.default_rng(seed)
    a = (rng.random((N, N)) > 0.995).astype(np.float32)
    return gaussian_filter(a, 4.0) * 40 + 0.05 * gaussian_filter(rng.random((N, N)).astype(np.float32), 20)


def _write(path, img):
    with tifffile.TiffWriter(path, ome=True) as tw:
        tw.write(img[None].astype(np.uint16), metadata={"axes": "CYX", "PhysicalSizeX": PX,
                                                        "PhysicalSizeY": PX,
                                                        "Channel": {"Name": ["DAPI"]}})


PERIOD = [400.0, 500.0]


def _deformation(x, y):
    return 3.0 * np.sin(2 * np.pi * y / PERIOD[0]), -2.0 * np.cos(2 * np.pi * x / PERIOD[1])    # (dx, dy) um


def _case(tmp_path, deform=True):
    F = _texture()
    yy, xx = np.mgrid[0:N, 0:N]
    x, y = (xx + .5) * PX, (yy + .5) * PX
    dx, dy = _deformation(x, y) if deform else (0 * x, 0 * y)
    # moving image M(q) = F(q - D(q)), so the fixed point p maps to q = p + D(p)
    M = map_coordinates(F, [yy - dy / PX, xx - dx / PX], order=1, mode="constant")
    M = (M / M.max()) ** 0.8                           # a different intensity relationship
    f, m = tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif"
    _write(f, F / F.max() * 4000)
    _write(m, M * 4000)
    zero = DisplacementField(np.zeros((62, 62)), np.zeros((62, 62)), 20.0, (0.0, 0.0))
    res = RegistrationResult(op=(False, 0), field=zero, fixed_extent_um=(N * PX, N * PX),
                             moving_extent_um=(N * PX, N * PX), moving_px0_um=PX, fixed_px0_um=PX)
    return f, m, res


def _score(res, f, m, seed):
    d = run_fine_qc(res, f, m, 0, 0, n=80, win_um=60.0, seed=seed, fixed_px_um=PX)
    return float(d.shift_um.median()), len(d)


def test_local_refinement_removes_a_smooth_deformation(tmp_path):
    f, m, res = _case(tmp_path)
    before, n = _score(res, f, m, seed=3)
    assert before > 1.5 and n > 30                      # the deformation is large (up to 3 um)
    out = sr.refine_local(res, f, m, 0, 0, win_um=60.0, spacing_um=80.0, sigmas_um=(80, 160, 320),
                          iterations=2, workers=2)
    hist = out.refinement["local"]
    assert hist[0]["applied"] and hist[0]["cv_error_um"] < hist[0]["cv_error_uncorrected_um"]
    after, _ = _score(out, f, m, seed=11)               # independent windows
    assert after < 0.5 * before, (before, after, hist)
    assert res.field.dx.max() == 0                      # the input result is not modified


def test_nothing_to_correct_does_no_harm(tmp_path):
    f, m, res = _case(tmp_path, deform=False)
    before, _ = _score(res, f, m, seed=3)
    out = sr.refine_local(res, f, m, 0, 0, win_um=60.0, spacing_um=80.0, sigmas_um=(80, 160),
                          iterations=1, workers=2)
    after, _ = _score(out, f, m, seed=11)
    assert after <= before + 0.15


def test_holdout_validation_is_conservative_but_shows_the_gain(tmp_path):
    f, m, res = _case(tmp_path)
    h = sr.validate_holdout(res, f, m, 0, 0, win_um=60.0, spacing_um=80.0, sigmas_um=(80, 160, 320),
                            iterations=2, workers=2)
    assert h[0]["stage"] == "before" and len(h) >= 2
    assert h[-1]["median_um"] < 0.7 * h[0]["median_um"]          # a gain at windows never fitted on
    full = sr.refine_local(res, f, m, 0, 0, win_um=60.0, spacing_um=80.0, sigmas_um=(80, 160, 320),
                           iterations=2, workers=2)
    random_after, _ = _score(full, f, m, seed=11)
    assert random_after <= h[-1]["median_um"] + 0.05             # random windows are never worse here


def test_blocked_windows_equal_one_big_block_and_keep_the_input_order(tmp_path):
    from slidereg.qc import fine_patch_qc

    f, m, res = _case(tmp_path)
    fl = sr.open_pyramid(f)
    f_img = fl[0]
    m_img = sr.open_pyramid(m)[0]
    rng = np.random.default_rng(0)
    c = np.column_stack([rng.uniform(100, 1100, 60), rng.uniform(100, 1100, 60)])
    a = fine_patch_qc(res, f_img, 0, m_img, 0, c, win_um=60.0, workers=2, block_um=5000.0)
    b = fine_patch_qc(res, f_img, 0, m_img, 0, c, win_um=60.0, workers=2, block_um=150.0)
    assert len(a) == len(b) == 60 and np.allclose(a.x_um, c[:, 0]) and np.allclose(b.y_um, c[:, 1])
    assert np.allclose(a.dx_um, b.dx_um, atol=1e-6) and np.allclose(a.ncc, b.ncc, atol=1e-6)


def test_the_field_can_be_resampled_to_finer_nodes_without_changing_it():
    gy, gx = np.mgrid[0:12, 0:15]
    f = DisplacementField(0.3 * gx + 0.1 * gy, -0.2 * gy + 1.0, 20.0, (0.0, 0.0))      # linear: exactly representable
    g = f.resampled(10.0)
    assert g.spacing_um == 10.0 and g.dx.shape[0] >= 2 * (12 - 1) + 1
    x, y = np.array([33.0, 100.0, 171.0]), np.array([21.0, 90.0, 150.0])
    assert np.allclose(f(x, y), g(x, y), atol=1e-6)
    assert f.resampled(20.0) is f


def test_a_finer_stage_follows_a_deformation_the_coarse_stage_cannot(tmp_path):
    from slidereg.localrefine import multiscale_schedule

    PERIOD[:] = [120.0, 140.0]                          # the deformation now changes over ~35 um
    try:
        f, m, res = _case(tmp_path)
        coarse = sr.refine_local(res, f, m, 0, 0, win_um=60.0, spacing_um=80.0, sigmas_um=(80, 160, 320),
                                 iterations=2, workers=2)
        sched = [dict(win_um=60.0, spacing_um=80.0, sigmas_um=(80.0, 160.0), iterations=1),
                 dict(win_um=30.0, spacing_um=30.0, sigmas_um=(10.0, 15.0, 20.0, 30.0, 45.0), iterations=3)]
        fine = sr.refine_local(res, f, m, 0, 0, schedule=sched, workers=2)
        assert fine.field.spacing_um < res.field.spacing_um               # nodes were refined for the fine stage
        assert any(h["stage"] == 2 and h["applied"] for h in fine.refinement["local"])
        c, _ = _score(coarse, f, m, seed=11)
        g, _ = _score(fine, f, m, seed=11)
        assert g < 0.5 * c, (c, g, fine.refinement["local"])
    finally:
        PERIOD[:] = [400.0, 500.0]
    assert multiscale_schedule()[1]["spacing_um"] == 40.0
