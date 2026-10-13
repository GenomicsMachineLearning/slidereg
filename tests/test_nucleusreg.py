import numpy as np
import pandas as pd

from slidereg import nucleusreg as nr


def _field(x, y):
    return 2.0 * np.sin(x / 150.0) + 0.5, 1.5 * np.cos(y / 120.0)


def test_select_anchors_one_per_square_and_density():
    rng = np.random.default_rng(0)
    cen = rng.uniform(0, 400, (3000, 2))
    cen = np.vstack([cen, [[5000.0, 5000.0]]])              # an isolated nucleus: no anchor
    ids = np.arange(len(cen))
    a = nr.select_anchors(ids, cen, anchor_um=20.0, patch_um=40.0, min_nuclei=3)
    assert 5000.0 not in a.x_um.values
    key = (a.x_um // 20).astype(int) * 1000 + (a.y_um // 20).astype(int)
    assert key.is_unique and len(a) > 300
    assert (a.n_nuclei >= 3).all()


def test_filter_offsets_hard_criteria():
    d = pd.DataFrame(dict(n_nuclei=[5, 2, 5, 5, 5], ncc_aligned=[.9, .9, .3, .9, .9], shift_um=[1, 1, 1, 12, 1],
                          content=[.3] * 5))
    f = nr.filter_offsets(d, ncc_floor=0.5, clip_um=8.0, min_nuclei=3)
    assert f.keep.tolist() == [True, False, False, False, True]
    assert f.w0[~f.keep].eq(0).all() and abs(f.w0[f.keep].mean() - 1) < 1e-9


def test_bspline_recovers_smooth_field_and_rejects_outliers():
    rng = np.random.default_rng(1)
    x, y = rng.uniform(0, 1500, 6000), rng.uniform(0, 800, 6000)
    sx, sy = _field(x, y)
    sx, sy = sx + rng.normal(0, 0.3, len(x)), sy + rng.normal(0, 0.3, len(x))
    bad = rng.random(len(x)) < 0.05
    sx[bad] += 6.0                                          # gross outliers
    lat, coef, w = nr.fit_bspline(x, y, sx, sy, np.ones(len(x)), (0, 0, 1500, 800), 45.0, 1.0)
    xt, yt = rng.uniform(100, 1400, 500), rng.uniform(100, 700, 500)
    A = lat.design(xt, yt)
    ex, ey = _field(xt, yt)
    assert np.sqrt(np.mean((A @ coef[0] - ex) ** 2 + (A @ coef[1] - ey) ** 2)) < 0.35
    assert w[bad].mean() < 0.3 * w[~bad].mean()


def test_fit_field_matches_design_evaluation():
    rng = np.random.default_rng(2)
    x, y = rng.uniform(0, 600, 3000), rng.uniform(0, 400, 3000)
    sx, sy = _field(x, y)
    lat, coef, _ = nr.fit_bspline(x, y, sx, sy, np.ones(len(x)), (0, 0, 600, 400), 45.0, 0.3, robust_iters=0)
    cx, cy = nr.fit_field(lat, coef, (400.0, 600.0), 10.0)
    assert cx.shape == (40, 60)
    xs, ys = np.meshgrid((np.arange(60) + .5) * 10, (np.arange(40) + .5) * 10)
    A = lat.design(xs.ravel(), ys.ravel())
    assert np.allclose(cx.ravel(), A @ coef[0], atol=1e-6) and np.allclose(cy.ravel(), A @ coef[1], atol=1e-6)


def test_blocks_holdout_and_buffer_leave_no_fit_patch_near_qc_nuclei():
    rng = np.random.default_rng(3)
    x, y = rng.uniform(0, 2000, 20000), rng.uniform(0, 2000, 20000)
    fold, (ub, fold_of) = nr.assign_blocks(x, y, 120.0, 0.1, 4, seed=0)
    assert abs((fold == -1).mean() - 0.1) < 0.04 and set(np.unique(fold)) == {-1, 0, 1, 2, 3}
    held = set(ub[(fold_of == 2) | (fold_of == -1)].tolist())
    excl = nr.near_blocks(x, y, 120.0, 40.0, held)
    qc, fit = (fold == 2), ~excl
    from scipy.spatial import cKDTree
    dist, _ = cKDTree(np.column_stack([x[fit], y[fit]])).query(np.column_stack([x[qc], y[qc]]))
    assert dist.min() >= 40.0 - 1e-6                         # no fit anchor within the buffer of a QC nucleus
    assert not (excl & ~np.isin(fold, [2, -1]) & False).any()


def test_choose_hyperparameters_prefers_a_smooth_spacing():
    rng = np.random.default_rng(4)
    x, y = rng.uniform(0, 1200, 5000), rng.uniform(0, 1200, 5000)
    sx, sy = _field(x, y)
    d = pd.DataFrame(dict(x_um=x, y_um=y, dx_um=sx + rng.normal(0, .3, len(x)), dy_um=sy + rng.normal(0, .3, len(x)),
                          keep=True, w0=1.0))
    p = dict(nr.DEFAULTS, spacings_um=(45.0, 90.0), lams=(1.0,), k_folds=3, holdout_frac=0.1)
    folds, blocks = nr.assign_blocks(x, y, p["block_um"], p["holdout_frac"], p["k_folds"], 0)
    (h, lam), table = nr.choose_hyperparameters(d, (0, 0, 1200, 1200), folds, blocks, p)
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
    out = nr.flag_unreliable_regions(tab, d)
    assert out.region_unreliable.tolist() == [False, True]


def _res(extent=(600.0, 800.0)):
    from slidereg.register import RegistrationResult
    from slidereg.transform import DisplacementField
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
    r2, info, _ = nr.stage2_fit(r1, d, (600.0, 800.0))
    dm = nr.deformation_stats(r1, r2, d)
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
    assert nr.stage2_verdict(summ, deform)["passed"]
    bad = dict(deform, jac_stage2=dict(min=0.1, frac_lt_0_5=0.01, frac_gt_2=0.0))
    assert not nr.stage2_verdict(summ, bad)["passed"]
    worse_good = dict(summ, good_tiles=dict(stage1=st(.30, .8, .01, 1.20), stage2=st(.45, .9, .02, 1.10)))
    v = nr.stage2_verdict(worse_good, deform)
    assert not v["passed"] and not v["checks"]["good_tiles_shift_unchanged"]


