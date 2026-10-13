import numpy as np

from slidereg import coherence as co


def _pts(n=600, seed=0, size=300.0):
    return np.random.default_rng(seed).uniform(0, size, (n, 2))


def test_smooth_field_is_coherent_and_noise_is_not():
    P = _pts()
    smooth = np.column_stack([2.0 + 0.8 * np.sin(P[:, 0] / 90.0), 1.0 + 0.8 * np.cos(P[:, 1] / 90.0)])
    rng = np.random.default_rng(1)
    s = co.coherence_summary(P, smooth + rng.normal(0, 0.2, smooth.shape), n_perm=199)
    assert co.is_coherent(s) and s["loo_r2"] > 0.8 and s["morans_i"] > 0.3
    noise = rng.normal(0, 3.0, P.shape)
    n = co.coherence_summary(P, noise, n_perm=49)
    assert not co.is_coherent(n) and n["loo_r2"] < 0.2 and abs(n["morans_i"]) < 0.1


def test_local_direction_and_autocorr_distinguish_aligned_from_random():
    P = _pts(seed=2)
    aligned = np.tile([3.0, 0.0], (len(P), 1)) + np.random.default_rng(3).normal(0, 0.3, P.shape)
    rand = np.random.default_rng(4).normal(0, 3.0, P.shape)
    assert co.local_direction(P, aligned) > 0.8 > co.local_direction(P, rand) + 0.3
    smooth = np.column_stack([np.sin(P[:, 0] / 60.0), np.cos(P[:, 1] / 60.0)]) * 2
    assert co.autocorr(P, smooth)[1] > 0.7 and abs(co.autocorr(P, rand)[1]) < 0.15


def test_finer_bspline_cv_helps_on_a_fine_smooth_field_only():
    P = _pts(n=2500, seed=5, size=400.0)
    fine = np.column_stack([2.5 * np.sin(P[:, 0] / 25.0), 2.5 * np.cos(P[:, 1] / 25.0)])
    rows, base = co.finer_bspline_cv(P, fine + np.random.default_rng(6).normal(0, 0.2, P.shape), np.ones(len(P)),
                                     spacings=(20.0, 90.0), lams=(0.3,))
    err = {r["spacing_um"]: r["held_out_median_um"] for r in rows}
    assert err[20.0] < err[90.0]
    noise = np.random.default_rng(7).normal(0, 2.0, P.shape)
    rows, base = co.finer_bspline_cv(P, noise, np.ones(len(P)), spacings=(20.0, 90.0), lams=(1.0,))
    assert min(r["held_out_median_um"] for r in rows) > 0.85 * base
