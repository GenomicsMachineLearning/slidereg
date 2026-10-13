import numpy as np
import pandas as pd

from slidereg.cellanchor import apply_gate


def test_rasterise_smaller_cell_wins_and_ids_kept():
    from slidereg.codexreg import _rasterise_tile

    big = np.array([[0, 0], [10, 0], [10, 10], [0, 10.]])
    small = np.array([[4, 4], [8, 4], [8, 8], [4, 8.]])
    lab, conf = _rasterise_tile([big, small], [0, 1], 0, 0, 12, 12)
    assert set(np.unique(lab)) == {0, 1, 2}
    assert lab[6, 6] == 2 and lab[1, 1] == 1 and conf == 16


def test_anchor_decision_rejects_incoherent_and_accepts_improving_coherent():
    from slidereg.codexreg import anchor_decision

    rng = np.random.default_rng(0)
    n = 3000
    x, y = rng.uniform(0, 400, n), rng.uniform(0, 400, n)
    rep = dict(heldout=dict(all=dict(stage1=dict(median_um=0.30, p90_um=0.8, contrast_median=1.2),
                                     stage2=dict(median_um=0.20, p90_um=0.6, contrast_median=1.25))),
               deformation=dict(jac_stage2=dict(min=0.9, frac_lt_0_5=0.0, frac_gt_2=0.0)))
    noise = pd.DataFrame(dict(x_um=x, y_um=y, dx_um=rng.normal(0, 1, n), dy_um=rng.normal(0, 1, n), keep=True))
    assert anchor_decision(rep, noise)[0] is False
    smooth = noise.assign(dx_um=1.5 * np.sin(x / 80) + rng.normal(0, .2, n), dy_um=1.5 * np.cos(y / 80) + rng.normal(0, .2, n))
    assert anchor_decision(rep, smooth)[0] is True
    worse = dict(rep, heldout=dict(all=dict(stage1=rep["heldout"]["all"]["stage1"], stage2=dict(median_um=0.31, p90_um=0.8, contrast_median=1.2))))
    assert anchor_decision(worse, smooth)[0] is False
