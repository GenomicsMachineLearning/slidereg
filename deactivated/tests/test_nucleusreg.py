import numpy as np
import pandas as pd

from slidereg import nucleusreg as nr


def test_stage2_figure_roi_selection_picks_worst_and_good_tiles():
    from slidereg.stage2_figure import select_rois
    rng = np.random.default_rng(9)
    rows = []
    for ti, tj, s in [(0, 0, 3.0), (1, 0, 0.2), (2, 0, 0.3), (3, 0, 1.5), (0, 1, 0.25)]:
        for _ in range(40):
            rows.append(dict(cell_id=len(rows), x_um=(ti + rng.random()) * 250, y_um=(tj + rng.random()) * 250,
                             shift1=s, shift2=s / 2, contrast1=0.5, contrast2=1.0))
    held = pd.DataFrame(rows)
    vec = held.assign(keep=True, mag=held.shift1, dx_um=held.shift1, dy_um=0.0)[["cell_id", "x_um", "y_um", "mag", "keep", "dx_um", "dy_um"]]
    sel = select_rois(held, vec, n_bad=2, n_good=2)
    assert sel[sel.kind == "bad"][["ti", "tj"]].values.tolist() == [[0, 0], [3, 0]]
    assert (sel[sel.kind == "good"].shift1 < 0.5).all() and len(sel) == 4
    assert ((sel.cx // 250 == sel.ti) & (sel.cy // 250 == sel.tj)).all()
