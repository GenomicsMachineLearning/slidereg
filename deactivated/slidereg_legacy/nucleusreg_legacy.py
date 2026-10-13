"""Functions moved out of slidereg.nucleusreg (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import copy
import json
import logging
import time
from pathlib import Path
import numpy as np
from slidereg.parallel import resolve_workers


def rescue_measurements(d, res, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                        fixed_pixel_size_um, moving_pixel_size_um, patch_um=80.0, ncc_below=0.7, shift_above=5.0,
                        workers=None):
    """Anchors that match badly with the small patch (NCC after the shift below ``ncc_below``, or an offset above
    ``shift_above`` um: a small patch holds too little structure to find a large offset) are measured again with a
    larger ``patch_um`` patch on the same cell; the larger measurement replaces the first one where its NCC after the
    shift is better by at least 0.05. Adds the column ``patch_um`` (the patch each offset comes from). Still ONE
    match -> filter -> fit pass: this only chooses the patch size per anchor."""
    d = d.copy()
    d["patch_um"] = 40.0
    bad = (d.ncc_aligned.fillna(0) < ncc_below) | (d.shift_um > shift_above)
    if not bad.any():
        return d
    cand = d.loc[bad, ["cell_id", "x_um", "y_um", "n_nuclei"]]
    r = measure_anchors(res, cand, fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                        fixed_pixel_size_um, moving_pixel_size_um, patch_um, workers)
    r = r.set_index("cell_id")
    ix = d.index[bad & d.cell_id.isin(r.index)]
    better = r.loc[d.loc[ix, "cell_id"], "ncc_aligned"].fillna(0).values > d.loc[ix, "ncc_aligned"].fillna(0).values + 0.05
    ix = ix[better]
    for c in ("dx_um", "dy_um", "shift_um", "ncc", "ncc_aligned", "content"):
        d.loc[ix, c] = r.loc[d.loc[ix, "cell_id"], c].values
    d.loc[ix, "patch_um"] = patch_um
    log.info("%d of %d anchors re-measured with a %.0f um patch; %d replaced", int(bad.sum()), len(d), patch_um, len(ix))
    return d
