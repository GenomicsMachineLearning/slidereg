"""Functions moved out of slidereg.nucleimatch (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import copy
import logging
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from slidereg.parallel import resolve_workers


def nucleus_field(df, extent_um, sigma_um=15.0, spacing_um=10.0, clip_um=6.0, score_floor=0.5, evidence_per_um2=2e-3):
    """Smooth the per-nucleus shifts into a correction field on a ``spacing_um`` grid (the same convention as
    ``refine_local``: (cx, cy) maps of the shift s, to be used as T'(p) = T(p - s)). Weights: max(score - score_floor, 0);
    nuclei whose own shift exceeds ``clip_um`` are ignored (a content mismatch, not a deformation). The correction fades
    out where the weight per um^2 is below ``evidence_per_um2`` (about 3 nuclei within one sigma)."""
    from .localrefine import _smooth

    ny, nx = int(extent_um[0] // spacing_um), int(extent_um[1] // spacing_um)
    jj = np.clip((df.y_um.values / spacing_um - .5).round().astype(int), 0, ny - 1)
    ii = np.clip((df.x_um.values / spacing_um - .5).round().astype(int), 0, nx - 1)
    w = np.clip(df.score.values - score_floor, 0, None) * (np.hypot(df.dx_um.values, df.dy_um.values) < clip_um)
    sy, sx, sw = (np.zeros((ny, nx)) for _ in range(3))
    np.add.at(sy, (jj, ii), w * df.dy_um.values)
    np.add.at(sx, (jj, ii), w * df.dx_um.values)
    np.add.at(sw, (jj, ii), w)
    cx, cy = _smooth(sy, sx, sw, sigma_um / spacing_um, evidence_per_um2 * spacing_um ** 2)
    return cx, cy


def predict_at(cx, cy, spacing_um, x_um, y_um):
    """The field (cx, cy) at positions, bilinearly."""
    from scipy.ndimage import map_coordinates

    co = [np.asarray(y_um) / spacing_um - .5, np.asarray(x_um) / spacing_um - .5]
    return (map_coordinates(cx, co, order=1, mode="nearest"), map_coordinates(cy, co, order=1, mode="nearest"))


def refine_nuclei(res, df, sigma_um=15.0, spacing_um=10.0, clip_um=6.0, max_correction_um=8.0, score_floor=0.5,
                  evidence_per_um2=2e-3):
    """Fold the smoothed per-nucleus shifts into the transform; returns a new ``RegistrationResult`` (its field is
    resampled to ``spacing_um`` nodes first, if coarser). ``refinement['nuclei']`` records the settings."""
    from .localrefine import _apply

    out = copy.deepcopy(res)
    if out.field.spacing_um > spacing_um + 1e-9:
        out.field = out.field.resampled(spacing_um)
    cx, cy = nucleus_field(df, res.fixed_extent_um, sigma_um, spacing_um, clip_um, score_floor, evidence_per_um2)
    out = _apply(out, cx, cy, spacing_um, max_correction_um)
    out.refinement = dict(res.refinement, nuclei=dict(sigma_um=sigma_um, spacing_um=spacing_um, clip_um=clip_um,
                                                      max_correction_um=max_correction_um, n_nuclei=int(len(df))))
    return out


def holdout_predictions(df, extent_um, block_um=40.0, sigma_um=15.0, spacing_um=10.0, clip_um=6.0, score_floor=0.5):
    """Predict the shift of every nucleus from the nuclei of the OTHER blocks of a checkerboard of ``block_um``
    squares (fold = parity of the block). Returns a DataFrame cell_id, x_um, y_um, dx_um, dy_um (the prediction),
    only for nuclei with some evidence around."""
    import pandas as pd

    fold = ((np.floor(df.x_um / block_um) + np.floor(df.y_um / block_um)) % 2).astype(int).values
    parts = []
    for test in (0, 1):
        tr, te = df[fold != test], df[fold == test]
        cx, cy = nucleus_field(tr, extent_um, sigma_um, spacing_um, clip_um, score_floor)
        px_, py_ = predict_at(cx, cy, spacing_um, te.x_um.values, te.y_um.values)
        parts.append(pd.DataFrame(dict(cell_id=te.cell_id.values, x_um=te.x_um.values, y_um=te.y_um.values,
                                       dx_um=px_, dy_um=py_)))
    return pd.concat(parts, ignore_index=True)


def cell_shifts(df, sigma_um=10.0, clip_um=6.0, score_floor=0.5, leave_self_out=False, min_weight=0.5):
    """One smoothed shift per nucleus: the Gaussian-weighted mean (``sigma_um``) of the shifts of the nuclei around it.

    This is the correction to use for CELLS: the displacement left after registration changes over about 10 to 20 um,
    too fast for any field estimated from windows, but neighbouring nuclei share it (a leave-one-out consensus of the
    nuclei within 10 um explains 56 to 62% of the variance of a nucleus' own shift). The own measurement is noisy
    (about 0.3 to 0.4 um), the smoothed value is not. Weights: max(score - score_floor, 0); nuclei whose own shift
    exceeds ``clip_um`` are ignored. ``leave_self_out``: the nucleus does not contribute to its own value (a
    prediction, for validation). A nucleus whose neighbours carry less total weight than ``min_weight`` (its own
    included, unless left out) gets no shift (NaN). Returns a DataFrame cell_id, dx_um, dy_um (the shift s of
    ``refine_local``: the cell is moved as T(p - s))."""
    import pandas as pd
    from scipy.spatial import cKDTree

    P = df[["x_um", "y_um"]].values
    O = df[["dx_um", "dy_um"]].values
    w = np.clip(df.score.values - score_floor, 0, None) * (np.hypot(*O.T) < clip_um)
    tree = cKDTree(P)
    nb = tree.query_ball_point(P, 3.0 * sigma_um)
    out = np.full((len(df), 2), np.nan)
    for i, ix in enumerate(nb):
        ix = np.asarray(ix)
        if leave_self_out:
            ix = ix[ix != i]
        if ix.size == 0:
            continue
        d2 = ((P[ix] - P[i]) ** 2).sum(axis=1)
        ww = w[ix] * np.exp(-d2 / (2 * sigma_um ** 2))
        tot = ww.sum()
        if tot >= min_weight * 0.1:                 # (weights are scores - 0.5, at most 0.5)
            out[i] = (ww[:, None] * O[ix]).sum(axis=0) / tot
    return pd.DataFrame(dict(cell_id=df.cell_id.values, dx_um=out[:, 0], dy_um=out[:, 1]))
