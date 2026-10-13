"""Robust coarse pre-alignment from tissue silhouettes.

Intensity-based registration (elastix) can lock onto a wrong local optimum when the tissue is
repetitive (e.g. 20 similar sections on one slide: a wrong pairing is a 2 mm error). Silhouettes
(tissue vs background) are stain-independent, so the best orientation and translation can be found
globally by FFT cross-correlation, and elastix then only has to refine.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import zoom
from scipy.signal import fftconvolve

from .image import Level
from .orient import OPS, apply_op

log = logging.getLogger("slidereg")


@dataclass
class Prealignment:
    op: tuple                 # orientation applied to the moving image
    t_um: tuple               # (x, y): a fixed point p corresponds to the moving point p + t
    score: float              # Pearson correlation of the silhouettes at the best peak (-1..1)
    peak_ratio: float         # best peak / best peak elsewhere (> 1.3 = unambiguous)
    scores: dict              # orientation -> best score


def _mask_on_grid(level: Level, grid_um):
    m = level.tissue_mask().astype(np.float32)
    f = level.spacing_um / grid_um
    return zoom(m, f, order=1) if abs(f - 1) > 1e-3 else m


def _best_peak(fixed_m, moving_m, grid_um, min_overlap=0.6, exclude_um=4000.0):
    """Translation t (um) maximising the Pearson correlation of moving(p + t) with fixed(p) over
    their overlap, where the overlap must cover at least ``min_overlap`` of the fixed image's AREA
    (an area rule, not a tissue rule: otherwise tiny overlaps where a few blobs coincide win).
    Also returns the ratio of the best score to the best score farther than ``exclude_um``."""
    ones_f, ones_m = np.ones_like(fixed_m), np.ones_like(moving_m)
    ff = fixed_m[::-1, ::-1]
    conv = lambda a, b: fftconvolve(a, b, mode="full")
    n = conv(ones_m, ones_f[::-1, ::-1])                     # overlap area (pixels)
    sa = conv(ones_m, ff)                                    # sum of fixed over the overlap
    sb = conv(moving_m, ones_f)                              # sum of moving over the overlap
    sab = conv(moving_m, ff)
    saa = conv(ones_m, ff ** 2)
    sbb = conv(moving_m ** 2, ones_f)
    nn = np.maximum(n, 1.0)
    cov = sab - sa * sb / nn
    var = np.maximum((saa - sa ** 2 / nn) * (sbb - sb ** 2 / nn), 1e-6)
    score = np.where(n >= min_overlap * fixed_m.size, cov / np.sqrt(var), -1.0)
    i, j = np.unravel_index(np.argmax(score), score.shape)
    r = int(exclude_um / grid_um)
    s2 = score.copy()
    s2[max(0, i - r):i + r, max(0, j - r):j + r] = -1.0
    second = max(float(s2.max()), 1e-6)
    t = ((j - (fixed_m.shape[1] - 1)) * grid_um, (i - (fixed_m.shape[0] - 1)) * grid_um)
    return float(score[i, j]), t, float(score[i, j]) / second


def prealign(fixed: Level, moving: Level, orientation="auto", grid_um=20.0,
             min_overlap=0.6) -> Prealignment:
    """Find the orientation (if ``orientation == "auto"``; else the given ``(transpose, k)``) and
    translation that best overlay the two tissue silhouettes. The overlap must cover at least
    ``min_overlap`` of the fixed image's area (lower it for images that only partly overlap)."""
    fm = _mask_on_grid(fixed, grid_um)
    mm = _mask_on_grid(moving, grid_um)
    ops = OPS if orientation == "auto" else [tuple(orientation)]
    res = {}
    for op in ops:
        res[op] = _best_peak(fm, apply_op(mm, op), grid_um, min_overlap)
    best = max(res, key=lambda o: res[o][0])
    score, t, ratio = res[best]
    ranked = sorted(res.items(), key=lambda kv: -kv[1][0])
    if len(ranked) > 1 and ranked[0][1][0] - ranked[1][1][0] < 0.02:
        log.warning("prealign: orientation %s wins by only %.3f over %s; check the overlay",
                    best, ranked[0][1][0] - ranked[1][1][0], ranked[1][0])
    if ratio < 1.3:
        log.warning("prealign: the translation peak is ambiguous (best/second = %.2f); the "
                    "silhouettes may not determine the alignment uniquely", ratio)
    log.info("prealign: orientation %s, translation (%.0f, %.0f) um, score %.3f, peak ratio %.2f",
             best, t[0], t[1], score, ratio)
    return Prealignment(best, t, score, ratio, {str(o): v[0] for o, v in res.items()})
