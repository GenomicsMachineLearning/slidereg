"""First alignment of two images: orientation and translation, searched over all positions by FFT cross-correlation.

Intensity-based registration (elastix) can lock onto a wrong local optimum when the tissue is
repetitive (e.g. 20 similar sections on one slide: a wrong pairing is a 2 mm error). Silhouettes
(tissue vs background) are stain-independent, so the best orientation and translation can be found
globally, and elastix then only has to refine. A piece cut out of a larger tissue has no silhouette;
the answer is therefore compared with the nuclear density (the nuclear stain, smoothed until single
nuclei vanish), which decides where it fits clearly better at another place. ``density_fit`` compares
the same densities under a finished transform.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, zoom
from scipy.signal import fftconvolve
from skimage.filters import threshold_otsu

from ..core.image import Level, downsample_mean
from ..core.orient import OPS, apply_op

log = logging.getLogger("slidereg")


@dataclass
class Prealignment:
    op: tuple                 # orientation applied to the moving image
    t_um: tuple               # (x, y): a fixed point p corresponds to the moving point p + t
    score: float              # Pearson correlation at the best peak (-1..1)
    peak_ratio: float         # best peak / best peak elsewhere (> 1.3 = unambiguous)
    scores: dict              # orientation -> best score
    by: str = "silhouettes"   # or "nuclear density"


def _mask_on_grid(level: Level, grid_um):
    m = level.tissue_mask().astype(np.float32)
    f = level.spacing_um / grid_um
    return zoom(m, f, order=1) if abs(f - 1) > 1e-3 else m


def _density_on_grid(level, grid_um):
    a, spacing = downsample_mean(level, grid_um / 2)
    a = gaussian_filter(a, grid_um / spacing)
    f = spacing / grid_um
    return zoom(a, f, order=1) if abs(f - 1) > 1e-3 else a


def density_fit(fixed: Level, moving: Level, res, grid_um=10.0):
    """Correlation of the nuclear densities of both images under the transform ``res``, on the tissue of the fixed image as far as
    the moving one shows it: 0.9 and more for the same stain in the right place, below 0.5 in a wrong one (the outline of the
    tissue, which may fit in several ways, does not count). NaN if they do not overlap."""
    a, b = (_density_on_grid(level, grid_um) for level in (fixed, moving))
    smooth = gaussian_filter(a, 40.0 / grid_um)
    row, column = np.nonzero(smooth > threshold_otsu(smooth))
    u, v = res.to_moving_px((column + 0.5) * grid_um, (row + 0.5) * grid_um, grid_um)
    a, b = a[row, column], map_coordinates(b, [v - 0.5, u - 0.5], order=1, cval=np.nan)
    shown = np.isfinite(b)
    if shown.sum() < 10 or a[shown].std() == 0 or b[shown].std() == 0:
        return np.nan
    return float(np.corrcoef(a[shown], b[shown])[0, 1])


def _score_map(fixed_m, moving_m, min_overlap=0.6):
    """Pearson correlation of moving(p + t) with fixed(p) for every translation t, over their overlap,
    which must cover at least ``min_overlap`` of the fixed image's AREA (an area rule, not a tissue
    rule: otherwise tiny overlaps where a few blobs coincide win)."""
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
    return np.where(n >= min_overlap * fixed_m.size, cov / np.sqrt(var), -1.0)


def _best_peak(fixed_m, moving_m, grid_um, min_overlap=0.6, exclude_um=4000.0):
    """(best score, its translation t in um, ratio to the best score farther than ``exclude_um``)."""
    score = _score_map(fixed_m, moving_m, min_overlap)
    i, j = np.unravel_index(np.argmax(score), score.shape)
    r = int(exclude_um / grid_um)
    s2 = score.copy()
    s2[max(0, i - r):i + r, max(0, j - r):j + r] = -1.0
    second = max(float(s2.max()), 1e-6)
    t = ((j - (fixed_m.shape[1] - 1)) * grid_um, (i - (fixed_m.shape[0] - 1)) * grid_um)
    return float(score[i, j]), t, float(score[i, j]) / second


def possible_overlap(fixed: Level, moving: Level):
    """The largest share of the fixed image's area that the moving one can cover, as it is or turned by 90 degrees."""
    (fy, fx), (my, mx) = fixed.extent_um, moving.extent_um
    return max(min(fy, a) * min(fx, b) for a, b in ((my, mx), (mx, my))) / (fy * fx)


def _score_near(fixed_m, moving_m, t_um, grid_um, min_overlap, reach=5):
    """Best score within ``reach`` grid steps of the translation ``t_um``."""
    score = _score_map(fixed_m, moving_m, min_overlap)
    i, j = (int(round(t / grid_um)) + n - 1 for t, n in zip(t_um[::-1], fixed_m.shape))
    return float(score[max(i - reach, 0):i + reach + 1, max(j - reach, 0):j + reach + 1].max())


def prealign(fixed: Level, moving: Level, orientation="auto", grid_um=20.0,
             min_overlap=None, density_margin=0.2) -> Prealignment:
    """Find the orientation (if ``orientation == "auto"``; else the given ``(transpose, k)``) and
    translation that best overlay the two tissue silhouettes. The overlap must cover at least
    ``min_overlap`` of the fixed image's area (default 0.6, or 80% of what is possible when the moving
    image shows only a part of the fixed one). The nuclear density decides instead if its correlation
    is higher by ``density_margin`` elsewhere, and between orientations that the silhouettes leave open."""
    ops = OPS if orientation == "auto" else [tuple(orientation)]
    if min_overlap is None:
        min_overlap = min(0.6, 0.8 * possible_overlap(fixed, moving))

    def search(image):
        fm, mm = (image(lv, grid_um) for lv in (fixed, moving))
        res = {op: _best_peak(fm, apply_op(mm, op), grid_um, min_overlap) for op in ops}
        return fm, mm, res, max(res, key=lambda o: res[o][0])

    _, _, res, best = search(_mask_on_grid)
    fd, md, dense, best_d = search(_density_on_grid)
    by = "silhouettes"
    fits = {op: _score_near(fd, apply_op(md, op), res[op][1], grid_um, min_overlap)
            for op in ops if res[op][0] > res[best][0] - 0.02}                  # often one; several for a round or a square piece
    best = max(fits, key=fits.get)
    here, *others = sorted(fits.values(), reverse=True)
    if others and here - others[0] < 0.05:
        log.warning("prealign: orientation %s fits hardly better than %s; check the overlay", *sorted(fits, key=fits.get)[:-3:-1])
    if dense[best_d][0] > here + density_margin:
        log.warning("prealign: the position found from the tissue silhouettes does not fit the nuclear density (correlation %.2f, "
                    "%.2f elsewhere); using the density", here, dense[best_d][0])
        by, res, best = "nuclear density", dense, best_d
    score, t, ratio = res[best]
    if ratio < 1.3:
        log.warning("prealign: the translation peak is ambiguous (best/second = %.2f); the "
                    "%s may not determine the alignment uniquely", ratio, by)
    log.info("prealign by %s: orientation %s, translation (%.0f, %.0f) um, score %.3f, peak ratio %.2f",
             by, best, t[0], t[1], score, ratio)
    return Prealignment(best, t, score, ratio, {str(o): v[0] for o, v in res.items()}, by)
