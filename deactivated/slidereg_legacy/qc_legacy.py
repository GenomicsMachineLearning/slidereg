"""Functions moved out of slidereg.qc (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import numpy as np
from scipy.ndimage import map_coordinates, uniform_filter
from slidereg.image import Level
from slidereg.loaders import Image, level_from_image, open_pyramid
from slidereg.parallel import resolve_workers
from slidereg.register import RegistrationResult


def patch_ncc(a, b, size=64):
    """Local NCC over size x size windows; returns map, tissue-masked median and 10th pct."""
    m = lambda x: uniform_filter(x, size)
    ma, mb = m(a), m(b)
    cov = m(a * b) - ma * mb
    va, vb = m(a * a) - ma ** 2, m(b * b) - mb ** 2
    ncc = cov / np.sqrt(np.maximum(va * vb, 1e-12))
    tissue = (ma > 0.05) & (mb > 0.05)
    return ncc, float(np.median(ncc[tissue])), float(np.percentile(ncc[tissue], 10))


def checkerboard(a, b, n=16):
    ny, nx = a.shape
    cy, cx = np.mgrid[0:ny, 0:nx]
    return np.where(((cy * n // ny) + (cx * n // nx)) % 2 == 0, a, b)
