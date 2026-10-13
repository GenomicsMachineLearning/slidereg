import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from slidereg import Level
from slidereg.orient import apply_op
from slidereg.prealign import prealign


def _blobs(shape=(300, 180), seed=0):
    """An asymmetric multi-blob 'tissue' picture (several unequal sections)."""
    rng = np.random.default_rng(seed)
    a = np.zeros(shape, np.float32)
    for _ in range(9):
        y, x = rng.integers(20, shape[0] - 20), rng.integers(20, shape[1] - 20)
        h, w = rng.integers(8, 30), rng.integers(8, 20)
        a[max(0, y - h):y + h, max(0, x - w):x + w] = 1.0
    return gaussian_filter(a, 2.0) * 0.8 + 0.1 * rng.random(shape).astype(np.float32)


@pytest.mark.parametrize("op", [(False, 0), (False, 2), (True, 1), (True, 3)])
def test_prealign_recovers_orientation_and_translation(op):
    spacing = 20.0                                       # um/px, the working grid
    F = _blobs()
    fixed = Level(F, spacing, spacing, F.shape, 0)
    ty, tx = 14, -9                                      # pixels: moving(p + t) = fixed(p)
    from scipy.ndimage import shift as nd_shift

    shifted = nd_shift(F, (ty, tx), order=0)            # content moved by +t, zero fill
    # inverse of apply_op: find the array M with apply_op(M, op) == shifted
    M = next(m for o in [(a, k) for a in (False, True) for k in range(4)]
             if np.array_equal(apply_op(m := apply_op(shifted, o), op), shifted))
    moving = Level(M, spacing, spacing, M.shape, 0)
    pa = prealign(fixed, moving, "auto", grid_um=spacing)
    assert pa.op == op
    assert pa.t_um == pytest.approx((tx * spacing, ty * spacing), abs=spacing)
    assert pa.peak_ratio > 1.2


def test_rgb_tissue_mask_finds_tissue_on_tinted_background():
    from slidereg.channels import rgb_tissue_mask

    rgb = np.empty((200, 300, 3), np.uint8)
    rgb[:] = (231, 223, 245)                             # lavender slide background
    rgb[50:120, 80:220] = (225, 105, 175)                # pink tissue
    m = rgb_tissue_mask(rgb)
    assert m[80, 150] and not m[10, 10] and not m[190, 290]
    assert abs(m.mean() - (70 * 140) / (200 * 300)) < 0.03
