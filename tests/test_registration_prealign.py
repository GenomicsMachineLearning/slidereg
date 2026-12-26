import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from slidereg import Level
from slidereg.core.orient import apply_op
from slidereg.registration.prealign import prealign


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
    assert pa.peak_ratio > 1.2 and pa.by == "silhouettes"


def test_a_piece_without_a_tissue_edge_is_placed_by_its_nuclear_density():
    """Tissue everywhere, as in a region cut out of a slide: the silhouettes say nothing, dense and loose areas do."""
    rng = np.random.default_rng(1)
    density = gaussian_filter(rng.random((520, 520)).astype(np.float32), 18)
    density = (density - density.min()) / np.ptp(density)
    nuclei = gaussian_filter((rng.random(density.shape) < 0.3 * density).astype(np.float32), 1)
    f, m = nuclei[100:400, 100:380], apply_op(nuclei[70:440, 85:420], (False, 1))      # moving(p + t) = fixed(p), t = (15, 30) pixels
    levels = [Level(a / a.max(), 10.0, 10.0, a.shape, tissue=np.ones(a.shape, bool)) for a in (f, m)]
    pa = prealign(*levels, "auto")
    assert pa.by == "nuclear density" and pa.op == (False, 3) and pa.t_um == pytest.approx((150, 300), abs=20)
    levels[1].tissue = None                                                   # any other silhouette does not change that
    assert prealign(*levels, "auto").t_um == pytest.approx((150, 300), abs=20)


def test_density_fit_tells_a_right_position_from_a_wrong_one():
    from slidereg.core.compose import identity
    from slidereg.registration.prealign import density_fit

    image = _blobs()
    level = Level(image, 20.0, 20.0, image.shape, 0)
    here = identity(level.extent_um, level.px0_um)
    assert density_fit(level, level, here) > 0.99
    here.field.dx = here.field.dx + 800.0
    assert density_fit(level, level, here) < 0.5
    here.field.dx = here.field.dx + 1e6                                         # no overlap at all
    assert np.isnan(density_fit(level, level, here))


def test_rgb_tissue_mask_finds_tissue_on_tinted_background():
    from slidereg.core.channels import rgb_tissue_mask

    rgb = np.empty((200, 300, 3), np.uint8)
    rgb[:] = (231, 223, 245)                             # lavender slide background
    rgb[50:120, 80:220] = (225, 105, 175)                # pink tissue
    m = rgb_tissue_mask(rgb)
    assert m[80, 150] and not m[10, 10] and not m[190, 290]
    assert abs(m.mean() - (70 * 140) / (200 * 300)) < 0.03
    rgb[150:], rgb[140:150] = 0, 255                     # left out by the scanner: black, with a white edge; the most common colour
    rgb[:50, :150] = 0
    assert np.array_equal(rgb_tissue_mask(rgb)[:130], m[:130]) and not rgb_tissue_mask(rgb)[130:].any()


def test_a_part_of_the_tissue_is_found_and_the_nuclear_density_settles_the_orientation():
    """The image shows 40% of a round piece of tissue: its outline fits in more than one orientation, its dense areas do not."""
    rng = np.random.default_rng(3)
    y, x = np.mgrid[:300, :300]
    inside = np.hypot(x - 150, y - 150) < 130
    density = gaussian_filter(rng.random(inside.shape).astype(np.float32), 14)
    density = (density - density.min()) / np.ptp(density) * inside
    nuclei = gaussian_filter((rng.random(density.shape) < 0.05 * inside + 0.3 * density * inside).astype(np.float32), 1)
    part = slice(0, 300), slice(180, 300)
    f, m = nuclei, apply_op(nuclei[part], (False, 2))
    levels = [Level(a / a.max(), 10.0, 10.0, a.shape, tissue=t) for a, t in ((f, inside), (m, apply_op(inside[part], (False, 2))))]
    pa = prealign(*levels, "auto")
    assert pa.op == (False, 2) and pa.t_um == pytest.approx((-1800, 0), abs=20)
