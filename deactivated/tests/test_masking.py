"""Quality masks: sharpness scores, the mask object and its use."""
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter
from shapely.geometry import box

from slidereg.masking import QualityMask, _tile_maps


def _texture(seed=0, n=400):
    return np.random.default_rng(seed).random((n, n)).astype(np.float32)


@pytest.mark.parametrize("detector", ["tenengrad", "laplacian"])
def test_a_blurred_image_scores_lower_than_the_sharp_one(detector):
    sharp = gaussian_filter(_texture(), 0.8)
    blurry = gaussian_filter(_texture(), 4.0)
    s1, _, step = _tile_maps(sharp, 1.0, 50, 25, detector=detector)
    s2, _, _ = _tile_maps(blurry, 1.0, 50, 25, detector=detector)
    assert step == 25 and np.median(s1) > 2.5 * np.median(s2)


def test_the_score_does_not_depend_on_the_brightness():
    a = gaussian_filter(_texture(), 1.0)
    s1, _, _ = _tile_maps(a, 1.0, 50, 25)
    s2, _, _ = _tile_maps(5.0 * a + 3.0, 1.0, 50, 25)
    assert np.median(s2) == pytest.approx(np.median(s1), rel=0.1)


def _mask():
    good = np.zeros((40, 80), bool)
    good[:, :40] = True                                         # the left half is usable (grid 12.5 um)
    z = np.zeros_like(good)
    return QualityMask(12.5, good, good, good, z, z, {}, feather_um=25.0)


def test_sampling_the_mask():
    m = _mask()
    assert m.contains(np.array([100.0, 800.0]), np.array([100.0, 100.0])).tolist() == [True, False]
    assert m.weight(np.array([100.0]), np.array([100.0]))[0] == pytest.approx(1.0, abs=0.01)
    assert m.weight(np.array([900.0]), np.array([100.0]))[0] == pytest.approx(0.0, abs=0.01)
    assert 0.2 < m.weight(np.array([500.0]), np.array([100.0]))[0] < 0.8        # soft edge at x = 500 um
    assert m.frac_in_window(np.array([250.0]), np.array([250.0]), 60.0)[0] == pytest.approx(1.0, abs=0.01)
    assert m.frac_in_window(np.array([500.0]), np.array([250.0]), 60.0)[0] == pytest.approx(0.5, abs=0.2)
    assert m.area_fraction(box(100, 100, 300, 300)) == pytest.approx(1.0)
    assert m.area_fraction(box(300, 100, 700, 300)) == pytest.approx(0.5, abs=0.05)


def test_the_good_fraction_of_a_loose_polygon_is_relative_to_its_tissue():
    good = np.zeros((40, 80), bool)
    tissue = np.zeros_like(good)
    tissue[10:30, 10:30] = True                                  # the tissue: x, y 125..375 um
    good[10:30, 10:20] = True                                    # half of it is in focus
    m = QualityMask(12.5, good, good, good, tissue, tissue, {}, feather_um=25.0)
    loose = box(0, 0, 800, 400)                                  # a polygon much larger than the tissue
    assert m.area_fraction(loose) == pytest.approx(0.5, abs=0.05)
    assert m.area_fraction(loose, of="area") < 0.15


def test_weight_grid_equals_pointwise_weight_and_the_mask_roundtrips(tmp_path):
    m = _mask()
    w = m.weight_grid(300.0, 100.0, 2.0, 50, 200)               # 400 x 100 um at 2 um per pixel
    xs = 300.0 + (np.arange(200) + 0.5) * 2.0
    ys = 100.0 + (np.arange(50) + 0.5) * 2.0
    X, Y = np.meshgrid(xs, ys)
    assert np.abs(w - m.weight(X, Y)).max() < 1e-3
    m.save(tmp_path / "m.npz")
    back = QualityMask.load(tmp_path / "m.npz")
    assert back.spacing_um == 12.5 and (back.good == m.good).all() and back.feather_um == 25.0
