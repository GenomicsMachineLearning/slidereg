"""Pyramid levels that are subsampled (not mean-pooled) have a shifted pixel grid."""
import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter

from slidereg import open_pyramid
from slidereg.core.orient import OPS, oriented_shift, oriented_to_original_um


def _write(path, level0, level1):
    with tifffile.TiffWriter(path, ome=True) as tw:
        tw.write(level0, metadata={"axes": "YX", "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5},
                 subifds=1)
        tw.write(level1, subfiletype=1)


def _base():
    rng = np.random.default_rng(0)
    a = gaussian_filter(rng.random((1024, 1024)).astype(np.float32), 3.0)
    a = (a - a.min()) / (a.max() - a.min())
    return (a * 4000 + 100).astype(np.uint16)


def test_subsampled_level_shift_is_measured(tmp_path):
    a = _base()
    p = tmp_path / "sub.ome.tif"
    _write(p, a, a[::2, ::2])                           # subsampled: centre of pixel i is at 2i+0.5
    lv = open_pyramid(p)
    sx, sy = lv[1].calibrate()
    # true centre = assumed - 0.5 level-0 px = -0.25 um in x and y
    assert sx == pytest.approx(-0.25, abs=0.04) and sy == pytest.approx(-0.25, abs=0.04)


def test_mean_pooled_level_has_no_shift(tmp_path):
    a = _base()
    p = tmp_path / "pool.ome.tif"
    pooled = a.astype(np.float32).reshape(512, 2, 512, 2).mean((1, 3)).astype(np.uint16)
    _write(p, a, pooled)
    sx, sy = open_pyramid(p)[1].calibrate()
    assert abs(sx) < 0.04 and abs(sy) < 0.04


@pytest.mark.parametrize("op", OPS)
def test_oriented_shift_is_the_linear_part(op):
    ext = (300.0, 500.0)
    d = (0.7, -0.3)                                      # shift of the original grid (x, y)
    D = oriented_shift(d, op, ext)
    q = np.array([40.0]), np.array([90.0])
    p = oriented_to_original_um(q[0], q[1], op, ext)
    p2 = oriented_to_original_um(q[0] + D[0], q[1] + D[1], op, ext)
    assert np.allclose([(p2[0] - p[0])[0], (p2[1] - p[1])[0]], d)


def test_refine_removes_a_known_global_offset(tmp_path):
    """Moving image = fixed shifted by 2 px (1 um); an identity transform leaves that offset, and
    refine_translation must measure and remove it."""
    from slidereg import DisplacementField, Pair, RegistrationResult
    from slidereg.qc import fine_summary, refine_translation, run_fine_qc

    a = _base()
    mov = np.roll(a, (2, -2), axis=(0, 1))               # content moved by (+2, -2) px
    fp, mp = tmp_path / "f.ome.tif", tmp_path / "m.ome.tif"
    for p, img in ((fp, a), (mp, mov)):
        with tifffile.TiffWriter(p, ome=True) as tw:
            tw.write(img, metadata={"axes": "YX", "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5})
    ext = (512.0, 512.0)
    zero = DisplacementField(np.zeros((30, 30)), np.zeros((30, 30)), 20.0, (0.0, 0.0))
    res = RegistrationResult(op=(False, 0), field=zero, fixed_extent_um=ext, moving_extent_um=ext,
                             moving_px0_um=0.5, fixed_px0_um=0.5)
    pair = Pair.of(fp, mp, 0, 0)
    before = fine_summary(run_fine_qc(res, pair, n=60, fixed_px_um=0.5))
    assert before["median_um"] > 1.0                      # ~1.41 um (2 px in x and y)
    out = refine_translation(res, pair, n=60)
    assert out.refinement["applied"]
    after = fine_summary(run_fine_qc(out, pair, n=60, fixed_px_um=0.5, seed=3))
    assert after["median_um"] < 0.2
