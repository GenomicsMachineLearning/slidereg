"""Pyramid level pixel size: taken from the downsample factor, not the (rounded or cropped) shape ratio, and
checked against the image content when the level is calibrated.

Regression for an iSyntax -> OME-TIFF H&E whose levels are exact 2**k binnings cropped at the edge
(99842 -> 24954 px at 4x): the shape ratio mis-scaled the registration levels by 0.03-0.06%, >10 um across the slide.
"""
import logging

import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter

from slidereg import open_pyramid
from slidereg.io.images import measure_level_shift
from slidereg.io.tiff import level_factor, warn_cropped_levels


def _base(n=1024):
    rng = np.random.default_rng(0)
    a = gaussian_filter(rng.random((n, n)).astype(np.float32), 3.0)
    a = (a - a.min()) / (a.max() - a.min())
    return (a * 4000 + 100).astype(np.uint16)


def _pool(a, f):
    ny, nx = a.shape[0] // f, a.shape[1] // f
    return a[:ny * f, :nx * f].astype(np.float32).reshape(ny, f, nx, f).mean((1, 3)).astype(np.uint16)


def _write(path, levels, px=0.5):
    with tifffile.TiffWriter(path, ome=True) as tw:
        tw.write(levels[0], metadata={"axes": "YX", "PhysicalSizeX": px, "PhysicalSizeY": px},
                 subifds=len(levels) - 1)
        for lv in levels[1:]:
            tw.write(lv, subfiletype=1)


@pytest.mark.parametrize("shape0, shape, f", [
    ((105344, 54034), (13168, 6754), 8),      # Xenium: floor(54034 / 8)
    ((57858, 99842), (28929, 49921), 2),      # exact
    ((1001, 1001), (501, 501), 2),            # ceil
])
def test_rounded_levels_are_exact_and_quiet(shape0, shape, f, caplog):
    with caplog.at_level(logging.WARNING, logger="slidereg"):
        assert level_factor(shape0, shape) == f
    assert not caplog.records


@pytest.mark.parametrize("shape, f", [((28925, 49917), 2), ((14458, 24954), 4), ((7225, 12473), 8),
                                      ((1801, 3113), 32)])
def test_cropped_levels_snap_to_the_factor(shape, f):
    """The real Run2 H&E level shapes (level 0 57858 x 99842)."""
    assert level_factor((57858, 99842), shape) == f
    assert warn_cropped_levels("he.tif", [(57858, 99842), shape])[0][:2] == (1, f)


def test_non_whole_number_level_keeps_the_ratio_with_a_warning(caplog):
    with caplog.at_level(logging.WARNING, logger="slidereg"):
        assert level_factor((1000, 1000), (667, 667)) == pytest.approx(1000 / 667)
    assert "not a whole-number downsample" in caplog.text


def test_cropped_pyramid_level_gets_the_exact_pixel_size(tmp_path, caplog):
    a = _base()
    p = tmp_path / "cropped.ome.tif"
    _write(p, [a, _pool(a, 2)[:508, :506], _pool(a, 4)[:254, :253]])
    with caplog.at_level(logging.WARNING, logger="slidereg"):
        lv = open_pyramid(p)
        open_pyramid(p)
    assert [im.px_um for im in lv] == [0.5, 1.0, 2.0]
    assert caplog.text.count("cropped at the edge") == 1           # one warning per file


def test_calibrate_corrects_a_mis_stated_level_scale(tmp_path, caplog):
    a = _base()
    p = tmp_path / "pool.ome.tif"
    _write(p, [a, _pool(a, 2)])
    lv = open_pyramid(p)
    lv[1].px_um = 1.0 * 1.005                         # 0.5% too coarse: 2.6 um across the 512 um level
    with caplog.at_level(logging.WARNING, logger="slidereg"):
        sx, sy = lv[1].calibrate(n=16, win=64)
    assert "stated pixel size is off" in caplog.text
    assert lv[1].px_um == pytest.approx(1.0, rel=2e-4)
    assert abs(sx) < 0.05 and abs(sy) < 0.05       # mean-pooled: no grid shift


def test_calibrate_leaves_a_correct_scale_alone(tmp_path, caplog):
    a = _base()
    p = tmp_path / "pool.ome.tif"
    _write(p, [a, _pool(a, 2)])
    lv = open_pyramid(p)
    with caplog.at_level(logging.WARNING, logger="slidereg"):
        lv[1].calibrate(n=16, win=64)
    assert lv[1].px_um == 1.0
    assert "off by" not in caplog.text


@pytest.mark.parametrize("wrong, calibrated", [(0.15, True), (0.6, False)])
def test_calibrate_leaves_out_a_few_windows_that_do_not_fit(tmp_path, caplog, wrong, calibrated):
    """The level is shifted by 2 of its pixels; a part of it shows something else."""
    a = _base()
    level = np.roll(_pool(a, 2), (-2, -2), axis=(0, 1))
    rows = int(wrong * len(level))
    level[:rows] = np.roll(level[:rows], (0, 9), axis=(0, 1))
    p = tmp_path / "shifted.ome.tif"
    _write(p, [a, level])
    lv = open_pyramid(p)
    with caplog.at_level(logging.INFO, logger="slidereg"):
        shift = lv[1].calibrate(n=16, win=64)
    assert shift == pytest.approx((2.0, 2.0) if calibrated else (0.0, 0.0), abs=0.1)
    assert ("not calibrated" in caplog.text) != calibrated
    assert lv[1].px_um == 1.0


@pytest.mark.parametrize("black", [0, 0.4])
def test_calibrate_with_a_black_area(tmp_path, caplog, black):
    """Black counts as the strongest stain. It must not hide the tissue: the level is shifted by 2 of its pixels."""
    a = (_base() / 4100 * 200 + 40).astype(np.uint8)
    level = np.roll(_pool(a, 2), (-2, -2), axis=(0, 1)).astype(np.uint8)
    for x in (a, level):
        x[:, x.shape[1] - int(black * x.shape[1]):] = 0
    p = tmp_path / "he.tif"
    with tifffile.TiffWriter(p) as tw:
        tw.write(np.stack([a] * 3, -1), photometric="rgb", subifds=1)
        tw.write(np.stack([level] * 3, -1), photometric="rgb", subfiletype=1)
    lv = open_pyramid(p, pixel_size_um=0.5)
    assert lv[1].calibrate(n=16, win=64) == pytest.approx((2.0, 2.0), abs=0.1) and "not calibrated" not in caplog.text


def test_the_edge_of_a_black_area_is_no_pattern(tmp_path):
    """An H&E whose smaller copy is shifted by 2 of its pixels, the black area with the tissue."""
    from skimage.color import hed2rgb

    stain = (_base() - 100) / 4000
    a = (255 * np.clip(hed2rgb(np.stack([0.25 * stain, np.full(stain.shape, 0.05), np.zeros(stain.shape)], -1)), 0, 1)).astype(np.uint8)
    a[:int(0.6 * len(a))] = 0
    level = np.stack([np.roll(_pool(a[..., i], 2), (-2, -2), axis=(0, 1)) for i in range(3)], -1).astype(np.uint8)
    p = tmp_path / "he.tif"
    with tifffile.TiffWriter(p) as tw:
        tw.write(a, photometric="rgb", subifds=1)
        tw.write(level, photometric="rgb", subfiletype=1)
    shift, px_um = measure_level_shift(open_pyramid(p, pixel_size_um=0.5), 1, "hematoxylin", n=16, win=64, return_px=True)
    assert shift == pytest.approx((2.0, 2.0), abs=0.1) and px_um == 1.0
