import numpy as np
import pytest
import tifffile
import zarr

import slidereg as sr
from slidereg import Image, write_tiff_in_fixed_frame
from slidereg.apply import _warp_image
from slidereg.loaders import _ChannelsFirst
from test_io_and_apply import known_result


def _setup():
    res = known_result((False, 0))
    res.moving_extent_um = res.fixed_extent_um
    res.fixed_px0_um = 2.0
    return res


def _rgb_image(ny=200, nx=300):
    yy, xx = np.mgrid[0:ny, 0:nx]
    rgb = np.stack([(xx * 255 // nx), (yy * 255 // ny), ((xx + yy) % 256)], -1).astype(np.uint8)
    return Image(_ChannelsFirst(rgb), 2.0, 2.0, (ny, nx), ["R", "G", "B"], rgb=True)


def test_rgb_ome_tiff_lossless_matches_the_warped_zarr(tmp_path):
    res, img = _setup(), _rgb_image()
    out = tmp_path / "he.ome.tif"
    write_tiff_in_fixed_frame(img, res, out, compression="zlib", tile=64, tmpdir=tmp_path / "tmp")
    ref = zarr.open(str(tmp_path / "ref.zarr"), mode="w", shape=(3, 200, 300), chunks=(1, 64, 64),
                    dtype=np.uint8)
    ref2 = _warp_image(img, res, tmp_path / "ref2.zarr", 2.0, None, 1, 64, 2, None)
    with tifffile.TiffFile(out) as tf:
        s = tf.series[0]
        assert s.axes == "YXS" and s.shape == (200, 300, 3) and tf.is_ome
        assert len(s.levels) >= 2
        assert tf.pages[0].is_tiled and tf.pages[0].tilewidth == 64
        base = s.asarray()
        assert "PhysicalSizeX=\"2.0\"" in tf.ome_metadata
    assert np.array_equal(np.moveaxis(np.asarray(ref2), 0, -1), base)
    assert not any((tmp_path / "tmp").glob("slidereg_tiff_*"))             # temp removed
    assert not list(tmp_path.glob("*.part"))


def test_rgb_jpeg_is_close(tmp_path):
    res, img = _setup(), _rgb_image()
    out = tmp_path / "he_jpeg.ome.tif"
    write_tiff_in_fixed_frame(img, res, out, quality=90, tile=64, tmpdir=tmp_path / "tmp")
    ref = np.moveaxis(np.asarray(_warp_image(img, res, tmp_path / "r.zarr", 2.0, None, 1, 64, 2,
                                             None)), 0, -1)
    got = tifffile.imread(out)
    assert got.shape == ref.shape and np.abs(got.astype(int) - ref).mean() < 6
    assert out.stat().st_size < ref.nbytes


def test_multichannel_ome_tiff_keeps_names_and_values(tmp_path):
    res = _setup()
    yy, xx = np.mgrid[0:200, 0:300]
    data = np.stack([xx * 10, yy * 10 + 7]).astype(np.uint16)
    img = Image(data, 2.0, 2.0, (200, 300), ["DAPI", "CD45"])
    out = tmp_path / "codex.ome.tif"
    write_tiff_in_fixed_frame(img, res, out, tile=64, tmpdir=tmp_path / "tmp")
    ref = np.asarray(_warp_image(img, res, tmp_path / "r.zarr", 2.0, None, 1, 64, 2, None))
    with tifffile.TiffFile(out) as tf:
        assert tf.series[0].axes == "CYX" and tf.series[0].shape == (2, 200, 300)
        assert 'Name="DAPI"' in tf.ome_metadata and 'Name="CD45"' in tf.ome_metadata
        got = tf.series[0].asarray()
    assert np.array_equal(got, ref)
