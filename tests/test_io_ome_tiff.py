"""Written OME-TIFFs come back as they were, with names, pixel size and pyramid; images on another image's grid."""
import dask.array as da
import numpy as np
import pytest
import tifffile

from slidereg import ImageSource, open_pyramid
from slidereg.io.grid import image_on_grid
from slidereg.io.ome_tiff import write_ome_tiff


def test_multichannel_round_trip(tmp_path):
    a = np.random.default_rng(0).integers(0, 60000, (3, 700, 900), dtype=np.uint16)
    write_ome_tiff(tmp_path / "a.ome.tif", da.from_array(a, chunks=(1, 256, 256)), 0.325, ["DAPI", "CD3", "Pan-CK"], tile=256, workers=2)
    levels = open_pyramid(tmp_path / "a.ome.tif")
    assert [lv.shape for lv in levels] == [(700, 900), (350, 450), (175, 225)]
    assert levels[0].channel_names == ["DAPI", "CD3", "Pan-CK"] and levels[0].px_um == pytest.approx(0.325)
    assert np.array_equal(np.stack([levels[0].read(c, 0, 700, 0, 900) for c in levels[0].channel_names]), a)
    means = a[1, :700, :900].reshape(350, 2, 450, 2).mean((1, 3)).round()
    assert np.array_equal(levels[1].read("CD3", 0, 350, 0, 450), means)


def test_rgb_round_trip(tmp_path):
    a = np.random.default_rng(0).integers(0, 255, (3, 300, 500), dtype=np.uint8)
    write_ome_tiff(tmp_path / "a.ome.tif", a, 0.25, rgb=True, tile=256, workers=2)
    with tifffile.TiffFile(tmp_path / "a.ome.tif") as t:
        assert t.series[0].axes == "YXS" and np.array_equal(t.series[0].asarray(), np.moveaxis(a, 0, -1))
    level = open_pyramid(tmp_path / "a.ome.tif")[0]
    assert level.rgb and level.px_um == pytest.approx(0.25)


def test_an_image_on_another_grid(tmp_path):
    """A brightness ramp shifted by a known amount, read on a grid with other pixels."""
    y, x = np.mgrid[0:400, 0:500]
    ramp = np.stack([(x + .5) * 10, (y + .5) * 10]).astype(np.uint16)          # value = 20 x position in um
    tifffile.imwrite(tmp_path / "r.ome.tif", ramp, ome=True, metadata={"axes": "CYX", "PhysicalSizeX": .5, "PhysicalSizeY": .5, "Channel": {"Name": ["x", "y"]}})
    source = ImageSource(str(tmp_path / "r.ome.tif"))
    img = image_on_grid(source, lambda gx, gy: (gx + 30.0, gy - 12.0), (300, 1100), 0.4)
    assert img.shape == (300, 1100) and img.channel_names == ["x", "y"]
    a = np.asarray(img.data[:, 40:300, 0:1100])
    gx, gy = np.meshgrid((np.arange(1100) + .5) * .4, (np.arange(40, 300) + .5) * .4)
    inside = (gx + 30 < 249) & (gy - 12 > 1)
    assert np.abs(a[0][inside] - 20 * (gx + 30)[inside]).max() <= 1 and np.abs(a[1][inside] - 20 * (gy - 12)[inside]).max() <= 1
    assert (a[:, (gx + 30 > 251)] == 0).all()                                   # outside the image
    one = image_on_grid(source, lambda gx, gy: (gx, gy), (400, 500), 0.5, ["y"])
    assert np.array_equal(one.read("y", 0, 400, 0, 500), ramp[1])               # the same grid: the same pixels
    fine = image_on_grid(source, lambda gx, gy: (gx - .25, gy), (1600, 2004), 0.125).data
    row = fine[0, 800:801, :][0]
    assert list(row[:3]) == [0, 0, 5] and list(row[2001:]) == [4995, 0, 0]      # up to the edge, past the last pixel centre
    values, inside = fine.window([1, 0], slice(800, 802), slice(0, 4))
    assert np.array_equal(inside, [[False, False, True, True]] * 2) and np.array_equal(values[1], fine[0, 800:802, 0:4])


@pytest.mark.parametrize("dtype, largest", [("uint16", 65535), ("int32", 2**31 - 1), ("float32", 3e6), ("int16", -32768)])
def test_any_pixel_type_keeps_its_values_on_another_grid(tmp_path, dtype, largest):
    a = np.random.default_rng(0).integers(0, 100, (2, 60, 80)).astype(dtype)
    a[1, 20:30, 20:30] = largest
    tifffile.imwrite(tmp_path / "a.ome.tif", a, ome=True, metadata={"axes": "CYX", "PhysicalSizeX": .5, "PhysicalSizeY": .5, "Channel": {"Name": ["488", "488"]}})
    img = image_on_grid(ImageSource(str(tmp_path / "a.ome.tif")), lambda gx, gy: (gx, gy), (60, 80), 0.5)
    assert img.data.dtype == dtype and np.array_equal(img.data[:, 0:60, 0:80], a)                # both channels, though they share a name


def test_a_coarser_grid_shows_the_mean_of_the_pixels(tmp_path):
    a = np.random.default_rng(0).integers(0, 60000, (1, 1030, 1290), dtype=np.uint16)            # one level, no pyramid
    tifffile.imwrite(tmp_path / "a.ome.tif", a, ome=True, metadata={"axes": "CYX", "PhysicalSizeX": .25, "PhysicalSizeY": .25})
    img = image_on_grid(ImageSource(str(tmp_path / "a.ome.tif")), lambda gx, gy: (gx, gy), (258, 323), 1.0)
    means = a[0, :1028, :1288].reshape(257, 4, 322, 4).mean((1, 3))
    assert np.abs(img.data[0, 0:257, 0:322] - means).max() <= 1 and img.data[0, 257, 5:6][0] == pytest.approx(a[0, [1028, 1029, 1029, 1029], 20:24].mean(), abs=1)
