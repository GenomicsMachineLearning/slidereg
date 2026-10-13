"""Loaders, channel functions and the transform bundle on a known transform."""
import numpy as np
import pytest
import tifffile

from slidereg import DisplacementField, Image, Level, RegistrationResult, load_level, load_result, open_pyramid
from slidereg.channels import apply_rgb


def known_result(op=(True, 1)):
    """T(p) = p + (3, -2) + small sine, fixed extent 400 x 600 um (Y, X)."""
    ny, nx, s = 30, 40, 20.0
    gy, gx = np.mgrid[0:ny, 0:nx]
    f = DisplacementField(3 + 2 * np.sin(gx * s / 150), -2 + 2 * np.cos(gy * s / 120), s, (0.0, 0.0))
    ext = (400.0, 600.0)
    moving_ext = (ext[1], ext[0]) if op[1] % 2 == 1 else ext
    if op[0] and op[1] % 2 == 0:
        moving_ext = ext[::-1]
    return RegistrationResult(op=op, field=f, fixed_extent_um=ext, moving_extent_um=moving_ext,
                              moving_px0_um=2.0, fixed_px0_um=1.0, preset="affine_only")


def test_bundle_roundtrip(tmp_path):
    res = known_result()
    res.qc = {"n": 3}
    res.save(tmp_path)
    back = load_result(tmp_path)
    assert back.op == res.op and back.qc == {"n": 3} and back.preset == "affine_only"
    x, y = np.array([100.0, 300.0]), np.array([50.0, 250.0])
    assert np.allclose(back.to_moving_um(x, y), res.to_moving_um(x, y), atol=1e-4)
    assert (tmp_path / "transform" / "transform.json").exists()








def test_generic_tiff_and_he_channels(tmp_path):
    rng = np.random.default_rng(0)
    # fluorescence stack with OME channel names and a pyramid
    stack = rng.integers(0, 4000, (3, 256, 320), dtype=np.uint16)
    p = tmp_path / "fl.ome.tif"
    with tifffile.TiffWriter(p, ome=True) as tw:
        tw.write(stack, metadata={"axes": "CYX", "Channel": {"Name": ["A", "DAPI", "B"]},
                                  "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5}, subifds=1)
        tw.write(stack[:, ::2, ::2], subfiletype=1)
    lv = open_pyramid(p)
    assert len(lv) == 2 and lv[0].channel_names == ["A", "DAPI", "B"]
    assert lv[0].px_um == pytest.approx(0.5) and lv[1].px_um == pytest.approx(1.0)
    L = load_level(p, target_um=0.9, channel="DAPI")
    assert L.spacing_um == pytest.approx(1.0) and L.array.shape == (128, 160) and L.px0_um == 0.5
    assert L.extent_um == (128.0, 160.0)

    # RGB H&E, pixel size must be given
    rgb = np.full((128, 160, 3), 235, np.uint8)
    rgb[40:80, 50:100] = (90, 60, 160)                  # blue-purple "nuclei"
    q = tmp_path / "he.tif"
    tifffile.imwrite(q, rgb, photometric="rgb")
    with pytest.raises(ValueError, match="pixel size"):
        open_pyramid(q)
    h = load_level(q, target_um=0.25, channel="hematoxylin", pixel_size_um=0.25)
    g = load_level(q, target_um=0.25, channel="gray_inv", pixel_size_um=0.25)
    for lvl in (h, g):
        assert lvl.array[60, 70] > lvl.array[5, 5]      # nuclei brighter than background
    assert apply_rgb(rgb, lambda b: b[..., 0].astype(np.float32)).shape == (128, 160)
