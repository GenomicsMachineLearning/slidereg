"""Loaders, channel functions and the transform bundle on a known transform."""
import numpy as np
import pytest
import tifffile

from helpers import known_result
from slidereg import load_level, load_result, open_pyramid
from slidereg.core.channels import apply_rgb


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


def test_the_pixel_size_comes_from_the_file_only_when_it_can_be_true(tmp_path):
    rgb = np.full((64, 64, 3), 230, np.uint8)
    for name, dpi, unit in (("scan", 40000, "CENTIMETER"), ("screen", 72, "INCH"), ("unset", 1, "INCH")):
        tifffile.imwrite(tmp_path / f"{name}.tif", rgb, resolution=(dpi, dpi), resolutionunit=unit)
    assert open_pyramid(tmp_path / "scan.tif")[0].px_um == pytest.approx(0.25)
    for name in ("screen", "unset"):                    # 72 dpi would be 353 um per pixel
        with pytest.raises(ValueError, match="pixel size not found"):
            open_pyramid(tmp_path / f"{name}.tif")
        assert open_pyramid(tmp_path / f"{name}.tif", pixel_size_um=0.5)[0].px_um == 0.5


def test_colour_images_of_other_layouts(tmp_path, caplog):
    rgb = np.random.default_rng(0).integers(40, 240, (96, 128, 3), dtype=np.uint8)
    files = {"rgb": rgb, "rgba": np.dstack([rgb, np.full(rgb.shape[:2], 255, np.uint8)]), "deep": rgb.astype(np.uint16) * 256}
    for name, a in files.items():
        tifffile.imwrite(tmp_path / f"{name}.tif", a, photometric="rgb", extrasamples=["unassalpha"] if name == "rgba" else None)
    he = {name: open_pyramid(tmp_path / f"{name}.tif", pixel_size_um=0.5)[0] for name in files}
    assert he["rgba"].channel_names == ["R", "G", "B"]                          # the alpha channel is no colour
    assert np.array_equal(he["rgba"].read("hematoxylin"), he["rgb"].read("hematoxylin"))
    assert not he["deep"].rgb and "an H&E must be an 8-bit colour image" in caplog.text
    with pytest.raises(ValueError, match="channel 'hematoxylin' not found"):
        he["deep"].read("hematoxylin")


@pytest.mark.parametrize("size, unit, px_um", [(500.0, "nm", 0.5), (0.0005, "mm", 0.5), (0.5, "\u00b5m", 0.5), (0.5, "furlong", None)])
def test_the_unit_of_the_pixel_size(tmp_path, size, unit, px_um):
    f = tmp_path / "a.ome.tif"
    tifffile.imwrite(f, np.zeros((2, 32, 32), np.uint16), ome=True, metadata={
        "axes": "CYX", "PhysicalSizeX": size, "PhysicalSizeXUnit": unit, "PhysicalSizeY": size, "PhysicalSizeYUnit": unit})
    if px_um:
        assert open_pyramid(f)[0].px_um == pytest.approx(px_um)
    else:
        with pytest.raises(ValueError, match="pixel size not found"):
            open_pyramid(f)


def test_a_file_that_was_copied_only_in_part(tmp_path):
    whole, part = tmp_path / "whole.tif", tmp_path / "part.tif"
    a = np.random.default_rng(0).integers(0, 255, (512, 512, 3), dtype=np.uint8)
    with tifffile.TiffWriter(whole) as tw:
        tw.write(a, photometric="rgb", tile=(128, 128), subifds=1)
        tw.write(a[::2, ::2], photometric="rgb", tile=(128, 128), subfiletype=1)
    assert len(open_pyramid(whole, pixel_size_um=0.5)) == 2
    part.write_bytes(whole.read_bytes()[:700_000])
    with pytest.raises(ValueError, match="part.tif is incomplete"):
        open_pyramid(part, pixel_size_um=0.5)

    with tifffile.TiffWriter(whole) as tw:                                      # every level or channel in a directory of its own
        for k in (1, 2, 4):
            tw.write(a[::k, ::k], photometric="rgb", tile=(128, 128), subfiletype=int(k > 1))
    assert len(open_pyramid(whole, pixel_size_um=0.5)) == 3
    with tifffile.TiffFile(whole) as tf:
        before_a_directory = [page.offset for page in tf.pages[1:]]             # what is left looks like a whole file
    for end in (*before_a_directory, 200_000, whole.stat().st_size - 100):
        part.write_bytes(whole.read_bytes()[:end])
        with pytest.raises(ValueError, match="part.tif is incomplete"):
            open_pyramid(part, pixel_size_um=0.5)


def test_an_incomplete_file_in_a_xenium_run(tmp_path):
    folder = tmp_path / "xenium/morphology_focus"
    folder.mkdir(parents=True)
    (tmp_path / "xenium/experiment.xenium").write_text('{"pixel_size": 0.2125}')
    files = [folder / f"ch000{i}_{k}.ome.tif" for i, k in enumerate(("dapi", "18s"))]
    a, uid = np.random.default_rng(0).integers(0, 9999, (2, 512, 512), dtype=np.uint16), "urn:uuid:0000000{}-0000-0000-0000-000000000000"
    planes = "".join(f'<TiffData IFD="0" PlaneCount="1" FirstC="{i}"><UUID FileName="{f.name}">{uid.format(i)}</UUID></TiffData>'
                     for i, f in enumerate(files))
    channels = "".join(f'<Channel ID="Channel:0:{i}" Name="{k}" SamplesPerPixel="1"/>' for i, k in enumerate(("DAPI", "18S")))
    for i, f in enumerate(files):
        xml = (f'<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06" UUID="{uid.format(i)}"><Image ID="Image:0"><Pixels ID="Pixels:0" '
               f'DimensionOrder="XYZCT" Type="uint16" SizeX="512" SizeY="512" SizeZ="1" SizeC="2" SizeT="1">{channels}{planes}</Pixels></Image></OME>')
        tifffile.imwrite(f, a[i], tile=(128, 128), description=xml, metadata=None)
    img = open_pyramid(tmp_path / "xenium")[0]
    assert img.shape == (512, 512) and img.channel_names == ["DAPI", "18S"]
    for f in files:
        whole = f.read_bytes()
        f.write_bytes(whole[:300_000])
        with pytest.raises(ValueError, match=f"{f.name} is incomplete"):
            open_pyramid(tmp_path / "xenium")
        f.write_bytes(whole)


def test_channels_in_pages_without_metadata(tmp_path):
    a = np.random.default_rng(0).integers(0, 9999, (3, 64, 80), dtype=np.uint16)
    tifffile.imwrite(tmp_path / "pages.tif", a, photometric="minisblack", bigtiff=True, metadata=None)
    img = open_pyramid(tmp_path / "pages.tif", pixel_size_um=0.5)[0]
    assert img.shape == (64, 80) and len(img.channel_names) == 3 and (np.asarray(img.data[2]) == a[2]).all()


def test_a_pixel_size_that_contradicts_the_file(tmp_path, caplog):
    f = tmp_path / "codex.ome.tif"
    tifffile.imwrite(f, np.zeros((64, 64), np.uint16), metadata=dict(axes="YX", PhysicalSizeX=0.5, PhysicalSizeY=0.5))
    assert open_pyramid(f, pixel_size_um=0.502)[0].px0_um == 0.502 and not caplog.records
    assert open_pyramid(f, pixel_size_um=0.25)[0].px0_um == 0.25
    assert "states a pixel size of 0.5 um, but 0.25 um was given and is used" in caplog.text
