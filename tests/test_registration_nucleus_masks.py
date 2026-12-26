"""Nucleus outlines of an image without a Xenium run: found here, or taken from another program."""
import json

import numpy as np
import pandas as pd
import pytest
import tifffile
from scipy.spatial import cKDTree
from shapely.geometry import Polygon, mapping

from slidereg import ImageSource, load_xenium_polygons, segment_nuclei
from slidereg.registration.nucleus_masks import _seeds, convert_nuclei, fill_nuclei_folder, nuclei_figure
from slidereg.example import write_slides


@pytest.fixture(scope="module")
def slide(tmp_path_factory):
    return write_slides(tmp_path_factory.mktemp("slide"), size_um=300.0)


def drawn(slide, name):
    """Centres and areas of the nuclei as they were drawn in image ``name``."""
    move = slide["truth"].get(name, lambda x, y: (x, y))
    outlines = [Polygon(np.column_stack(move(*o.T))) for o in slide["nuclei"]]
    return np.array([p.centroid.coords[0] for p in outlines]), np.array([p.area for p in outlines])


@pytest.mark.parametrize("name, px", [("xenium", None), ("codex", None), ("he", 0.25)])
def test_the_nuclei_are_found(slide, tmp_path, name, px):
    info = segment_nuclei(ImageSource(str(slide[name]), px_um=px), tmp_path, diameter_um=7.0, workers=2)     # as drawn
    centres, areas = drawn(slide, name)
    cells = pd.read_parquet(tmp_path / "cells.parquet")
    d, i = cKDTree(cells[["x_centroid", "y_centroid"]]).query(centres)
    apart = cKDTree(centres).query(centres, k=2)[0][:, 1] > 7                     # two that touch may be found as one
    assert (d < 1.0)[apart].mean() > 0.98 and (d < 1.0).mean() > 0.85 and abs(info["n_nuclei"] / len(centres) - 1) < 0.08
    assert np.median(cells.nucleus_area.values[i[d < 1]] / areas[d < 1]) == pytest.approx(1, abs=0.2)
    polygons = load_xenium_polygons(tmp_path, "nucleus")
    assert list(polygons.cell_id) == list(cells.cell_id) and np.allclose(polygons.area.sum(), cells.nucleus_area.sum(), rtol=0.05)
    nuclei_figure(ImageSource(str(slide[name]), px_um=px), tmp_path, tmp_path / "look.png")
    assert (tmp_path / "look.png").stat().st_size > 10_000


@pytest.mark.parametrize("value", [0, 0.7, 65535])
def test_no_nuclei_in_an_area_of_one_value(value):
    assert not len(_seeds(np.full((200, 200), value, np.float32), 0.5, 5.0))


def test_no_nuclei_at_the_edge_of_a_black_area(slide, tmp_path):
    rgb = tifffile.imread(slide["he"])
    rgb[:, :200], rgb[:, 200:400] = 0, 255                                      # 50 um that the scanner left out, and 50 um of pure white
    tifffile.imwrite(tmp_path / "he.tif", rgb, photometric="rgb", tile=(256, 256))
    segment_nuclei(ImageSource(str(slide["he"]), px_um=0.25), tmp_path / "whole", workers=2)
    segment_nuclei(ImageSource(str(tmp_path / "he.tif"), px_um=0.25), tmp_path / "black", workers=2)
    whole, black = (pd.read_parquet(tmp_path / name / "cells.parquet")[["x_centroid", "y_centroid"]].values for name in ("whole", "black"))
    assert black[:, 0].min() > 100 and abs(len(black) / (whole[:, 0] > 102).sum() - 1) < 0.05
    assert (cKDTree(whole).query(black)[0] < 1).mean() > 0.95


def test_an_image_without_nuclei_is_an_error(tmp_path):
    tifffile.imwrite(tmp_path / "empty.ome.tif", np.zeros((1, 600, 600), np.uint16), ome=True,
                     metadata={"axes": "CYX", "PhysicalSizeX": .5, "PhysicalSizeY": .5, "Channel": {"Name": ["DAPI"]}})
    with pytest.raises(ValueError, match="no nuclei found; is 'DAPI' the nuclear stain"):
        segment_nuclei(ImageSource(str(tmp_path / "empty.ome.tif")), tmp_path / "out")


def test_outlines_of_other_programs(tmp_path):
    from skimage.draw import disk

    source = ImageSource(str(tmp_path / "image.ome.tif"))
    tifffile.imwrite(source.path, np.zeros((1, 400, 600), np.uint16), ome=True,
                     metadata={"axes": "CYX", "PhysicalSizeX": .5, "PhysicalSizeY": .5, "Channel": {"Name": ["DAPI"]}})
    at = [(100, 60), (320, 300)]                                                # x, y in full-resolution pixels
    circle = lambda x, y, r: Polygon([(x + r * np.cos(a), y + r * np.sin(a)) for a in np.linspace(0, 2 * np.pi, 40)])
    features = [dict(type="Feature", geometry=mapping(circle(x, y, 18)), nucleusGeometry=mapping(circle(x, y, 8)), properties={}) for x, y in at]
    (tmp_path / "qupath.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=features)))
    labels = np.zeros((200, 300), np.int32)                                     # on a grid of half the resolution
    for k, (x, y) in enumerate(at):
        labels[disk((y / 2 - .5, x / 2 - .5), 4)] = k + 1
    tifffile.imwrite(tmp_path / "labels.tif", labels)
    for file in ("qupath.geojson", "labels.tif"):
        folder = tmp_path / file[:3]
        fill_nuclei_folder(folder, source, tmp_path / file)
        c = pd.read_parquet(folder / "cells.parquet")
        assert np.allclose(c[["x_centroid", "y_centroid"]], np.array(at) * .5, atol=0.3)
        assert np.allclose(c.nucleus_area, np.pi * 4**2, rtol=0.15)              # the nucleus, not the cell around it
        fill_nuclei_folder(tmp_path / "copy", source, folder)                    # a folder made earlier: its nuclei are copied
        assert pd.read_parquet(tmp_path / "copy/cells.parquet").equals(c)
    tifffile.imwrite(tmp_path / "other.tif", labels[:, :200])
    (tmp_path / "text.geojson").write_text("no polygons")
    (tmp_path / "text.tif").write_text("no labels")
    for file, words in (("other.tif", "does not cover"), ("text.geojson", "text.geojson is no GeoJSON"), ("text.tif", "text.tif: neither")):
        with pytest.raises(ValueError, match=words):
            convert_nuclei(tmp_path / file, source, tmp_path / "x")


def test_outlines_that_can_be_no_nuclei(tmp_path):
    source = ImageSource(str(tmp_path / "image.ome.tif"))
    tifffile.imwrite(source.path, np.zeros((1, 400, 600), np.uint16), ome=True,
                     metadata={"axes": "CYX", "PhysicalSizeX": .25, "PhysicalSizeY": .25, "Channel": {"Name": ["DAPI"]}})
    mask = np.zeros((400, 600), np.uint8)
    mask[50:350, 50:550] = 255                                                  # nuclei yes or no, instead of a number for each
    tifffile.imwrite(tmp_path / "mask.tif", mask)
    square = lambda x: dict(type="Polygon", coordinates=[[[x, 9], [x + 6, 9], [x + 6, 15], [x, 15], [x, 9]]])          # drawn in um
    (tmp_path / "um.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=[
        dict(type="Feature", geometry=square(x), properties={}) for x in (10, 30, 50)])))
    for file in ("mask.tif", "um.geojson"):
        with pytest.raises(ValueError, match="are no nuclei"):
            convert_nuclei(tmp_path / file, source, tmp_path / "x")
