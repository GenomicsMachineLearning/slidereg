"""Per-nucleus matching on a synthetic slide: nuclei shifted by a known amount in two regions."""
import pytest

from helpers import nuclei_slide
from slidereg import Pair
from slidereg.registration.matching import match_nuclei


def test_each_nucleus_gets_its_own_shift_with_the_right_sign(tmp_path):
    pts, shift, gdf, res = nuclei_slide(tmp_path)
    pair = Pair.of(tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", 0, 0)
    df = match_nuclei(res, pair, nuclei=gdf, tile_um=200.0, step_um=150.0, workers=2)
    assert len(df) > 400 and (df.score > 0.5).mean() > 0.95
    left, right = df[df.x_um < 380], df[df.x_um > 420]
    # the H&E content is displaced by o = (+3, -2) um, so the shift that registers it is s = -o = (-3, +2)
    assert left.dx_um.median() == pytest.approx(-3.0, abs=0.3) and left.dy_um.median() == pytest.approx(2.0, abs=0.3)
    assert abs(right.dx_um.median()) < 0.3 and abs(right.dy_um.median()) < 0.3
    assert (left.ncc0 < left.score - 0.05).mean() > 0.8                       # the shift improves the match


def test_nuclei_near_the_image_border_are_matched(tmp_path):
    import tifffile

    pts, _, gdf, res = nuclei_slide(tmp_path)
    fixed, moving = tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif"
    df = match_nuclei(res, Pair.of(fixed, moving, 0, 0), nuclei=gdf, workers=2)      # 800 um tiles stick out of this 800 um image
    assert len(df) == len(pts) and (df.score > 0.5).mean() > 0.95

    # a moving image that ends at x = 500 um: the nuclei it shows are matched, the others are left out
    half = tmp_path / "half.ome.tif"
    tifffile.imwrite(half, tifffile.imread(moving)[..., :1000][None], ome=True,
                     metadata={"axes": "CYX", "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5, "Channel": {"Name": ["DAPI"]}})
    df = match_nuclei(res, Pair.of(fixed, half, 0, 0), nuclei=gdf, workers=2)
    assert len(df) >= (pts[:, 0] < 480).sum() and df.x_um.max() < 500 and (df.score > 0.5).mean() > 0.95
