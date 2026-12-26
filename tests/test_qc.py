"""A miniature Xenium (v6 per-channel morphology file) + H&E pair through the whole workflow."""
import json

import numpy as np
import pandas as pd
import pytest
import tifffile

import slidereg as sr
from helpers import known_result, mini_xenium
from slidereg.qc.windows import _measure_pair


def test_v6_xenium_loads(tmp_path):
    x = mini_xenium(tmp_path)
    lv = sr.open_pyramid(x)
    assert len(lv) == 2 and lv[0].channel_names == ["DAPI"] and lv[0].px0_um == 0.2125
    L = sr.load_level(x, target_um=0.4, channel="DAPI")
    assert L.spacing_um == pytest.approx(0.425, rel=0.01)


def test_qc_pictures_run(tmp_path):
    from slidereg.qc.figures import make_cell_outline_panels

    x = mini_xenium(tmp_path)
    rgb = np.full((1000, 700, 3), 235, np.uint8)
    rgb[100:900, 100:600] = (200, 90, 170)
    he = tmp_path / "he.tif"
    tifffile.imwrite(he, rgb, photometric="rgb")
    res = known_result((False, 0))
    res.fixed_extent_um = (255.0, 170.0)
    res.moving_extent_um = (250.0, 175.0)
    res.fixed_px0_um, res.moving_px0_um = 0.2125, 0.25
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "A"}, "geometry": {"type": "Polygon", "coordinates": [
            [[0, 0], [800, 0], [800, 1200], [0, 1200], [0, 0]]]}}]}
    (tmp_path / "s.geojson").write_text(json.dumps(gj))
    pair = sr.Pair.of(x, he, "DAPI", "hematoxylin", moving_pixel_size_um=0.25)
    out = make_cell_outline_panels(res, pair, tmp_path / "s.geojson", tmp_path / "o.png", centres=[(100.0, 150.0)], size_um=40.0)
    assert out.exists() and out.stat().st_size > 1000


def test_nuclear_contrast_drops_when_the_transform_is_shifted(tmp_path):
    """Moving image = bright squares exactly on the Xenium nucleus outlines; a shifted transform must
    score a lower contrast than the aligned one."""
    import copy

    from slidereg import Image
    from slidereg.qc import nuclear_contrast

    x = tmp_path / "xen"
    x.mkdir()
    px = 0.5
    rng = np.random.default_rng(0)
    cx = rng.uniform(40, 460, 30)
    cy = rng.uniform(40, 460, 30)
    ids, vx, vy = [], [], []
    for k, (a, b) in enumerate(zip(cx, cy)):
        for dx_, dy_ in ((-4, -4), (4, -4), (4, 4), (-4, 4)):
            ids.append(f"n{k}-1"); vx.append(a + dx_); vy.append(b + dy_)
    pd.DataFrame({"cell_id": ids, "vertex_x": vx, "vertex_y": vy}).to_parquet(
        x / "nucleus_boundaries.parquet")
    img = (0.05 * rng.random((1000, 1000))).astype(np.float32)
    for a, b in zip(cx, cy):
        img[int((b - 4) / px):int((b + 4) / px), int((a - 4) / px):int((a + 4) / px)] += 1.0
    moving = Image(img[None], px, px, (1000, 1000), ["h"])
    res = known_result((False, 0))
    res.field.dx[:] = 0.0
    res.field.dy[:] = 0.0
    res.fixed_extent_um = res.moving_extent_um = (500.0, 500.0)
    res.moving_px0_um = px
    aligned = nuclear_contrast(res, x, moving, 0, n=30, workers=2).contrast.median()
    shifted = copy.deepcopy(res)
    shifted.field.dx += 6.0
    worse = nuclear_contrast(shifted, x, moving, 0, n=30, workers=2).contrast.median()
    assert aligned > 1.5 and worse < 0.3 * aligned, (aligned, worse)


def test_an_empty_window_has_no_shift(recwarn):
    texture = np.random.default_rng(0).random((60, 60))
    for a, b in ((texture, np.zeros((60, 60))), (np.full((60, 60), 7.0), texture)):
        m = _measure_pair(a, b, px=0.5)
        assert m["content"] == m["shift_um"] == m["ncc"] == 0
    assert not recwarn.list
