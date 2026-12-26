import json

import numpy as np
import pytest
import tifffile

from slidereg import open_pyramid
from slidereg.io.pyramid_cache import ensure_cache


def _he(tmp_path, h=1000, w=700):
    rng = np.random.default_rng(0)
    a = rng.integers(0, 256, (h, w, 3), dtype=np.uint8)
    p = tmp_path / "he.tif"
    tifffile.imwrite(p, a, photometric="rgb", rowsperstrip=128)       # one level, striped
    return p, a


def test_cache_levels_match_block_means(tmp_path):
    p, a = _he(tmp_path)
    paths = ensure_cache(p, 0.25, tmp_path / "cache", workers=2)
    assert set(paths) == {4, 8, 16, 32}
    for f, path in paths.items():
        lvl = np.load(path)
        assert lvl.shape == (-(-a.shape[0] // f), -(-a.shape[1] // f), 3)
        # interior blocks equal the mean of the f x f source block (floor, as uint8)
        i, j = lvl.shape[0] // 2, lvl.shape[1] // 2
        blk = a[i * f:(i + 1) * f, j * f:(j + 1) * f].astype(np.uint32)
        # nested floors for f > 4 can differ by a few grey levels from the direct mean
        assert np.abs(lvl[i, j].astype(int) - (blk.sum(axis=(0, 1)) // (f * f))).max() <= 2


def test_cache_is_reused_and_invalidated(tmp_path):
    p, a = _he(tmp_path)
    cd = tmp_path / "cache"
    f = ensure_cache(p, 0.25, cd)[4]
    t0 = f.stat().st_mtime_ns
    assert ensure_cache(p, 0.25, cd)[4] == f and f.stat().st_mtime_ns == t0                     # reused
    assert ensure_cache(p, 0.5, cd)[4] != f                                                     # different pixel size
    assert not list(cd.glob(".part_*"))
    for name in ("he_f4.npy", "he_f8.npy", "he_f16.npy", "he_f32.npy"):                         # as slidereg 0.3 named them
        (tmp_path / "old").mkdir(exist_ok=True)
        np.save(tmp_path / "old" / name, np.zeros((2, 2, 3), np.uint8))
    st = p.stat()
    (tmp_path / "old" / "he_cache.json").write_text(json.dumps(dict(complete=True, signature=dict(
        source=str(p), size=st.st_size, mtime=int(st.st_mtime), px0_um=0.25, factors=[4, 8, 16, 32]))))
    assert ensure_cache(p, 0.25, tmp_path / "old")[4] == tmp_path / "old" / "he_f4.npy"


def test_two_images_of_the_same_name_can_share_a_cache_folder(tmp_path):
    """One run has its image open while another one, for a file of the same name elsewhere, writes its own."""
    for name in "ab":
        (tmp_path / name).mkdir()
    a, b = (_he(tmp_path / name, h, w) for name, h, w in (("a", 1000, 700), ("b", 300, 200)))
    level = open_pyramid(a[0], pixel_size_um=0.25, cache_dir=tmp_path / "cache")[1]
    before = np.asarray(level.data[:, :, :])
    other = open_pyramid(b[0], pixel_size_um=0.25, cache_dir=tmp_path / "cache")[1]
    assert np.array_equal(np.asarray(level.data[:, :, :]), before) and other.shape == (75, 50)


def test_open_pyramid_appends_exact_levels(tmp_path):
    p, a = _he(tmp_path)
    lv = open_pyramid(p, pixel_size_um=0.25, cache_dir=tmp_path / "cache")
    assert [round(l.px_um, 3) for l in lv] == [0.25, 1.0, 2.0, 4.0, 8.0]
    assert all(l.shift_um == (0.0, 0.0) and l.calibrated for l in lv[1:])
    h = lv[2].read("hematoxylin")                                       # works on a cache level
    assert h.shape == lv[2].shape
    assert lv[2].extent_um == lv[0].extent_um


def test_big_single_level_needs_a_cache(tmp_path, monkeypatch):
    import slidereg.io.images as L

    p, _ = _he(tmp_path)
    monkeypatch.setattr(L, "_MAX_LEVEL_PIXELS", 1000)
    with pytest.raises(ValueError, match="cache_dir"):
        L.load_level(p, target_um=1.0, channel="hematoxylin", pixel_size_um=0.25)


def test_guard_does_not_block_big_multilevel_images(tmp_path, monkeypatch):
    """A pyramidal file whose chosen level is large must still load (only single-level images are
    refused)."""
    import slidereg.io.images as L

    a = np.random.default_rng(0).integers(0, 4000, (256, 320), dtype=np.uint16)
    p = tmp_path / "fl.ome.tif"
    with tifffile.TiffWriter(p, ome=True) as tw:
        tw.write(a, metadata={"axes": "YX", "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5}, subifds=1)
        tw.write(a[::2, ::2], subfiletype=1)
    monkeypatch.setattr(L, "_MAX_LEVEL_PIXELS", 1000)                  # both levels exceed it
    lv = L.load_level(p, target_um=0.5, channel=0)
    assert lv.array.shape == (256, 320)
