import shutil
import tarfile

import numpy as np
import pytest
import zarr

import slidereg.io.archive as A
from slidereg import clear_zarr_cache, open_zarr_targz
from slidereg.io.archive import build_zarr_targz


def _data():
    yy, xx = np.mgrid[0:200, 0:300]
    return (xx * 10 + yy)[None].astype(np.uint16)


def _write_archive(out, pixel_size_um, tmp, workers=None, scale=1):
    """A small image zarr (1, 200, 300) packed as ``out`` (a .zarr.tar.gz), built in ``tmp`` like export-final does."""
    def build(zdir):
        z = zarr.open(str(zdir), mode="w", shape=(1, 200, 300), chunks=(1, 64, 64), dtype="uint16")
        z[:] = _data() * scale
        z.attrs["pixel_size_um"] = pixel_size_um
    return build_zarr_targz(build, out, tmpdir=tmp, workers=workers)


@pytest.fixture(params=["python", "pigz"])
def tool(request, monkeypatch):
    if request.param == "python":
        monkeypatch.setattr(shutil, "which", lambda name: None)
    elif not (shutil.which("pigz") and shutil.which("tar")):
        pytest.skip("pigz/tar not installed")
    return request.param


def test_build_ships_only_the_archive(tmp_path, tool):
    out = tmp_path / "out" / "he.zarr.tar.gz"
    tmp = tmp_path / "tmp"
    _write_archive(out, 2.0, tmp, workers=2)
    assert out.exists() and not list((tmp_path / "out").glob("*.zarr")) \
        and not list((tmp_path / "out").glob("*.part"))
    assert not any(tmp.glob("slidereg_build_*"))                    # temp build dir removed
    with open_zarr_targz(out, tmpdir=tmp) as za:
        assert not za.reused
        assert np.array_equal(np.asarray(za.zarr), _data())
        assert za.attrs["pixel_size_um"] == 2.0 and za.shape == (1, 200, 300)


def test_open_reuses_extracted_copy_and_cleans(tmp_path, monkeypatch):
    out, tmp = tmp_path / "he.zarr.tar.gz", tmp_path / "tmp"
    _write_archive(out, 2.0, tmp)
    calls = []
    orig = A._extract
    monkeypatch.setattr(A, "_extract", lambda *a, **k: (calls.append(1), orig(*a, **k))[1])
    z1 = open_zarr_targz(out, tmpdir=tmp)
    z2 = open_zarr_targz(out, tmpdir=tmp)                          # already there: no extraction
    assert len(calls) == 1 and not z1.reused and z2.reused and z1.path == z2.path
    z1.clean()
    assert not z1.path.exists()
    with open_zarr_targz(out, tmpdir=tmp, clean=True) as z3:       # extracted again, then removed
        path = z3.path
    assert len(calls) == 2 and not path.exists()
    open_zarr_targz(out, tmpdir=tmp)
    clear_zarr_cache(tmp)
    assert not (tmp / "slidereg_zarr_cache").exists()


def test_a_changed_archive_is_not_reused(tmp_path):
    out, tmp = tmp_path / "he.zarr.tar.gz", tmp_path / "tmp"
    _write_archive(out, 2.0, tmp)
    open_zarr_targz(out, tmpdir=tmp)
    _write_archive(out, 4.0, tmp, scale=2)                          # different content
    za = open_zarr_targz(out, tmpdir=tmp)
    assert not za.reused and za.attrs["pixel_size_um"] == 4.0


def test_unsafe_archive_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(shutil, "which", lambda name: None)
    bad = tmp_path / "bad.zarr.tar.gz"
    f = tmp_path / "x.txt"
    f.write_text("x")
    with tarfile.open(bad, "w:gz") as tf:
        tf.add(f, arcname="../escape.txt")
    with pytest.raises(ValueError, match="unsafe"):
        open_zarr_targz(bad, tmpdir=tmp_path / "tmp")
