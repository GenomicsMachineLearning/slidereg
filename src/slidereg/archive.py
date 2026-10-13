"""Zarr outputs as ``.zarr.tar.gz``: build in a fast temp dir, ship one file, read back via a cache.

A zarr store is a tree of thousands of small files, which is slow and awkward on shared network
storage. ``build_zarr_targz`` builds the zarr in ``$TMPDIR``, packs it into one ``.zarr.tar.gz``,
copies only that archive to the destination and removes the temporary copy. ``open_zarr_targz``
reads one back: it first looks for an already-extracted copy in ``$TMPDIR`` and reuses it, else
extracts the archive there.
"""
from __future__ import annotations

import hashlib
import logging
import os
import shutil
import subprocess
import tarfile
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

_SUFFIXES = (".zarr.tar.gz", ".zarr.tgz", ".tar.gz", ".tgz")
_CACHE_NAME = "slidereg_zarr_cache"


def is_targz(path) -> bool:
    return str(path).endswith(_SUFFIXES)


def tmp_root(tmpdir=None) -> Path:
    """The temp directory: ``tmpdir``, else ``$TMPDIR``, else ``/tmp``."""
    p = Path(tmpdir or os.environ.get("TMPDIR") or tempfile.gettempdir())
    p.mkdir(parents=True, exist_ok=True)
    return p


def _stem(path) -> str:
    n = Path(path).name
    for s in _SUFFIXES:
        if n.endswith(s):
            n = n[: -len(s)]
            break
    return n


def pack_targz(zarr_dir, archive, level=1, workers=None):
    """Pack the directory ``zarr_dir`` into ``archive`` (members under ``<dirname>/``)."""
    zarr_dir, archive = Path(zarr_dir), Path(archive)
    if shutil.which("pigz") and shutil.which("tar"):
        n = resolve_workers(workers)
        with open(archive, "wb") as fh:
            tar = subprocess.Popen(["tar", "-cf", "-", "-C", str(zarr_dir.parent), zarr_dir.name],
                                   stdout=subprocess.PIPE)
            gz = subprocess.Popen(["pigz", f"-{level}", "-p", str(n)], stdin=tar.stdout, stdout=fh)
            tar.stdout.close()
            if gz.wait() != 0 or tar.wait() != 0:
                raise RuntimeError("tar | pigz failed")
    else:
        with tarfile.open(archive, "w:gz", compresslevel=level) as tf:
            tf.add(zarr_dir, arcname=zarr_dir.name)
    return archive


def build_zarr_targz(build, out_path, tmpdir=None, level=1, workers=None):
    """Call ``build(zarr_dir)`` to write a zarr into a temp dir, pack it as ``out_path`` (a
    ``.zarr.tar.gz``) and copy only that archive to its destination. Returns ``out_path``."""
    out_path = Path(out_path)
    name = _stem(out_path)
    work = Path(tempfile.mkdtemp(prefix="slidereg_build_", dir=tmp_root(tmpdir)))
    try:
        zdir = work / f"{name}.zarr"
        build(zdir)
        arc = pack_targz(zdir, work / f"{name}.zarr.tar.gz", level, workers)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        part = out_path.with_name(out_path.name + ".part")
        shutil.copyfile(arc, part)
        if part.stat().st_size != arc.stat().st_size:
            raise OSError(f"copy to {out_path} is incomplete")
        os.replace(part, out_path)
        log.info("wrote %s (%.2f GB)", out_path, out_path.stat().st_size / 1e9)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return out_path


# ----------------------------------------------------------------------------------- reading

@dataclass
class ZarrArchive:
    """An opened ``.zarr.tar.gz``: ``.zarr`` is the zarr array/group, ``.path`` the extracted dir."""

    path: Path
    zarr: object
    reused: bool
    clean_on_exit: bool = False

    @property
    def attrs(self):
        return self.zarr.attrs

    def __getitem__(self, key):
        return self.zarr[key]

    @property
    def shape(self):
        return self.zarr.shape

    def clean(self):
        """Remove the extracted copy from the temp dir."""
        shutil.rmtree(self.path.parent, ignore_errors=True)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if self.clean_on_exit:
            self.clean()


def _cache_key(archive: Path) -> str:
    st = archive.stat()
    h = hashlib.sha1(f"{archive.resolve()}|{st.st_size}|{int(st.st_mtime)}".encode()).hexdigest()[:12]
    return f"{_stem(archive)}-{h}"


def _extract(archive: Path, dest: Path, workers=None):
    dest.mkdir(parents=True, exist_ok=True)
    if shutil.which("pigz") and shutil.which("tar"):
        n = resolve_workers(workers)
        gz = subprocess.Popen(["pigz", "-dc", "-p", str(n), str(archive)], stdout=subprocess.PIPE)
        tar = subprocess.Popen(["tar", "-xf", "-", "-C", str(dest), "--no-same-owner"],
                               stdin=gz.stdout)
        gz.stdout.close()
        if tar.wait() != 0 or gz.wait() != 0:
            raise RuntimeError(f"extracting {archive} failed")
        return
    with tarfile.open(archive, "r:gz") as tf:
        for m in tf.getmembers():                          # refuse paths that leave dest
            target = (dest / m.name).resolve()
            if not str(target).startswith(str(dest.resolve())):
                raise ValueError(f"unsafe path in archive: {m.name}")
        try:
            tf.extractall(dest, filter="data")
        except TypeError:                                  # Python < 3.12
            tf.extractall(dest)


def open_zarr_targz(path, tmpdir=None, clean=False, workers=None) -> ZarrArchive:
    """Open a ``.zarr.tar.gz`` made by slidereg (or any tar.gz holding one zarr directory).

    First checks ``$TMPDIR`` for an already-extracted copy of this exact archive (same path, size
    and modification time) and reuses it; otherwise extracts the archive there. The extracted copy
    stays in ``$TMPDIR`` for later reads unless ``clean=True`` (removed when used as a context
    manager) or ``ZarrArchive.clean()`` / ``clear_zarr_cache()`` is called.

    >>> with open_zarr_targz("he_in_xenium.zarr.tar.gz") as z:
    ...     window = z.zarr[:, 1000:2000, 1000:2000]
    """
    import zarr

    archive = Path(path)
    root = tmp_root(tmpdir) / _CACHE_NAME / _cache_key(archive)
    done = root / ".complete"
    reused = done.exists()
    if reused:
        log.info("%s already extracted in %s; reusing", archive.name, root)
    else:
        shutil.rmtree(root, ignore_errors=True)
        log.info("extracting %s into %s ...", archive.name, root)
        _extract(archive, root, workers)
        done.write_text("ok")
    zdirs = [p for p in root.iterdir() if p.is_dir()]
    if len(zdirs) != 1:
        raise ValueError(f"{archive}: expected one zarr directory inside, found {len(zdirs)}")
    return ZarrArchive(zdirs[0], zarr.open(str(zdirs[0]), mode="r"), reused, clean)


def clear_zarr_cache(tmpdir=None):
    """Remove every extracted zarr that ``open_zarr_targz`` left in the temp dir."""
    shutil.rmtree(tmp_root(tmpdir) / _CACHE_NAME, ignore_errors=True)
