"""Write a moving image, resampled into the fixed (e.g. Xenium) frame, as a pyramidal OME-TIFF.

The image is first resampled tile by tile into a temporary zarr (``apply.warp_image``), the lower
pyramid levels are built from it, and everything is streamed into a tiled BigTIFF, so memory stays
bounded for images of tens of GB. Pixel (i, j) of the output covers the same region as pixel (i, j)
of the fixed image when ``out_px_um`` equals the fixed pixel size (0.2125 um for Xenium).
"""
from __future__ import annotations

import logging
import shutil
import tempfile
from pathlib import Path

import numpy as np

from .archive import tmp_root
from .loaders import Image
from .parallel import resolve_workers
from .register import RegistrationResult

log = logging.getLogger("slidereg")


def _pool2(z_in, z_out, rows=1024):
    """z_out = 2 x 2 mean of z_in ((C, Y, X) zarr arrays), in row strips."""
    C, Y, X = z_in.shape
    dt = z_in.dtype
    for r in range(0, Y, rows):
        blk = np.asarray(z_in[:, r:min(r + rows, Y)])
        if blk.shape[1] % 2:
            blk = np.pad(blk, ((0, 0), (0, 1), (0, 0)), mode="edge")
        if blk.shape[2] % 2:
            blk = np.pad(blk, ((0, 0), (0, 0), (0, 1)), mode="edge")
        m = blk.reshape(C, blk.shape[1] // 2, 2, blk.shape[2] // 2, 2).mean(axis=(2, 4))
        if np.issubdtype(dt, np.integer):
            m = np.rint(m)
        out = m.astype(dt)
        z_out[:, r // 2:r // 2 + out.shape[1], :] = out[:, :, :z_out.shape[2]]


def _tiles(z, tile, rgb):
    """Yield padded (tile, tile[, 3]) tiles of a (C, Y, X) zarr: row strips, left to right; for
    non-RGB (planar) data one plane after the other."""
    C, Y, X = z.shape
    planes = [None] if rgb else range(C)
    for c in planes:
        for r in range(0, Y, tile):
            strip = np.asarray(z[:, r:r + tile]) if rgb else np.asarray(z[c, r:r + tile])
            for k in range(0, X, tile):
                t = strip[..., k:k + tile] if not rgb else strip[:, :, k:k + tile]
                if rgb:
                    t = np.moveaxis(t, 0, -1)                       # (h, w, 3)
                pad = [(0, tile - t.shape[0]), (0, tile - t.shape[1])] + [(0, 0)] * (t.ndim - 2)
                yield np.pad(t, pad) if any(p[1] for p in pad) else t


def write_tiff_in_fixed_frame(image: Image, res: RegistrationResult, out_path, out_px_um=None,
                              channels=None, compression=None, quality=90, tile=512,
                              pyramid=True, workers=None, tmpdir=None):
    """Resample ``image`` (moving) into the fixed frame and write it as an OME-TIFF.

    out_px_um:   output pixel size (default: the fixed image's scale0 pixel size, 0.2125 for
                 Xenium, so pixels line up with the Xenium morphology image).
    compression: default ``'jpeg'`` (quality ``quality``) for RGB, ``'zlib'`` (lossless) otherwise;
                 pass ``'zlib'``/``'zstd'``/``'lzw'`` to force lossless RGB.
    pyramid:     add sub-resolution levels (QuPath, Xenium Explorer open these quickly).
    The temporary zarr/levels live in ``$TMPDIR`` (or ``tmpdir``) and are removed at the end.
    """
    import tifffile
    import zarr

    from .apply import _warp_image

    px = out_px_um or res.fixed_px0_um
    rgb = bool(image.rgb)
    comp = compression or ("jpeg" if rgb else "zlib")
    cargs = {"level": quality} if comp == "jpeg" else None
    work = Path(tempfile.mkdtemp(prefix="slidereg_tiff_", dir=tmp_root(tmpdir)))
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    part = out_path.with_name(out_path.name + ".part")
    try:
        z0 = work / "level0.zarr"
        _warp_image(image, res, z0, px, channels, 1, 4096, workers, None)
        levels = [zarr.open(str(z0), mode="r")]
        names = list(levels[0].attrs["channel_names"])
        while pyramid and min(levels[-1].shape[1:]) > 2 * tile and len(levels) < 10:
            C, Y, X = levels[-1].shape
            zn = zarr.open(str(work / f"level{len(levels)}.zarr"), mode="w",
                           shape=(C, -(-Y // 2), -(-X // 2)), chunks=(1, 1024, 1024),
                           dtype=levels[-1].dtype)
            _pool2(levels[-1], zn)
            levels.append(zn)
        C, Y, X = levels[0].shape
        meta = {"axes": "YXS" if rgb else "CYX", "PhysicalSizeX": px, "PhysicalSizeY": px,
                "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"}
        if not rgb:
            meta["Channel"] = {"Name": names}
        kw = dict(tile=(tile, tile), compression=comp, compressionargs=cargs)
        if rgb:
            kw.update(photometric="rgb")
        else:
            kw.update(photometric="minisblack")        # one page per channel (axes CYX)
        with tifffile.TiffWriter(part, bigtiff=True, ome=True) as tw:
            for i, z in enumerate(levels):
                shape = (z.shape[1], z.shape[2], 3) if rgb else z.shape
                extra = dict(subifds=len(levels) - 1, metadata=meta) if i == 0 else \
                    dict(subfiletype=1, metadata=None)
                tw.write(_tiles(z, tile, rgb), shape=shape, dtype=z.dtype, **kw, **extra)
                log.info("TIFF level %d/%d written (%d x %d)", i + 1, len(levels), z.shape[2],
                         z.shape[1])
        part.replace(out_path)
    finally:
        shutil.rmtree(work, ignore_errors=True)
        if part.exists():
            part.unlink()
    log.info("wrote %s (%.2f GB, %d levels, %.4f um/px)", out_path,
             out_path.stat().st_size / 1e9, len(levels), px)
    return out_path
