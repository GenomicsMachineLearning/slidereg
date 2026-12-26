"""Pyramidal, tiled OME-TIFFs that QuPath, napari, the Xenium Explorer and slidereg itself can open."""
from __future__ import annotations

import numpy as np

from ..core.parallel import resolve_workers


def write_ome_tiff(path, levels, px_um, channel_names=None, rgb=False, tile=1024, workers=None, description=None):
    """Write a (C, Y, X) image (dask, zarr or numpy) as a pyramidal OME-TIFF (zlib, lossless); ``rgb``: 3 interleaved samples.

    ``levels``: the full-resolution image, or a list that starts with it and goes on with coarser levels, each half the size
    of the one before. Levels are added (2 x 2 means) until the last one fits in one tile, as the Xenium Explorer expects.
    The image is read and written in rows of tiles, so a whole slide never sits in memory. ``description``: a text about the
    image (read it with ``io.tiff.ome_description``)."""
    import dask.array as da
    import tifffile

    as_dask = lambda a: a if hasattr(a, "dask") else da.from_array(a, chunks=(1, 2 * tile, 2 * tile))
    levels = [as_dask(a) for a in (levels if isinstance(levels, (list, tuple)) else [levels])]
    dtype, n_channels = levels[0].dtype, levels[0].shape[0]
    while max(levels[-1].shape[1:]) > tile:
        half = da.coarsen(np.mean, levels[-1], {1: 2, 2: 2}, trim_excess=True)
        levels.append((half if dtype.kind == "f" else half.round()).astype(dtype))

    def tiles(level):
        for channels in [slice(None)] if rgb else [[c] for c in range(n_channels)]:
            for r in range(0, level.shape[1], tile):
                band = np.moveaxis(np.asarray(level[channels, r:r + tile]), 0, -1)              # (rows, X, samples)
                for c in range(0, level.shape[2], tile):
                    part = band[:, c:c + tile]
                    block = np.zeros((tile, tile, band.shape[2]), dtype)
                    block[:part.shape[0], :part.shape[1]] = part
                    yield block if rgb else block[..., 0]

    size = dict(PhysicalSizeX=px_um, PhysicalSizeXUnit="µm", PhysicalSizeY=px_um, PhysicalSizeYUnit="µm")
    metadata = dict(axes="YXS", **size) if rgb else dict(axes="CYX", **size)
    if channel_names is not None and not rgb:
        metadata["Channel"] = dict(Name=[str(c) for c in channel_names])
    if description:
        metadata["Description"] = description
    options = dict(photometric="rgb" if rgb else "minisblack", tile=(tile, tile), compression="zlib", resolutionunit="CENTIMETER",
                   dtype=dtype, maxworkers=resolve_workers(workers))
    with tifffile.TiffWriter(path, bigtiff=True, ome=True) as tif:
        for i, level in enumerate(levels):
            shape = (level.shape[1], level.shape[2], n_channels) if rgb else level.shape
            extra = dict(subfiletype=1) if i else dict(subifds=len(levels) - 1, metadata=metadata)
            tif.write(tiles(level), shape=shape, resolution=(1e4 / (px_um * 2**i),) * 2, **extra, **options)


def halving_levels(multiscale):
    """The stored levels of a SpatialData multiscale image, finest first, as long as each halves the one before."""
    levels = [multiscale["scale0"].image.data]
    for name in list(multiscale.keys())[1:]:
        level = multiscale[name].image.data
        if not all(abs(2 * new - old) <= 1 for new, old in zip(level.shape[1:], levels[-1].shape[1:])):
            break
        levels.append(level)
    return levels
