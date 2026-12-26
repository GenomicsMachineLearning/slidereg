"""What a TIFF says about itself (channel names, pixel size, how coarse each pyramid level is) and its levels as lazy arrays."""
from __future__ import annotations

import logging
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")

COARSEST_PX_UM = 10.0       # a coarser "pixel size" in a file is a screen resolution, not that of a microscope


def open_level(series, level=0):
    """Level ``level`` of a ``tifffile`` series.

    Since version 3.5 zarr asks a store for parts of an uncompressed chunk. tifffile hands out decoded tiles and refuses such a
    request (seen with 2026.12.12), so it is asked for the whole tile here, from which zarr takes what it needs."""
    import zarr

    store = series.aszarr(level=level)
    get = store.get

    async def whole_tile(key, prototype, byte_range=None):
        return await get(key, prototype)

    store.get = whole_tile
    return zarr.open(store, mode="r")


def check_complete(tf):
    """Stop when a file ends before its images do. What is missing would be read as black, or not be noticed at all. For an image
    in several files (a Xenium run) each of them is checked."""
    if _more_images_follow(tf):
        raise ValueError(f"{_file(tf)} is incomplete: the file ends after {tf.filehandle.size / 1e9:.3f} GB, before its last image. Copy it again")
    ends = {}
    for page in (page for level in tf.series[0].levels for page in level.pages if page is not None):
        ends[page.parent] = max(ends.get(page.parent, 0), *(start + n for start, n in zip(page.dataoffsets, page.databytecounts)), 0)
    for part, end in ends.items():
        if end > part.filehandle.size:
            raise ValueError(f"{_file(part)} is incomplete: the file ends after {part.filehandle.size / 1e9:.3f} GB, its pixels need "
                             f"{end / 1e9:.3f} GB. Copy it again")


def _file(tf):
    return Path(tf.filehandle.dirname) / tf.filehandle.name


def _more_images_follow(tf):
    """True if the last image directory that can be read points to a further one behind the end of the file."""
    fh, t = tf.filehandle, tf.tiff
    if not len(tf.pages):
        return True
    fh.seek(tf.pages[len(tf.pages) - 1].offset)
    n = struct.unpack(t.tagnoformat, fh.read(t.tagnosize))[0]
    fh.seek(n * t.tagsize, 1)
    pointer = fh.read(t.offsetsize)
    return len(pointer) < t.offsetsize or struct.unpack(t.offsetformat, pointer)[0] >= fh.size


def _ome_pixels(tf):
    """The ``Pixels`` element of the first image in the OME metadata of a ``TiffFile``, None without."""
    try:
        return ET.fromstring(tf.ome_metadata or "").find(".//{*}Pixels")
    except ET.ParseError:
        return None


def channel_names(tf):
    """The channel names in the OME metadata, None for a channel without a name; empty when no channel has one."""
    pixels = _ome_pixels(tf)
    names = [] if pixels is None else [c.get("Name") or None for c in pixels.findall("{*}Channel")]
    return names if any(names) else []


def ome_description(tf):
    """The description of the first image in the OME metadata, "" without."""
    try:
        return ET.fromstring(tf.ome_metadata or "").findtext("{*}Image/{*}Description") or ""
    except ET.ParseError:
        return ""


def ome_pixel_size_um(tf):
    """um/px from the OME metadata, None without or in an unknown unit."""
    pixels = _ome_pixels(tf)
    if pixels is None or not pixels.get("PhysicalSizeX"):
        return None
    unit = {"nm": 1e-3, "µm": 1.0, "um": 1.0, "mm": 1e3, "cm": 1e4, "m": 1e6}.get(
        pixels.get("PhysicalSizeXUnit", "µm").replace("\N{GREEK SMALL LETTER MU}", "µ"))
    return unit and float(pixels.get("PhysicalSizeX")) * unit


def tagged_pixel_size_um(page):
    """um/px from the TIFF resolution tags (None when absent or meaningless, such as the 72 dpi many programs write)."""
    try:
        xr = page.tags["XResolution"].value
        unit = page.tags["ResolutionUnit"].value
        ppu = xr[0] / xr[1]
    except Exception:
        return None
    unit = getattr(unit, "name", unit)
    um_per_unit = {"CENTIMETER": 1e4, 3: 1e4, "INCH": 25400.0, 2: 25400.0}.get(unit)
    if um_per_unit is None or ppu <= 1:
        return None
    px = um_per_unit / ppu
    return px if px < COARSEST_PX_UM else None


def _whole_factor(r):
    """Nearest power of two (within 2%), else nearest integer (within 1%), else None."""
    p2 = 2.0 ** round(np.log2(r))
    if abs(r - p2) / r < 0.02:
        return p2
    k = round(r)
    return float(k) if k >= 1 and abs(r - k) / r < 0.01 else None


def level_factor(shape0, shape, path="", level=0):
    """Downsample factor of a pyramid level relative to level 0 (sanity-checked).

    Levels are whole-number (usually 2**k) reductions of level 0, but their (Y, X) shape is rounded and some
    writers also crop the edge (an iSyntax -> OME-TIFF H&E: 99842 -> 24954 px at 4x, not 24960), so the shape
    ratio alone mis-states the pixel size (there by 0.03-0.06%, i.e. >10 um across a 2 cm slide). Snap the ratio
    to the downsample factor. When no consistent whole-number factor exists, warn and use the x shape ratio (as
    before); ``Image.calibrate`` then checks it against the image content.
    """
    rx, ry = shape0[1] / shape[1], shape0[0] / shape[0]
    f = _whole_factor(rx)
    if f is None or _whole_factor(ry) != f:
        log.warning(
            "%s: pyramid level %d shape %s vs level 0 %s is not a whole-number downsample (x %.4f, y %.4f); "
            "using the x shape ratio as its scale", path, level, tuple(shape), tuple(shape0), rx, ry)
        return rx
    return f


_CROP_WARNED = set()


def warn_cropped_levels(path, shapes):
    """Warn (once per file) about levels whose shape is not level 0 / f rounded, i.e. cropped at the edge: their
    pixel size is set from the downsample factor, which the shape ratio would mis-state."""
    shape0, bad = shapes[0], []
    for i, shape in enumerate(shapes[1:], 1):
        f = _whole_factor(shape0[1] / shape[1])
        if f is None or _whole_factor(shape0[0] / shape[0]) != f:
            continue
        k = int(f)
        if any(n not in (n0 // k, -(-n0 // k)) for n0, n in zip(shape0, shape)):
            bad.append((i, k, tuple(shape), (shape0[0] // k, shape0[1] // k), (shape0[1] / shape[1] / f - 1) * 100))
    if bad and str(path) not in _CROP_WARNED:
        _CROP_WARNED.add(str(path))
        worst = max(bad, key=lambda b: abs(b[4]))
        log.warning(
            "%s: pyramid levels %s are whole-number downsamples cropped at the edge (e.g. level %d: %dx, shape %s, "
            "expected %s); pixel sizes set from the downsample factor (the shape ratio would mis-scale them by "
            "%s%%)", path, ",".join(str(b[0]) for b in bad), worst[0], worst[1], worst[2], worst[3],
            ", ".join(f"{b[4]:+.3f}" for b in bad))
    return bad
