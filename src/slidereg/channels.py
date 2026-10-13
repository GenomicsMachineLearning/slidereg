"""Turn an image (fluorescence channel stack or RGB brightfield) into one registration channel.

A *channel spec* is one of:
  * ``"DAPI"`` / any channel name       -> that channel of a multichannel image
  * ``0``, ``3`` ...                    -> channel index
  * ``"hematoxylin"``                   -> H&E: hematoxylin optical density (colour deconvolution)
  * ``"gray_inv"``                      -> H&E: 1 - luminance (nuclei bright, like DAPI)
  * ``"gray"``                          -> luminance
  * a callable ``f(rgb_uint8_block) -> 2D float array`` for RGB images
"""
from __future__ import annotations

import numpy as np

RGB_SPECS = ("hematoxylin", "gray_inv", "gray")


def _hematoxylin(rgb):
    from skimage.color import rgb2hed

    return rgb2hed(rgb)[..., 0]


def _gray(rgb):
    return (rgb[..., :3].astype(np.float32) @ np.array([0.299, 0.587, 0.114], np.float32)) / 255.0


def _gray_inv(rgb):
    return 1.0 - _gray(rgb)


_RGB_FUNCS = {"hematoxylin": _hematoxylin, "gray_inv": _gray_inv, "gray": _gray}


def rgb_function(spec):
    if callable(spec):
        return spec
    try:
        return _RGB_FUNCS[spec]
    except KeyError:
        raise ValueError(f"unknown RGB channel {spec!r}; use one of {RGB_SPECS} or a callable")


def apply_rgb(rgb_block, spec, rows=1024):
    """Apply an RGB->channel function in row blocks (rgb2hed makes float64 copies)."""
    f = rgb_function(spec)
    out = np.empty(rgb_block.shape[:2], np.float32)
    for r in range(0, rgb_block.shape[0], rows):
        out[r:r + rows] = f(np.asarray(rgb_block[r:r + rows]))
    return out


def resolve_channel_index(spec, names):
    """Channel name or index -> integer index, with a helpful error."""
    if isinstance(spec, (int, np.integer)):
        if not 0 <= spec < len(names):
            raise IndexError(f"channel {spec} out of range (0..{len(names) - 1})")
        return int(spec)
    if spec in names:
        return list(names).index(spec)
    raise KeyError(f"channel {spec!r} not found; available: {list(names)}")


def rgb_tissue_mask(rgb, min_distance=25.0, smooth_px=2.0):
    """Tissue vs slide background for an RGB brightfield image (H&E): the background is the most
    common colour (scanner background, often tinted), tissue is anything clearly different from it.
    Returns a bool (Y, X) mask."""
    from scipy.ndimage import gaussian_filter

    small = np.asarray(rgb[::4, ::4, :3])
    q = (small >> 5).astype(np.int32)
    code = (q[..., 0] << 6) | (q[..., 1] << 3) | q[..., 2]
    mode = np.bincount(code.ravel(), minlength=512).argmax()
    sel = code == mode
    bg = small[sel].mean(axis=0)
    d = np.sqrt(((np.asarray(rgb[..., :3], dtype=np.float32) - bg.astype(np.float32)) ** 2).sum(-1))
    return gaussian_filter((d > min_distance).astype(np.float32), smooth_px) > 0.5
