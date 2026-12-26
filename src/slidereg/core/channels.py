"""Turn an image (fluorescence channel stack or RGB brightfield) into one registration channel.

A *channel spec* is one of:
  * ``"DAPI"`` / any channel name       -> that channel of a multichannel image
  * ``0``, ``3`` ...                    -> the channel of that name (``488``), else of that index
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

    return rgb2hed(rgb[..., :3])[..., 0]                    # without the alpha channel, if there is one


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
    """Channel name or index -> integer index, with a helpful error. A channel that is named by the number (488) comes first."""
    names = [str(n) for n in names]
    if str(spec) in names:
        return names.index(str(spec))
    if isinstance(spec, (int, np.integer)):
        if not 0 <= spec < len(names):
            raise ValueError(f"channel {spec} out of range (0..{len(names) - 1})")
        return int(spec)
    raise ValueError(f"channel {spec!r} not found; available: {names}")


def is_black(rgb, below=10):
    """True where an 8-bit colour image is black: a slide scanner fills areas that way which it left out. Read as a stain, they
    would be the strongest of the whole image."""
    return np.asarray(rgb)[..., :3].max(axis=-1) < below


def rgb_tissue_mask(rgb, min_distance=25.0, smooth_px=2.0):
    """Tissue vs slide background for an RGB brightfield image (H&E): the background is the most
    common colour (scanner background, often tinted), tissue is anything clearly different from it,
    but neither black (``is_black``) nor pure white. Returns a bool (Y, X) mask."""
    from scipy.ndimage import gaussian_filter

    black = is_black(rgb)
    small = np.asarray(rgb[::4, ::4, :3])[~black[::4, ::4]]
    if not len(small):
        return np.zeros(black.shape, bool)
    q = (small >> 5).astype(np.int32)
    code = (q[..., 0] << 6) | (q[..., 1] << 3) | q[..., 2]
    mode = np.bincount(code.ravel(), minlength=512).argmax()
    sel = code == mode
    bg = small[sel].mean(axis=0)
    d = np.sqrt(((np.asarray(rgb[..., :3], dtype=np.float32) - bg.astype(np.float32)) ** 2).sum(-1))
    white = np.asarray(rgb)[..., :3].min(axis=-1) > 250
    return gaussian_filter(((d > min_distance) & ~black & ~white).astype(np.float32), smooth_px) > 0.5


def check_channel(spec, names, rgb=False):
    """Raise a ValueError that lists the choices when an image has no channel ``spec``."""
    if rgb:
        rgb_function(spec)
    else:
        resolve_channel_index(spec, names)


NUCLEAR_WORDS = ("dapi", "hoechst", "dna", "nucle")


def nuclear_channel(names, rgb=False):
    """The channel that shows the nuclei: hematoxylin for an RGB image, else the first channel named after a nuclear stain
    (DAPI, Hoechst, DNA, nuclei). An image with a single channel uses that one."""
    if rgb:
        return "hematoxylin"
    names = [str(n) for n in names]
    if "DAPI" in names:
        return "DAPI"
    for word in NUCLEAR_WORDS:
        for n in names:
            if word in n.lower():
                return n
    if len(names) == 1:
        return names[0]
    raise ValueError(f"no channel is named like a nuclear stain; choose one of {names}")
