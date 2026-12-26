"""Open Xenium / CODEX (qptiff) / generic (pyramidal) TIFF images lazily, one object per level.

Only tile reads are done (via tifffile + zarr), so windows of a 100 GB slide are cheap. Do not
read windows through a dask array of the whole multichannel image: that loads whole planes.
"""
from __future__ import annotations

import glob
import json
import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..core.channels import RGB_SPECS, apply_rgb, is_black, resolve_channel_index, rgb_tissue_mask
from ..core.image import Level, robust_normalise
from .tiff import channel_names, check_complete, level_factor, ome_pixel_size_um, open_level, tagged_pixel_size_um, warn_cropped_levels

log = logging.getLogger("slidereg")
_PX_WARNED = set()

KINDS = ("xenium", "qptiff", "tiff")


class _ChannelsFirst:
    """View a (Y, X, C) zarr array as (C, Y, X) for windowed reads."""

    def __init__(self, z):
        self.z = z
        self.shape = (z.shape[2], z.shape[0], z.shape[1])
        self.dtype = z.dtype

    def __getitem__(self, key):
        c, r, col = key
        win = np.asarray(self.z[r, col, :])
        return np.moveaxis(win, -1, 0)[c]


class _AddChannel:
    """View a (Y, X) zarr array as (1, Y, X)."""

    def __init__(self, z):
        self.z = z
        self.shape = (1,) + tuple(z.shape)
        self.dtype = z.dtype

    def __getitem__(self, key):
        c, r, col = key
        return np.asarray(self.z[r, col])[None][c]


class _DapiFromStack:
    """(C, Y, X) view of a Xenium morphology_focus image whose DAPI channel is replaced by the maximum
    projection over z of ``morphology.ome.tif`` (a ZYX stack, DAPI only). Used when ``ch0000_dapi.ome.tif``
    is missing or empty. ``focus`` may be None: the view is then the DAPI alone, (1, Y, X)."""

    def __init__(self, focus, stack):
        self.focus, self.stack = focus, stack
        ny, nx = stack.shape[1], stack.shape[2]
        self.shape = ((focus.shape[0] if focus is not None else 1), ny, nx)
        self.dtype, self.ndim = stack.dtype, 3

    def __getitem__(self, key):
        c, r, col = key
        idx = np.arange(self.shape[0])[c]
        scalar = np.ndim(idx) == 0
        out = []
        for ch in np.atleast_1d(idx):
            if ch == 0:
                out.append(np.asarray(self.stack[:, r, col]).max(axis=0))
            else:
                out.append(np.asarray(self.focus[int(ch), r, col]))
        out = np.stack(out)
        return out[0] if scalar else out


@dataclass
class Image:
    """One pyramid level of a (possibly huge) image: windowed (C, Y, X) access plus geometry."""

    data: object                 # array-like, shape (C, Y, X), supports data[c, r0:r1, c0:c1]
    px_um: float                 # um per pixel at this level
    px0_um: float                # um per pixel at scale0 (level 0 of the same file)
    shape0: tuple                # (Y, X) at scale0
    channel_names: list
    rgb: bool = False
    level: int = 0
    path: str = ""
    kind: str = ""
    shift_um: tuple = (0.0, 0.0)  # (x, y) um grid shift of this level, see ``calibrate``
    calibrated: bool = False
    pyramid: list = field(default=None, repr=False)     # all levels of the file, finest first
    _keepalive: object = field(default=None, repr=False)

    @property
    def shape(self):
        return tuple(self.data.shape[1:])

    @property
    def extent_um(self):
        return (self.shape0[0] * self.px0_um, self.shape0[1] * self.px0_um)

    def calibrate(self, channel=0, n=12, win=256, seed=0):
        """Measure and store the pixel-grid shift of this level relative to level 0, and check its scale.

        Coarser pyramid levels are not always mean-pooled from level 0: Xenium's, for example, are
        subsampled, which shifts the grid by (f - 1) / 2 full-resolution pixels (0.7 um at
        1.7 um/px). Registering on such a level without correcting for it bakes the shift into
        the transform. Measured with phase correlation against mean-pooled level-0 windows on
        tissue; the median over windows is stored in ``shift_um`` (x, y). Level 0 is 0 by
        definition. The same windows also check the level's pixel size (``px_um``): if the offset grows
        with position (a mis-stated scale), ``px_um`` is corrected with a warning; see
        ``measure_level_shift``. Returns the shift.
        """
        if self.calibrated or self.level == 0 or self.pyramid is None:
            self.calibrated = True
            return self.shift_um
        self.shift_um, self.px_um = measure_level_shift(self.pyramid, self.level, channel, n, win, seed,
                                                        return_px=True)
        self.calibrated = True
        return self.shift_um

    def read(self, channel, r0=0, r1=None, c0=0, c1=None, black=None):
        """Float32 2D window of one registration channel (see ``channels``). ``black``: the value for black areas of a colour
        image (``channels.is_black``), which would count as the strongest stain."""
        r1 = self.shape[0] if r1 is None else r1
        c1 = self.shape[1] if c1 is None else c1
        if self.rgb:
            if channel not in RGB_SPECS and not callable(channel):
                raise ValueError(f"RGB image: channel must be one of {RGB_SPECS} or a callable")
            win = np.moveaxis(np.asarray(self.data[:, r0:r1, c0:c1]), 0, -1)
            stain = apply_rgb(win, channel)
            if black is not None:
                stain[is_black(win)] = black
            return stain
        ci = resolve_channel_index(channel, self.channel_names)
        return np.asarray(self.data[ci, r0:r1, c0:c1], dtype=np.float32)

    def dask(self):
        """The whole level as a (C, Y, X) dask array, exactly as stored in the file (no resampling)."""
        import dask.array as da
        import zarr

        lazy = lambda a: da.from_zarr(a) if isinstance(a, zarr.Array) else da.from_array(a, chunks=(1, 1024, 1024)[-a.ndim:])
        if isinstance(self.data, _ChannelsFirst):
            a = da.moveaxis(lazy(self.data.z), -1, 0)[:len(self.channel_names)]            # RGBA: without the alpha channel
        elif isinstance(self.data, _AddChannel):
            a = lazy(self.data.z)[None]
        else:
            a = lazy(self.data)
        return a.rechunk((1, 1024, 1024))


def nearest_level(levels, target_um):
    """The pyramid level whose pixel size is closest to ``target_um``."""
    return min(levels, key=lambda im: abs(np.log(im.px_um / target_um)))


# ---------------------------------------------------------------------------------- detection

def detect_kind(path):
    p = Path(path)
    if p.is_dir() and (p / "experiment.xenium").exists():
        return "xenium"
    name = p.name.lower()
    if name.endswith(".qptiff"):
        return "qptiff"
    if name.endswith((".tif", ".tiff", ".svs", ".ndpi", ".scn", ".btf")):
        return "tiff"
    if p.is_dir():
        raise ValueError(f"{path}: a folder without experiment.xenium is no Xenium run")
    raise ValueError(f"{path}: cannot infer the image kind from the name; say which it is: {', '.join(KINDS)}")


def _is_colour(page, dtype, samples):
    """An H&E or other brightfield image, unlike a fluorescence image that was stored with its channels last."""
    return dtype == np.uint8 and (samples == 3 or samples == 4 and int(page.photometric) in (2, 6))              # RGB, YCbCr


def _open_levels(tf, px0_um, kind, path, names_in_file=None, series=0):
    s = tf.series[series]
    axes = s.axes
    shape0 = None
    out = []
    for i, lev in enumerate(s.levels):
        z = open_level(s, i)
        rgb = False
        if axes in ("CYX", "QYX", "IYX", "ZYX", "TYX"):                          # Q, I: pages without a word about what they are
            data = z
        elif axes == "YX":
            data = _AddChannel(z)
        elif axes in ("YXS", "YXC"):
            data, rgb = _ChannelsFirst(z), _is_colour(s.keyframe, lev.dtype, lev.shape[-1])
            if not rgb and i == 0:
                log.warning("%s: %s with %d values per pixel is read as fluorescence with that many channels; an H&E must be an "
                            "8-bit colour image", path, lev.dtype, lev.shape[-1])
        else:
            raise ValueError(f"{path}: unsupported TIFF axes {axes!r} (shape {lev.shape})")
        ny, nx = data.shape[1], data.shape[2]
        if shape0 is None:
            shape0 = (ny, nx)
        n_ch = data.shape[0]
        names = ["R", "G", "B"] if rgb else (list(names_in_file or []) + [None] * n_ch)[:n_ch]
        names = [n if n is not None else f"channel_{j}" for j, n in enumerate(names)]
        f = level_factor(shape0, (ny, nx), path, i)
        out.append(Image(data, px0_um * f, px0_um, shape0, names, rgb, i, str(path), kind, _keepalive=tf))
    warn_cropped_levels(path, [im.shape for im in out])
    for im in out:
        im.pyramid = out
    return out


def _open_xenium_with_stack_dapi(p, files, stack_path, px0, kind, path):
    """Xenium run whose ``morphology_focus`` DAPI file is empty or absent: the DAPI channel is the z maximum
    projection of ``morphology.ome.tif``; the other channels come from the remaining focus files."""
    import tifffile

    log.warning("%s: the DAPI file of morphology_focus is missing or empty; using the z maximum projection "
                "of morphology.ome.tif as DAPI", p.name)
    ts = tifffile.TiffFile(str(stack_path))
    ss = ts.series[0]
    if ss.axes != "ZYX":
        raise ValueError(f"{stack_path}: expected a ZYX stack, found axes {ss.axes!r}")
    focus_levels, names = None, ["DAPI"]
    good = [f for f in sorted(glob.glob(str(p / "morphology_focus" / "ch000*.ome.tif"))) if Path(f).stat().st_size > 0] \
        or [f for f in files if Path(f).stat().st_size > 0]
    if good:
        tf = tifffile.TiffFile(good[0])
        check_complete(tf)
        fs = tf.series[0]
        names = channel_names(tf) or names
        focus_levels = [open_level(fs, i) for i in range(len(fs.levels))]
        if [lv.shape[1:] for lv in focus_levels] != [lv.shape[1:] for lv in ss.levels]:
            raise ValueError(f"{p}: morphology_focus and morphology.ome.tif have different level shapes")
    out, shape0 = [], None
    for i in range(len(ss.levels)):
        data = _DapiFromStack(focus_levels[i] if focus_levels else None,
                              open_level(ss, i))
        ny, nx = data.shape[1], data.shape[2]
        shape0 = shape0 or (ny, nx)
        chn = (names + [None] * data.shape[0])[:data.shape[0]]
        chn = [n if n is not None else f"channel_{j}" for j, n in enumerate(chn)]
        f = level_factor(shape0, (ny, nx), path, i)
        out.append(Image(data, px0 * f, px0, shape0, chn, False, i, str(path), kind, _keepalive=ts))
    warn_cropped_levels(path, [im.shape for im in out])
    for im in out:
        im.pyramid = out
    return out


def _pixel_size(path, given, stated):
    """The pixel size that was given, else the one in the file. A contradiction is logged, once per file."""
    if given and stated and abs(given / stated - 1) > 0.01 and str(path) not in _PX_WARNED:
        _PX_WARNED.add(str(path))
        log.warning("%s states a pixel size of %.4g um, but %.4g um was given and is used", path, stated, given)
    return given or stated


def open_pyramid(path, kind=None, pixel_size_um=None, cache_dir=None, workers=None):
    """Open every pyramid level of an image as a list of ``Image`` (finest first).

    kind: 'xenium' (Xenium output dir, morphology_focus), 'qptiff' (Akoya/PhenoCycler), or
    'tiff' (any tifffile-readable file: OME-TIFF, pyramidal TIFF, SVS/NDPI via tifffile).
    pixel_size_um overrides the pixel size read from the file (needed for most H&E TIFFs).
    cache_dir: for a huge single-level RGB image (an H&E scan without a pyramid), build once (or
    reuse) a mean-pooled pyramid there (``pyramid_cache``); its levels are appended to the result.
    """
    import tifffile

    kind = kind or detect_kind(path)
    p = Path(path)
    if kind == "xenium":
        # older runs: morphology_focus_0000.ome.tif; v6 (software 4.x): ch0000_dapi.ome.tif, ...
        # (a multi-file OME-TIFF: opening the first file exposes all channels)
        files = sorted(glob.glob(str(p / "morphology_focus" / "*_0000.ome.tif"))) or \
            sorted(glob.glob(str(p / "morphology_focus" / "ch0000_*.ome.tif"))) or \
            sorted(glob.glob(str(p / "morphology_focus.ome.tif"))) or sorted(glob.glob(str(p / "morphology_focus" / "dapi*.ome.tif")))
        px0 = pixel_size_um or json.loads((p / "experiment.xenium").read_text())["pixel_size"]
        stack_path = p / "morphology.ome.tif"
        dapi_missing = (not files) or any(Path(f).stat().st_size == 0 for f in files)
        if dapi_missing and stack_path.exists():
            return _open_xenium_with_stack_dapi(p, files, stack_path, px0, kind, path)
        if not files:
            raise FileNotFoundError(f"no morphology_focus image under {p}")
        tf = tifffile.TiffFile(files[0])
        check_complete(tf)
        return _open_levels(tf, px0, kind, path, channel_names(tf) or ["DAPI"])        # its first channel is always the DAPI
    try:
        tf = tifffile.TiffFile(str(p))
    except tifffile.TiffFileError as e:
        raise ValueError(f"{path}: {e}") from None
    check_complete(tf)
    if kind == "qptiff":
        n_ch = tf.series[0].shape[0]
        names = []
        for page in tf.pages[:n_ch]:
            m = re.search(r"<Biomarker>([^<]*)</Biomarker>", page.description or "")
            names.append(m.group(1) if m else None)
        px0 = _pixel_size(path, pixel_size_um, tagged_pixel_size_um(tf.pages[0]))
        names = [n if n else None for n in names]
    elif kind == "tiff":
        names = channel_names(tf)
        px0 = _pixel_size(path, pixel_size_um, tagged_pixel_size_um(tf.pages[0]) or ome_pixel_size_um(tf))
    else:
        raise ValueError(f"unknown kind {kind!r}; use one of {KINDS}")
    if px0 is None:
        raise ValueError(f"{path}: the file does not tell its pixel size (pixel size not found); give it in um per pixel: --px-um NAME=0.25 "
                         "for `slidereg register`, --moving-px-um or --fixed-px-um for `register-nuclei`, --target-px-um for "
                         "`export-final`, px_um= in Python")
    if not px0 > 0:
        raise ValueError(f"{path}: a pixel size of {px0} um is not possible")
    levels = _open_levels(tf, px0, kind, path, names)
    if cache_dir and len(levels) == 1 and levels[0].rgb:
        _append_cache_levels(levels, px0, cache_dir, workers)
    return levels


def _append_cache_levels(levels, px0, cache_dir, workers=None):
    """Add the mean-pooled cache levels of a single-level RGB image to ``levels`` in place."""
    from .pyramid_cache import DEFAULT_FACTORS, ensure_cache

    img0 = levels[0]
    paths = ensure_cache(img0.path, px0, cache_dir, DEFAULT_FACTORS, workers)
    for f in sorted(paths):
        arr = np.load(paths[f], mmap_mode="r")
        im = Image(_ChannelsFirst(arr), px0 * f, px0, img0.shape0, ["R", "G", "B"], True,
                   len(levels), img0.path, img0.kind, calibrated=True, pyramid=levels,
                   _keepalive=arr)
        levels.append(im)


_MAX_LEVEL_PIXELS = 4e8                    # refuse to read a level bigger than this into memory


def load_level(path, kind=None, target_um=0.85, channel="DAPI", pixel_size_um=None,
               calibrate=True, cache_dir=None, workers=None) -> Level:
    """Read one registration channel at the pyramid level closest to ``target_um`` um/px.

    Returns a normalised 2D ``Level``. ``channel`` may be a channel name/index or, for RGB (H&E),
    'hematoxylin' | 'gray_inv' | 'gray' | a callable. ``calibrate`` measures the level's pixel-grid
    shift against level 0 (see ``Image.calibrate``); leave it on unless the level is known to be
    exactly mean-pooled.
    """
    levels = open_pyramid(path, kind, pixel_size_um, cache_dir, workers)
    img = nearest_level(levels, target_um)
    if len(levels) == 1 and img.shape[0] * img.shape[1] > _MAX_LEVEL_PIXELS:
        advice = "pass cache_dir= (CLI: --cache-dir) to build a reduced copy once" if img.rgb else "save it as an OME-TIFF with a pyramid"
        raise ValueError(
            f"{path}: the level closest to {target_um} um/px is {img.px_um:.3f} um/px "
            f"({img.shape[1]} x {img.shape[0]} px), too big to load. The file has no smaller copies of the image: {advice}")
    return level_from_image(img, channel, calibrate)


def level_from_image(img: Image, channel, calibrate=True) -> Level:
    if calibrate:
        img.calibrate()
    tissue = None
    if img.rgb and img.shape[0] * img.shape[1] <= _MAX_LEVEL_PIXELS:
        tissue = rgb_tissue_mask(np.moveaxis(np.asarray(img.data[:, :, :]), 0, -1))
    return Level(robust_normalise(img.read(channel, black=0)), float(img.px_um), float(img.px0_um),
                 tuple(img.shape0), img.level, tuple(img.shift_um), tissue)


_SHIFT_CACHE = {}


def measure_level_shift(pyramid, level, channel=0, n=12, win=256, seed=0, max_factor=16, return_px=False,
                        max_scale_err_px=0.25):
    """Median (x, y) um shift of ``pyramid[level]``'s grid vs mean-pooled level 0 on tissue, plus a scale check.

    Uses ``n`` tissue windows of ``win`` level-pixels, each phase-correlated against the mean-pooled level-0
    pixels it covers (an f x f block per level pixel, f = round(px_um / px0_um)). Falls back to (0, 0) with a
    warning if the level is too coarse to compare or the windows disagree.

    A window without a clear pattern can give any offset: up to a third of the windows are left out when the others agree.

    Scale check: under the level's stated ``px_um`` each window's offset is
    ``a + b * position``; b = 0 when px_um = f * px0_um, as it should be. If b would move points by more
    than ``max_scale_err_px`` level pixels across the level, and is more than three times its own error, the stated
    px_um is wrong (e.g. a pyramid whose level shape is not level 0 / f): px_um is corrected to px_um * (1 + b) and
    the shift set to a, with a warning. With ``return_px`` returns ``(shift, px_um)``, else the shift.
    """
    from scipy.stats import theilslopes
    from skimage.registration import phase_cross_correlation

    img0, imgL = pyramid[0], pyramid[level]
    key = (img0.path, img0.kind, level, str(channel), float(imgL.px_um))
    if key in _SHIFT_CACHE:
        out, px = _SHIFT_CACHE[key]
        return (out, px) if return_px else out
    px = float(imgL.px_um)
    none = ((0.0, 0.0), px) if return_px else (0.0, 0.0)
    f = int(round(imgL.px_um / img0.px_um))
    if f > max_factor:
        log.warning("level %d is %dx coarser than level 0: grid shift and scale not checked", level, f)
        return none
    # tissue positions from a small level (<= ~1500 px) of the same file
    small = next((im for im in pyramid if max(im.shape) <= 1500), pyramid[-1])
    if small.rgb and not callable(channel) and channel not in RGB_SPECS:
        channel = "gray_inv"
    arr = small.read(channel, black=np.nan)                 # black areas are no tissue; NaN is above nothing
    ys, xs = np.nonzero(arr > np.nanpercentile(arr, 70)) if np.isfinite(arr).any() else ((), ())
    if len(ys) == 0:
        log.warning("level %d: no tissue found, grid shift not calibrated", level)
        return none
    rng = np.random.default_rng(seed)
    shifts, centres = [], []
    for k in rng.permutation(len(ys)):
        if len(shifts) >= n:
            break
        cy = (ys[k] + .5) * small.px_um / imgL.px_um
        cx = (xs[k] + .5) * small.px_um / imgL.px_um
        r, c = int(cy) - win // 2, int(cx) - win // 2
        if r < 0 or c < 0 or r + win > imgL.shape[0] or c + win > imgL.shape[1]:
            continue
        aL = imgL.read(channel, r, r + win, c, c + win, black=np.nan)
        if np.isnan(aL).any():                              # the straight edge of a black area would count as a pattern
            continue
        if aL.std() < 1e-6 * max(1.0, abs(aL.mean())) or (aL > np.percentile(aL, 50)).mean() == 0:
            continue
        a0 = img0.read(channel, r * f, (r + win) * f, c * f, (c + win) * f, black=np.nan)
        a0 = a0.reshape(win, f, win, f).mean(axis=(1, 3))
        if np.isnan(a0).any():
            continue
        if min(aL.std(), a0.std()) < 0.05 * max(aL.std(), a0.std()):
            continue
        s, _, _ = phase_cross_correlation(a0, aL, upsample_factor=100, normalization=None)
        shifts.append(s * f * img0.px_um)                   # (dy, dx) um, see below
        centres.append((r + win / 2, c + win / 2))          # window centre, level px (y, x)
    if len(shifts) < 4:
        log.warning("level %d: only %d usable windows, grid shift not calibrated", level,
                    len(shifts))
        return none
    # phase_cross_correlation(a0, aL) returns the shift that registers aL onto a0, i.e. the true
    # centre of a level pixel = (f-block) assumed centre + s. Under the stated px_um the offset of
    # level position p (px) is d = s + p * (f * px0 - px_um); fit d = a + b * (p * px_um) per axis.
    sh, pos = np.array(shifts), np.array(centres) * px
    d = sh + np.array(centres) * (f * img0.px_um - px)
    ext = np.array(imgL.shape) * px
    b, error = np.zeros(2), np.zeros(2)
    spread = np.ptp(pos, axis=0) >= 0.2 * ext                # windows spread enough to see a slope
    for j in np.flatnonzero(spread):
        slope, start = theilslopes(d[:, j], pos[:, j])[:2]   # not moved by single windows that are far off
        rest = np.abs(d[:, j] - start - slope * pos[:, j])
        near = rest <= max(4.5 * np.median(rest), 0.05 * px)                  # 4.5 x the median: 3 standard deviations
        fit, cov = np.polyfit(pos[near, j], d[near, j], 1, cov=True)
        b[j], error[j] = fit[0], np.sqrt(cov[0, 0])
    bb = float(b[spread].mean()) if spread.any() else 0.0
    if np.any((np.abs(b) * ext > max_scale_err_px * px) & (np.abs(b) > 3 * error)):
        log.warning("level %d (%.5f um/px): stated pixel size is off by %+.4f%% (x %+.4f%%, y %+.4f%%), i.e. "
                    "up to %.1f um across the level; corrected to %.5f um/px", level, px, bb * 100,
                    b[1] * 100, b[0] * 100, np.max(np.abs(b) * ext), px * (1 + bb))
        if abs(b[0] - b[1]) > 0.5 * abs(bb):
            log.warning("level %d: x and y scale errors differ; the corrected pixel size is their mean", level)
        px = px * (1 + bb)
        sh = d - bb * pos                                    # offsets under the corrected px_um
    fits = np.abs(sh - np.median(sh, axis=0)).max(axis=1) <= 0.5 * px
    if fits.mean() < 2 / 3:
        log.warning("level %d: grid shift measurements disagree (%s); not calibrated", level,
                    sh.std(axis=0))
        return none
    med = np.median(sh[fits], axis=0)
    out = (float(med[1]), float(med[0]))                     # (x, y)
    log.info("level %d (%.3f um/px) grid shift vs level 0: x %+.3f y %+.3f um in %d of %d windows; scale check %+.4f%%", level,
             px, *out, int(fits.sum()), len(fits), bb * 100)
    _SHIFT_CACHE[key] = (out, px)
    return (out, px) if return_px else out
