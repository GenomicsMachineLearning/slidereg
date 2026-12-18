"""Open Xenium / CODEX (qptiff) / generic (pyramidal) TIFF images lazily, one object per level.

Only tile reads are done (via tifffile + zarr), so windows of a 100 GB slide are cheap. Do not
read windows through a dask array of the whole multichannel image: that loads whole planes.
"""
from __future__ import annotations

import glob
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .channels import RGB_SPECS, apply_rgb, resolve_channel_index
from .image import Level, robust_normalise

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
        self.dtype = stack.dtype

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

    def read(self, channel, r0=0, r1=None, c0=0, c1=None):
        """Float32 2D window of one registration channel (see ``channels``)."""
        r1 = self.shape[0] if r1 is None else r1
        c1 = self.shape[1] if c1 is None else c1
        if self.rgb:
            if channel not in RGB_SPECS and not callable(channel):
                raise ValueError(f"RGB image: channel must be one of {RGB_SPECS} or a callable")
            win = np.moveaxis(np.asarray(self.data[:, r0:r1, c0:c1]), 0, -1)
            return apply_rgb(win, channel)
        ci = resolve_channel_index(channel, self.channel_names)
        return np.asarray(self.data[ci, r0:r1, c0:c1], dtype=np.float32)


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
    raise ValueError(f"cannot infer the image kind of {path!r}; pass kind= one of {KINDS}")


def _ome_channel_names(tf):
    xml = tf.ome_metadata or ""
    return re.findall(r'<Channel [^>]*Name="([^"]+)"', xml)


def _tiff_pixel_size_um(page):
    """um/px from the TIFF resolution tags (None when absent or meaningless)."""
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
    return um_per_unit / ppu


def _snap_factor(r):
    """Nearest power of two (within 2%), else nearest integer (within 1%), else None."""
    p2 = 2.0 ** round(np.log2(r))
    if abs(r - p2) / r < 0.02:
        return p2
    k = round(r)
    return float(k) if k >= 1 and abs(r - k) / r < 0.01 else None


def _level_factor(shape0, shape, path="", level=0):
    """Downsample factor of a pyramid level relative to level 0 (sanity-checked).

    Levels are whole-number (usually 2**k) reductions of level 0, but their (Y, X) shape is rounded and some
    writers also crop the edge (an iSyntax -> OME-TIFF H&E: 99842 -> 24954 px at 4x, not 24960), so the shape
    ratio alone mis-states the pixel size (there by 0.03-0.06%, i.e. >10 um across a 2 cm slide). Snap the ratio
    to the downsample factor. When no consistent whole-number factor exists, warn and use the x shape ratio (as
    before); ``Image.calibrate`` then checks it against the image content.
    """
    import logging

    rx, ry = shape0[1] / shape[1], shape0[0] / shape[0]
    f = _snap_factor(rx)
    if f is None or _snap_factor(ry) != f:
        logging.getLogger("slidereg").warning(
            "%s: pyramid level %d shape %s vs level 0 %s is not a whole-number downsample (x %.4f, y %.4f); "
            "using the x shape ratio as its scale", path, level, tuple(shape), tuple(shape0), rx, ry)
        return rx
    return f


_CROP_WARNED = set()


def _check_cropped_levels(path, shapes):
    """Warn (once per file) about levels whose shape is not level 0 / f rounded, i.e. cropped at the edge: their
    pixel size is set from the downsample factor, which the shape ratio would mis-state."""
    import logging

    shape0, bad = shapes[0], []
    for i, shape in enumerate(shapes[1:], 1):
        f = _snap_factor(shape0[1] / shape[1])
        if f is None or _snap_factor(shape0[0] / shape[0]) != f:
            continue
        k = int(f)
        if any(n not in (n0 // k, -(-n0 // k)) for n0, n in zip(shape0, shape)):
            bad.append((i, k, tuple(shape), (shape0[0] // k, shape0[1] // k), (shape0[1] / shape[1] / f - 1) * 100))
    if bad and str(path) not in _CROP_WARNED:
        _CROP_WARNED.add(str(path))
        worst = max(bad, key=lambda b: abs(b[4]))
        logging.getLogger("slidereg").warning(
            "%s: pyramid levels %s are whole-number downsamples cropped at the edge (e.g. level %d: %dx, shape %s, "
            "expected %s); pixel sizes set from the downsample factor (the shape ratio would mis-scale them by "
            "%s%%)", path, ",".join(str(b[0]) for b in bad), worst[0], worst[1], worst[2], worst[3],
            ", ".join(f"{b[4]:+.3f}" for b in bad))
    return bad


def _open_levels(tf, px0_um, kind, path, channel_names=None, series=0):
    import zarr

    s = tf.series[series]
    axes = s.axes
    shape0 = None
    out = []
    for i, lev in enumerate(s.levels):
        z = zarr.open(s.aszarr(level=i), mode="r")
        rgb = False
        if axes in ("CYX", "QYX", "ZYX", "TYX"):
            data = z
        elif axes == "YX":
            data = _AddChannel(z)
        elif axes in ("YXS", "YXC"):
            data, rgb = _ChannelsFirst(z), lev.shape[-1] in (3, 4)
            if not rgb:
                raise ValueError(f"{path}: {lev.shape[-1]}-sample YXS image is not RGB")
        else:
            raise ValueError(f"{path}: unsupported TIFF axes {axes!r} (shape {lev.shape})")
        ny, nx = data.shape[1], data.shape[2]
        if shape0 is None:
            shape0 = (ny, nx)
        n_ch = data.shape[0]
        names = ["R", "G", "B"] if rgb else (list(channel_names or []) + [None] * n_ch)[:n_ch]
        names = [n if n is not None else f"channel_{j}" for j, n in enumerate(names)]
        f = _level_factor(shape0, (ny, nx), path, i)
        out.append(Image(data, px0_um * f, px0_um, shape0, names, rgb, i, str(path), kind, _keepalive=tf))
    _check_cropped_levels(path, [im.shape for im in out])
    for im in out:
        im.pyramid = out
    return out


def _open_xenium_with_stack_dapi(p, files, stack_path, px0, kind, path):
    """Xenium run whose ``morphology_focus`` DAPI file is empty or absent: the DAPI channel is the z maximum
    projection of ``morphology.ome.tif``; the other channels come from the remaining focus files."""
    import logging

    import tifffile
    import zarr

    log = logging.getLogger("slidereg")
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
        fs = tf.series[0]
        names = _ome_channel_names(tf) or names
        focus_levels = [zarr.open(fs.aszarr(level=i), mode="r") for i in range(len(fs.levels))]
        if [lv.shape[1:] for lv in focus_levels] != [lv.shape[1:] for lv in ss.levels]:
            raise ValueError(f"{p}: morphology_focus and morphology.ome.tif have different level shapes")
    out, shape0 = [], None
    for i, lev in enumerate(ss.levels):
        data = _DapiFromStack(focus_levels[i] if focus_levels else None,
                              zarr.open(ss.aszarr(level=i), mode="r"))
        ny, nx = data.shape[1], data.shape[2]
        shape0 = shape0 or (ny, nx)
        chn = (names + [None] * data.shape[0])[:data.shape[0]]
        chn = [n if n is not None else f"channel_{j}" for j, n in enumerate(chn)]
        f = _level_factor(shape0, (ny, nx), path, i)
        out.append(Image(data, px0 * f, px0, shape0, chn, False, i, str(path), kind, _keepalive=ts))
    _check_cropped_levels(path, [im.shape for im in out])
    for im in out:
        im.pyramid = out
    return out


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
            sorted(glob.glob(str(p / "morphology_focus.ome.tif")))
        px0 = pixel_size_um or json.loads((p / "experiment.xenium").read_text())["pixel_size"]
        stack_path = p / "morphology.ome.tif"
        dapi_missing = (not files) or any(Path(f).stat().st_size == 0 for f in files)
        if dapi_missing and stack_path.exists():
            return _open_xenium_with_stack_dapi(p, files, stack_path, px0, kind, path)
        if not files:
            raise FileNotFoundError(f"no morphology_focus image under {p}")
        tf = tifffile.TiffFile(files[0])
        return _open_levels(tf, px0, kind, path, _ome_channel_names(tf))
    tf = tifffile.TiffFile(str(p))
    if kind == "qptiff":
        n_ch = tf.series[0].shape[0]
        names = []
        for page in tf.pages[:n_ch]:
            m = re.search(r"<Biomarker>([^<]*)</Biomarker>", page.description or "")
            names.append(m.group(1) if m else None)
        px0 = pixel_size_um or _tiff_pixel_size_um(tf.pages[0])
        names = [n if n else None for n in names]
    elif kind == "tiff":
        names = _ome_channel_names(tf)
        px0 = pixel_size_um or _tiff_pixel_size_um(tf.pages[0])
        if px0 is None:
            try:
                px0 = float(re.search(r'PhysicalSizeX="([\d.eE+-]+)"', tf.ome_metadata or "").group(1))
            except Exception:
                px0 = None
    else:
        raise ValueError(f"unknown kind {kind!r}; use one of {KINDS}")
    if px0 is None:
        raise ValueError(f"{path}: pixel size not found in the file; pass pixel_size_um=")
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
    img = min(levels, key=lambda im: abs(np.log(im.px_um / target_um)))
    if len(levels) == 1 and img.shape[0] * img.shape[1] > _MAX_LEVEL_PIXELS:
        raise ValueError(
            f"{path}: the level closest to {target_um} um/px is {img.px_um:.3f} um/px "
            f"({img.shape[1]} x {img.shape[0]} px), too big to load. The file has no coarser "
            "pyramid levels: pass cache_dir= (CLI: --cache-dir) to build a reduced copy once.")
    return level_from_image(img, channel, calibrate)


def level_from_image(img: Image, channel, calibrate=True) -> Level:
    if calibrate:
        img.calibrate()
    tissue = None
    if img.rgb and img.shape[0] * img.shape[1] <= _MAX_LEVEL_PIXELS:
        from .channels import rgb_tissue_mask

        tissue = rgb_tissue_mask(np.moveaxis(np.asarray(img.data[:, :, :]), 0, -1))
    return Level(robust_normalise(img.read(channel)), float(img.px_um), float(img.px0_um),
                 tuple(img.shape0), img.level, tuple(img.shift_um), tissue)


_SHIFT_CACHE = {}


def measure_level_shift(pyramid, level, channel=0, n=12, win=256, seed=0, max_factor=16, return_px=False,
                        max_scale_err_px=0.25):
    """Median (x, y) um shift of ``pyramid[level]``'s grid vs mean-pooled level 0 on tissue, plus a scale check.

    Uses ``n`` tissue windows of ``win`` level-pixels, each phase-correlated against the mean-pooled level-0
    pixels it covers (an f x f block per level pixel, f = round(px_um / px0_um)). Falls back to (0, 0) with a
    warning if the level is too coarse to compare or the windows disagree.

    Scale check: under the level's stated ``px_um`` each window's offset is
    ``a + b * position``; b = 0 when px_um = f * px0_um, as it should be. If b would move points by more
    than ``max_scale_err_px`` level pixels across the level, the stated px_um is wrong (e.g. a pyramid
    whose level shape is not level 0 / f): px_um is corrected to px_um * (1 + b) and the shift set to a,
    with a warning. With ``return_px`` returns ``(shift, px_um)``, else the shift.
    """
    import logging

    from skimage.registration import phase_cross_correlation

    img0, imgL = pyramid[0], pyramid[level]
    key = (img0.path, img0.kind, level, str(channel), float(imgL.px_um))
    if key in _SHIFT_CACHE:
        out, px = _SHIFT_CACHE[key]
        return (out, px) if return_px else out
    log = logging.getLogger("slidereg")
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
    arr = small.read(channel)
    ys, xs = np.nonzero(arr > np.percentile(arr, 70))
    if len(ys) == 0:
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
        aL = imgL.read(channel, r, r + win, c, c + win)
        if aL.std() < 1e-6 * max(1.0, abs(aL.mean())) or (aL > np.percentile(aL, 50)).mean() == 0:
            continue
        a0 = img0.read(channel, r * f, (r + win) * f, c * f, (c + win) * f)
        a0 = a0.reshape(win, f, win, f).mean(axis=(1, 3))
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
    b = np.zeros(2)
    spread = np.ptp(pos, axis=0) >= 0.2 * ext                # windows spread enough to see a slope
    for j in np.flatnonzero(spread):
        b[j] = np.polyfit(pos[:, j], d[:, j], 1)[0]
    bb = float(b[spread].mean()) if spread.any() else 0.0
    if np.max(np.abs(b) * ext) > max_scale_err_px * px:
        log.warning("level %d (%.5f um/px): stated pixel size is off by %+.4f%% (x %+.4f%%, y %+.4f%%), i.e. "
                    "up to %.1f um across the level; corrected to %.5f um/px", level, px, bb * 100,
                    b[1] * 100, b[0] * 100, np.max(np.abs(b) * ext), px * (1 + bb))
        if abs(b[0] - b[1]) > 0.5 * abs(bb):
            log.warning("level %d: x and y scale errors differ; the corrected pixel size is their mean", level)
        px = px * (1 + bb)
        sh = d - bb * pos                                    # offsets under the corrected px_um
    med = np.median(sh, axis=0)
    if np.any(np.abs(sh - med).max(axis=0) > 0.5 * px):
        log.warning("level %d: grid shift measurements disagree (%s); not calibrated", level,
                    sh.std(axis=0))
        return none
    out = (float(med[1]), float(med[0]))                     # (x, y)
    log.info("level %d (%.3f um/px) grid shift vs level 0: x %+.3f y %+.3f um; scale check %+.4f%%", level,
             px, *out, bb * 100)
    _SHIFT_CACHE[key] = (out, px)
    return (out, px) if return_px else out
