"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use the default registration (no quality mask; it gave no accuracy gain).

Quality masks: keep only the part of the slide where BOTH images are usable, before registering.

Registering on regions where one image is empty (glass) or blurry (out of focus, autofluorescent stroma, a
folded edge) pulls the fit towards noise. This module finds, for each image separately,

* **tissue**: not background (the DAPI above the background valley of its histogram, as in ``find-tissue``;
  the H&E darker than the glass, Otsu on the tile luminance);
* **in focus**: a sharpness score per 50 um tile, the Tenengrad (mean Sobel gradient magnitude) divided by the
  local contrast, so that a dim but sharp region scores like a bright one. The cut-off is **adaptive**: a
  fraction (``blur_frac``, default 0.7) of the median score of the tissue tiles of that slide.
  For the H&E two other detectors are available for comparison: ``laplacian`` (variance of the Laplacian, the
  family HistoQC's blur module uses) and ``histoblur`` (the HistoBlur CNN: the DenseNet and weights of
  https://github.com/choosehappy/HistoBlur, run on 256 px tiles at 1 um per pixel; needs ``torch`` and the
  checkpoint path in ``histoblur_model``).

The two "good" maps are brought onto the Xenium grid (the H&E one through the whole-slide transform) and
intersected: ``QualityMask.good``. Registration then blanks both images outside it (with a soft edge), the local
refinement skips windows that are mostly outside it, the acceptance check only uses nuclei inside it, and ``qc``
reports the numbers inside and outside it.

``build_quality_mask`` is the entry point; ``plot_quality_mask`` draws it.
"""
from __future__ import annotations

from ._deprecated import deprecated

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, sobel, uniform_filter

log = logging.getLogger("slidereg")

GRID_UM = 12.5                 # spacing of the mask on the Xenium grid


# ------------------------------------------------------------------------------- focus scores

def _pick_level(levels, px_um):
    return min(levels, key=lambda im: abs(np.log(im.px_um / px_um)))


def _tile_maps(a, px_um, window_um=50.0, step_um=GRID_UM, sigma_um=0.7, detector="tenengrad"):
    """Sharpness score, mean intensity of ``a`` (2D float) per window, sampled every ~step_um.

    Returns (score, mean, actual step um). tenengrad: mean Sobel gradient magnitude / local std;
    laplacian: variance of the Laplacian / local variance."""
    from scipy.ndimage import laplace

    a = gaussian_filter(np.asarray(a, np.float32), sigma_um / px_um)
    w = max(int(round(window_um / px_um)), 3)
    s = max(int(round(step_um / px_um)), 1)
    if detector == "laplacian":
        g = laplace(a) ** 2
        num = uniform_filter(g, w)[::s, ::s]
        var = np.maximum(uniform_filter(a * a, w) - uniform_filter(a, w) ** 2, 0)[::s, ::s]
        score = num / (var + 1e-6)
    else:
        g = np.hypot(sobel(a, axis=0), sobel(a, axis=1)) / 8.0
        num = uniform_filter(g, w)[::s, ::s]
        std = np.sqrt(np.maximum(uniform_filter(a * a, w) - uniform_filter(a, w) ** 2, 0))[::s, ::s]
        score = num / (std + 1e-3 * (np.abs(a).mean() + 1e-6))
    mean = uniform_filter(a, w)[::s, ::s]
    return score.astype(np.float32), mean.astype(np.float32), s * px_um


def _clean(good, step_um, min_area_um2=2.5e4):
    """Drop specks and fill holes smaller than ``min_area_um2`` (large blurry islands stay removed)."""
    from skimage.morphology import remove_small_holes, remove_small_objects

    n = max(int(min_area_um2 / step_um ** 2), 1)
    g = remove_small_objects(good, max_size=n - 1)
    return remove_small_holes(g, max_size=n - 1)


def _adaptive_cut(score, tissue, blur_frac):
    vals = score[tissue & np.isfinite(score)]
    med = float(np.median(vals)) if vals.size else 0.0
    return blur_frac * med, med


def dapi_quality(levels, channel=0, work_um=0.85, window_um=50.0, blur_frac=0.7, min_area_um2=2.5e4):
    """Native maps for the DAPI: dict(score, tissue, good, step_um, thr, median, mean)."""
    from .tissue import background_threshold

    lv = _pick_level(levels, work_um)
    lv.calibrate()
    a = np.sqrt(np.maximum(lv.read(channel), 0)).astype(np.float32)        # variance-stabilised
    score, mean, step = _tile_maps(a, lv.px_um, window_um)
    raw_mean = mean ** 2
    thr_bg, hinfo = background_threshold(raw_mean, mode="tissue")
    tissue = raw_mean > thr_bg
    cut, med = _adaptive_cut(score, tissue, blur_frac)
    good = _clean(tissue & (score >= cut), step, min_area_um2)
    return dict(score=score, tissue=tissue, good=good, step_um=step, thr=cut, median=med, mean=mean,
                background_threshold=float(thr_bg), level_px_um=lv.px_um)


def he_quality(levels, detector="tenengrad", work_um=1.0, window_um=50.0, blur_frac=0.7, min_area_um2=2.5e4,
               histoblur_model=None, histoblur_class_ok=(0,)):
    """Native maps for the H&E, same keys as ``dapi_quality``. detector: tenengrad | laplacian | histoblur."""
    from skimage.filters import threshold_otsu

    lv = _pick_level(levels, work_um)
    rgb = np.asarray(lv.data[:, :, :])                                     # (3, h, w) uint8
    gray = (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]).astype(np.float32)
    score, mean, step = _tile_maps(gray, lv.px_um, window_um, detector="laplacian" if detector == "laplacian"
                                   else "tenengrad")
    valid = mean > 20                                                       # scanner padding is black (0)
    tissue = valid & (mean < threshold_otsu(mean[valid]))                   # tissue is darker than the glass
    cut, med = _adaptive_cut(score, tissue, blur_frac)
    good = tissue & (score >= cut)
    extra = {}
    if detector == "histoblur":
        sharp = histoblur_sharp_map(rgb, lv.px_um, step, mean.shape, histoblur_model, histoblur_class_ok)
        good = tissue & sharp
        extra["histoblur_classes"] = "sharp = classes %s" % (histoblur_class_ok,)
    return dict(score=score, tissue=tissue, good=_clean(good, step, min_area_um2), step_um=step, thr=cut,
                median=med, mean=mean, level_px_um=lv.px_um, detector=detector, **extra)


def histoblur_sharp_map(rgb, px_um, step_um, shape, model_path, ok_classes=(0,), patch=256, batch=64):
    """Boolean map (``shape`` tiles of ``step_um``) of the HistoBlur CNN calling a 256 px patch sharp.

    Uses the pretrained checkpoint of choosehappy/HistoBlur (class 0 = sharp, 1 = mildly, 2 = highly blurry)
    through torchvision's DenseNet; the checkpoint must match the pixel size (HE_10X.pth: 1 um)."""
    import torch
    from torchvision.models import DenseNet

    ck = torch.load(model_path, map_location="cpu", weights_only=False)
    net = DenseNet(growth_rate=ck["growth_rate"], block_config=ck["block_config"],
                   num_init_features=ck["num_init_features"], bn_size=ck["bn_size"], drop_rate=ck["drop_rate"],
                   num_classes=ck["nclasses"])
    net.load_state_dict(ck["model_dict"])
    net.eval()
    h, w = rgb.shape[1:]
    ys = list(range(0, h - patch + 1, patch))
    xs = list(range(0, w - patch + 1, patch))
    cls = np.full((len(ys), len(xs)), -1, np.int8)
    coords = [(i, j) for i in range(len(ys)) for j in range(len(xs))]
    for s in range(0, len(coords), batch):
        part = coords[s:s + batch]
        tiles = np.stack([rgb[:, ys[i]:ys[i] + patch, xs[j]:xs[j] + patch] for i, j in part])
        white = (tiles.min(axis=1) > 200).mean(axis=(1, 2))               # mostly glass: no call
        with torch.no_grad():
            out = net(torch.from_numpy(tiles).float() / 255.0).argmax(dim=1).numpy()
        for (i, j), o, wh in zip(part, out, white):
            cls[i, j] = -1 if wh > 0.5 else o
    # tiles -> the common step grid
    ty = (np.arange(shape[0]) + 0.5) * step_um / (patch * px_um) - 0.5
    tx = (np.arange(shape[1]) + 0.5) * step_um / (patch * px_um) - 0.5
    iy = np.clip(np.round(ty).astype(int), 0, cls.shape[0] - 1)
    ix = np.clip(np.round(tx).astype(int), 0, cls.shape[1] - 1)
    c = cls[np.ix_(iy, ix)]
    return np.isin(c, ok_classes) | (c == -1)                              # no call (glass): left to the tissue mask


# ---------------------------------------------------------------------------------- the mask

@dataclass
class QualityMask:
    """The usable region on the Xenium grid (``spacing_um``, node (i, j) at ((j + .5) s, (i + .5) s))."""

    spacing_um: float
    good: np.ndarray                  # bool: both images usable
    dapi_good: np.ndarray
    he_good: np.ndarray
    dapi_tissue: np.ndarray
    he_tissue: np.ndarray
    info: dict = field(default_factory=dict)
    feather_um: float = 25.0
    native: dict = field(default=None, repr=False)      # per-image native maps (not saved), for plotting
    _soft: np.ndarray = field(default=None, repr=False)
    _frac: dict = field(default_factory=dict, repr=False)

    # -- sampling ------------------------------------------------------------------------
    def _idx(self, x_um, y_um):
        return (np.asarray(y_um) / self.spacing_um - 0.5, np.asarray(x_um) / self.spacing_um - 0.5)

    def soft(self):
        if self._soft is None:
            self._soft = gaussian_filter(self.good.astype(np.float32), self.feather_um / self.spacing_um)
        return self._soft

    def weight(self, x_um, y_um):
        """Soft weight in [0, 1] (1 well inside the good region, 0 well outside) at fixed-frame positions."""
        iy, ix = self._idx(x_um, y_um)
        shp = np.shape(iy)
        return map_coordinates(self.soft(), [np.ravel(iy), np.ravel(ix)], order=1, mode="constant").reshape(shp)

    def weight_grid(self, x0_um, y0_um, px_um, ny, nx):
        """The soft weight on a regular grid of ``ny`` x ``nx`` pixels of ``px_um`` whose top-left pixel
        centre is at (x0_um + px/2, y0_um + px/2): fast, for cropping an image."""
        from scipy.ndimage import affine_transform

        g, f = self.spacing_um, px_um / self.spacing_um
        off = [(y0_um + px_um / 2) / g - 0.5, (x0_um + px_um / 2) / g - 0.5]
        return affine_transform(self.soft(), [f, f], offset=off, output_shape=(ny, nx), order=1,
                                mode="constant", cval=0.0).astype(np.float32)

    def contains(self, x_um, y_um):
        iy, ix = self._idx(x_um, y_um)
        shp = np.shape(iy)
        return map_coordinates(self.good.astype(np.float32), [np.ravel(iy), np.ravel(ix)], order=0,
                               mode="constant").reshape(shp) > 0.5

    def frac_in_window(self, x_um, y_um, win_um=60.0):
        """Fraction of the window of side ``win_um`` centred at each position that is good."""
        key = round(win_um, 3)
        if key not in self._frac:
            n = max(int(round(win_um / self.spacing_um)), 1)
            self._frac[key] = uniform_filter(self.good.astype(np.float32), n, mode="constant")
        iy, ix = self._idx(x_um, y_um)
        shp = np.shape(iy)
        return map_coordinates(self._frac[key], [np.ravel(iy), np.ravel(ix)], order=1, mode="constant").reshape(shp)

    def area_fraction(self, polygon, of="tissue"):
        """Fraction of a shapely polygon (fixed um) that is good. of="tissue": relative to the tissue that both
        images show inside the polygon (hand-drawn polygons are loose, so their area is mostly not tissue);
        of="area": relative to the whole polygon."""
        import shapely

        s = self.spacing_um
        x0, y0, x1, y1 = polygon.bounds
        xs = np.arange(max(x0, 0) + s / 4, x1, s / 2)
        ys = np.arange(max(y0, 0) + s / 4, y1, s / 2)
        X, Y = np.meshgrid(xs, ys)
        inside = shapely.contains_xy(polygon, X.ravel(), Y.ravel())
        if not inside.any():
            return 0.0
        x, y = X.ravel()[inside], Y.ravel()[inside]
        good = self.contains(x, y)
        if of == "area":
            return float(good.mean())
        iy, ix = self._idx(x, y)
        tissue = map_coordinates((self.dapi_tissue & self.he_tissue).astype(np.float32), [iy, ix], order=0,
                                 mode="constant") > 0.5
        if not tissue.any():                       # a mask without tissue maps (tests): fall back to the area
            return float(good.mean())
        return float((good & tissue).sum() / tissue.sum())

    # -- persistence ---------------------------------------------------------------------
    def save(self, path):
        np.savez_compressed(path, spacing_um=self.spacing_um, good=self.good, dapi_good=self.dapi_good,
                            he_good=self.he_good, dapi_tissue=self.dapi_tissue, he_tissue=self.he_tissue,
                            feather_um=self.feather_um, info=json.dumps(self.info))

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=False)
        return cls(float(z["spacing_um"]), z["good"], z["dapi_good"], z["he_good"], z["dapi_tissue"],
                   z["he_tissue"], json.loads(str(z["info"])), float(z["feather_um"]))


def _to_xenium_grid(native, step_um, shape, res=None, extent_um=None):
    """Sample a native boolean map on the Xenium grid; with ``res`` the Xenium positions are first moved onto
    the H&E (the native map's frame) through the whole-slide transform."""
    ny, nx = shape
    gx = (np.arange(nx) + 0.5) * GRID_UM
    gy = (np.arange(ny) + 0.5) * GRID_UM
    X, Y = np.meshgrid(gx, gy)
    if res is not None:
        X, Y = res.to_moving_um(X, Y)
    coords = [Y / step_um - 0.5, X / step_um - 0.5]
    return map_coordinates(native.astype(np.float32), coords, order=1, mode="constant") > 0.5


@deprecated("the default registration (no quality mask; it gave no accuracy gain)")
def build_quality_mask(fixed_path, moving_path, res, fixed_kind=None, moving_kind=None, fixed_channel=0,
                       fixed_pixel_size_um=None, moving_pixel_size_um=None, he_detector="tenengrad",
                       blur_frac=0.7, window_um=50.0, feather_um=25.0, histoblur_model=None,
                       dapi_blur_frac=None, he_blur_frac=None, keep_native=False):
    """The quality mask of a slide pair. ``res`` is the whole-slide transform (Xenium um -> H&E um).

    blur_frac: a tile is blurry below this fraction of the median score of the tissue tiles (per image;
    ``dapi_blur_frac`` / ``he_blur_frac`` override it). Returns a ``QualityMask``; with ``keep_native`` the
    native per-image maps are kept in ``mask.native`` (for plotting)."""
    from .loaders import open_pyramid

    f_levels = open_pyramid(fixed_path, fixed_kind, fixed_pixel_size_um)
    m_levels = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)
    log.info("quality mask: sharpness of the DAPI and of the H&E (%s)", he_detector)
    d = dapi_quality(f_levels, fixed_channel, window_um=window_um, blur_frac=dapi_blur_frac or blur_frac)
    h = he_quality(m_levels, he_detector, window_um=window_um, blur_frac=he_blur_frac or blur_frac,
                   histoblur_model=histoblur_model)
    ny, nx = int(np.ceil(res.fixed_extent_um[0] / GRID_UM)), int(np.ceil(res.fixed_extent_um[1] / GRID_UM))
    dg = _to_xenium_grid(d["good"], d["step_um"], (ny, nx))
    hg = _to_xenium_grid(h["good"], h["step_um"], (ny, nx), res)
    dt = _to_xenium_grid(d["tissue"], d["step_um"], (ny, nx))
    ht = _to_xenium_grid(h["tissue"], h["step_um"], (ny, nx), res)
    info = dict(he_detector=he_detector, blur_frac=blur_frac, window_um=window_um, feather_um=feather_um,
                dapi=dict(threshold=d["thr"], median_score=d["median"], background_threshold=d["background_threshold"],
                          level_px_um=d["level_px_um"]),
                he=dict(threshold=h["thr"], median_score=h["median"], level_px_um=h["level_px_um"]),
                fraction_of_dapi_tissue_good=float((dg & dt).sum() / max(dt.sum(), 1)),
                fraction_of_he_tissue_good=float((hg & ht).sum() / max(ht.sum(), 1)),
                fraction_of_both_tissue_good=float((dg & hg).sum() / max((dt & ht).sum(), 1)))
    q = QualityMask(GRID_UM, dg & hg, dg, hg, dt, ht, info, feather_um)
    if keep_native:
        q.native = dict(dapi=d, he=h)
    log.info("quality mask: %.0f%% of the DAPI tissue and %.0f%% of the H&E tissue are in focus; %.0f%% of the "
             "tissue seen by both is kept", 100 * info["fraction_of_dapi_tissue_good"],
             100 * info["fraction_of_he_tissue_good"], 100 * info["fraction_of_both_tissue_good"])
    return q


@deprecated("the default registration (no quality mask; it gave no accuracy gain)")
def sample_fractions(mask: QualityMask, polygons_by_name):
    """name -> fraction of the tissue of each sample polygon that is good."""
    return {k: mask.area_fraction(g) for k, g in polygons_by_name.items()}


@deprecated("the default registration (no quality mask; it gave no accuracy gain)")
def plot_quality_mask(mask: QualityMask, path, polygons_by_name=None, fractions=None, native=None, title=None):
    """Four panels on the Xenium grid: DAPI tissue and sharp part, H&E tissue and sharp part, the intersection
    with the sample polygons and the % of each that is kept."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MplPolygon

    s = mask.spacing_um
    ext = (0, mask.good.shape[1] * s / 1000, mask.good.shape[0] * s / 1000, 0)
    code = lambda tissue, good: tissue.astype(int) + (tissue & good).astype(int)     # 0 empty, 1 blurry, 2 good
    from matplotlib.colors import ListedColormap

    cmap = ListedColormap(["#222222", "#d62728", "#2ca02c"])
    fig, ax = plt.subplots(1, 4, figsize=(22, 12))
    ax[0].imshow(code(mask.dapi_tissue, mask.dapi_good), cmap=cmap, vmin=0, vmax=2, extent=ext, interpolation="nearest")
    ax[0].set_title(f"Xenium DAPI: tissue, in focus (green) / blurry (red)\n{100 * mask.info.get('fraction_of_dapi_tissue_good', float('nan')):.0f}% in focus")
    ax[1].imshow(code(mask.he_tissue, mask.he_good), cmap=cmap, vmin=0, vmax=2, extent=ext, interpolation="nearest")
    ax[1].set_title(f"H&E ({mask.info.get('he_detector', '?')}) moved to the Xenium grid\n{100 * mask.info.get('fraction_of_he_tissue_good', float('nan')):.0f}% in focus")
    both = mask.dapi_tissue & mask.he_tissue
    ax[2].imshow(code(both, mask.good), cmap=cmap, vmin=0, vmax=2, extent=ext, interpolation="nearest")
    ax[2].set_title(f"seen by both: kept (green) / removed (red)\n{100 * mask.info.get('fraction_of_both_tissue_good', float('nan')):.0f}% kept")
    ax[3].imshow(mask.soft(), cmap="gray", vmin=0, vmax=1, extent=ext)
    ax[3].set_title("weight applied to both images\n(soft edge)")
    if polygons_by_name:
        for a in ax[2:]:
            for k, g in polygons_by_name.items():
                x, y = np.asarray(g.exterior.coords).T / 1000
                a.plot(x, y, color="yellow" if (fractions or {}).get(k, 1) >= 0.7 else "cyan", lw=0.8)
                if a is ax[2]:
                    f = (fractions or {}).get(k)
                    a.text(g.centroid.x / 1000, g.centroid.y / 1000, k.replace("Case_", "") + ("" if f is None else f"\n{100 * f:.0f}%"),
                           fontsize=6, color="white", ha="center", va="center")
    for a in ax:
        a.set_xlabel("x (mm)")
    fig.suptitle(title or "Quality mask (the % under a sample number is the share of its tissue that is kept; yellow: at least 70%, cyan: less)")
    fig.tight_layout()
    fig.savefig(path, dpi=70)
    plt.close(fig)
