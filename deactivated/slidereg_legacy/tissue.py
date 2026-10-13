"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use hand-drawn sample polygons (export-final --samples-geojson).

Find the tissue samples on a slide automatically, as one polygon per sample, from the DAPI image.

**EXPERIMENTAL.** The defaults were chosen on a handful of slides and the count of samples is right on only
some of them (see ``docs/find-tissue.md``). Always look at the plot, and prefer hand-drawn polygons when you
have them. The interface and the defaults may change.

Idea: the DAPI intensities of a slide have roughly three populations: **background** (glass, no
signal), **tissue** (dim, diffuse signal) and **nuclei** (bright). The threshold between background
and tissue is the first valley of the histogram of log intensity. Everything above it is tissue.

Steps (every length is in um, so the result does not depend on the image resolution):

 1. read the DAPI channel mean-pooled to about ``work_um`` per pixel and smooth it (``smooth_um``);
 2. histogram of log intensity -> the valley after the background peak = the threshold
    (``threshold`` overrides it);
 3. threshold, remove specks (``min_speck_um2``), fill holes;
 4. **split** pieces joined by a thin bridge: an opening with a disc of diameter ``bridge_um`` separates
    them, and a watershed gives the bridge pixels back to the nearest piece. The opening is applied to
    the brighter *core* of the tissue (threshold ``core_frac`` of the way, on a log scale, from the
    background threshold to the tissue peak; 0 turns this off), because the gap between two sections is
    often dim rather than dark;
 4b. pieces whose shared border is not dimmer than the tissue itself (median border intensity below
    ``seam_ratio`` times the lower piece median) are joined again: the split was inside one section;
 5. **merge** a small piece (< ``min_sample_um2``; by default adaptive: the larger of ``min_sample_floor_um2`` (0.2 mm2)
    and ``min_sample_frac`` = 20% of the median area of the clear samples, those over 5x the floor) into its nearest neighbour if the gap is at most
    ``merge_gap_um``; a small piece with no neighbour that close is dropped (debris);
 6. each piece is closed over gaps of ``merge_gap_um``, its holes are filled and its outline is
    simplified into a polygon (coordinates in um).

``find_tissue`` returns the polygons and a diagnostics dict; ``polygons_to_geojson`` writes them in the
format ``register-samples`` reads, and ``plot_tissue`` draws the histogram and the result.
"""
from __future__ import annotations

from ._deprecated import deprecated

import json
import logging
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")

_WARNED = False


def _experimental():
    """Say once per process that this module is experimental."""
    global _WARNED
    if not _WARNED:
        _WARNED = True
        log.warning("slidereg.tissue is EXPERIMENTAL: check the polygons on the plot (find-tissue --plot) "
                    "and prefer hand-drawn polygons when you have them")

DEFAULTS = dict(work_um=4.0, smooth_um=8.0, min_speck_um2=20000.0, bridge_um=200.0,
                min_sample_um2=None, min_sample_floor_um2=2.0e5, min_sample_frac=0.2, merge_gap_um=400.0, simplify_um=10.0, core_frac=0.6, seam_ratio=0.65)


def read_pooled(levels, channel=0, work_um=4.0, rows_per_strip=2048):
    """The channel mean-pooled to about ``work_um`` per pixel, read in strips from the finest level
    that is at least 2x finer than ``work_um`` (subsampled pyramid levels would be noisy).
    Returns (array float32, pixel size um)."""
    cands = [lv for lv in levels if lv.px_um <= work_um / 2 + 1e-6]
    lv = max(cands, key=lambda l: l.px_um) if cands else levels[0]
    f = max(int(round(work_um / lv.px_um)), 1)
    ny, nx = lv.shape
    oy, ox = ny // f, nx // f
    out = np.zeros((oy, ox), np.float32)
    step = max(rows_per_strip // f, 1) * f
    for r0 in range(0, oy * f, step):
        r1 = min(r0 + step, oy * f)
        a = lv.read(channel, r0, r1, 0, ox * f)
        out[r0 // f:r1 // f] = a.reshape((r1 - r0) // f, f, ox, f).mean(axis=(1, 3))
    return out, lv.px_um * f


def background_threshold(img, bins=200, smooth_bins=2.0, valley_ratio=0.8, mode="tissue"):
    """Threshold between background and tissue from the histogram of log intensity.

    ``mode="first"``: the lowest point between the dark end of the histogram and the first peak. ``"tissue"``
    (default): the lowest point between the first and the second peak (see below).

    Finds the peaks of the smoothed histogram; the threshold is the lowest point between the first
    (background) peak and the next one (tissue); peaks whose valley is not below ``valley_ratio`` of
    the lower one count as one population. With a single peak it falls back to Otsu's
    threshold. Returns (threshold in intensity units, info dict with the histogram)."""
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    from skimage.filters import threshold_otsu

    v = np.log1p(np.asarray(img, np.float64).ravel())
    hi = np.percentile(v, 99.9)
    hist, edges = np.histogram(v, bins=bins, range=(0.0, hi))
    centres = 0.5 * (edges[1:] + edges[:-1])
    # the histogram is dominated by the background spike: work on its square root so the tissue and
    # nuclei populations show up as peaks beside it
    sm = gaussian_filter1d(np.sqrt(hist.astype(np.float64)), smooth_bins)
    # the dark mass at the start can be 10x taller than everything else: scale the prominence limit by
    # the tallest point after the steep fall, not by that mass
    k0 = int(np.argmax(np.diff(sm) > 0)) if (np.diff(sm) > 0).any() else 0
    cand, _ = find_peaks(sm, prominence=0.03 * sm[k0:].max())
    # two neighbouring peaks are one population unless the valley between them is clearly lower
    # (an unstructured background often has two close bumps)
    peaks = []
    for c in cand:
        if peaks:
            valley = sm[peaks[-1]:c + 1].min()
            if valley > valley_ratio * min(sm[peaks[-1]], sm[c]):
                if sm[c] > sm[peaks[-1]]:
                    peaks[-1] = c
                continue
        peaks.append(c)
    method = "valley"
    if mode == "first" and len(peaks) >= 1:
        # the mass at the dark end (glass, no signal) falls steeply; the threshold is the lowest point
        # between it and the first peak that follows
        k = int(np.argmin(sm[:peaks[0] + 1]))
        thr_log = centres[k]
        method = "first_valley"
    elif len(peaks) >= 2:
        a, b = peaks[0], peaks[1]
        k = a + int(np.argmin(sm[a:b + 1]))
        thr_log = centres[k]
    else:
        method = "otsu"
        thr_log = threshold_otsu(v[v > 0]) if (v > 0).any() else 0.0
    return float(np.expm1(thr_log)), dict(method=method, hist=hist, centres=centres, smooth=sm,
                                          peaks=[float(np.expm1(centres[p])) for p in peaks])


def _opening(mask, r):
    """Binary opening with a disc of radius r (pixels) through distance transforms (fast for big r).
    The image border counts as tissue, so tissue touching the border is not eroded."""
    from scipy import ndimage as ndi

    pad = int(r) + 2
    m = np.pad(mask, pad, mode="edge")
    core = ndi.distance_transform_edt(m) > r
    out = ndi.distance_transform_edt(~core) <= r
    return out[pad:-pad, pad:-pad] & mask


def _closing(mask, r):
    """Binary closing with a disc of radius r (pixels) through distance transforms."""
    from scipy import ndimage as ndi

    pad = int(r) + 2
    m = np.pad(mask, pad)
    grown = ndi.distance_transform_edt(~m) <= r
    out = ndi.distance_transform_edt(grown) > r
    return (out | m)[pad:-pad, pad:-pad]


def _split(mask, bridge_px, core=None):
    """Label the pieces of ``mask``; pieces joined by a bridge thinner than ``bridge_px`` are split.
    ``core`` (a brighter mask inside ``mask``) is what gets opened: a dim seam that the background
    threshold misses separates the cores, and the watershed gives the dim pixels back."""
    from scipy import ndimage as ndi
    from skimage.segmentation import watershed

    lab0, n0 = ndi.label(mask)
    if n0 == 0 or bridge_px < 2:
        return lab0
    r = int(round(bridge_px / 2))
    opened = _opening(mask if core is None else core & mask, r) & mask
    markers, nm = ndi.label(opened)
    if nm == 0:
        return lab0
    dist = ndi.distance_transform_edt(mask)
    lab = watershed(-dist, markers, mask=mask)
    # a connected piece too thin to survive the opening keeps its own label
    left = mask & (lab == 0)
    extra, ne = ndi.label(left)
    lab[left] = extra[left] + nm
    return lab


def _merge_without_seam(lab, img, seam_ratio, group=None):
    """Undo splits that are not along a dim seam: two touching pieces are joined again when the median
    intensity on their shared border is at least ``seam_ratio`` times the lower of the two pieces' own
    medians (a real gap between two sections is dimmer than the tissue on either side). Pieces with
    different ``group`` ids (splits made by the thin-bridge rule) are never joined."""
    n = int(lab.max())
    if n < 2 or seam_ratio <= 0:
        return lab
    med = np.zeros(n + 1)
    for i in range(1, n + 1):
        med[i] = np.median(img[lab == i])
    pairs = {}
    for a_sl, b_sl in (((slice(None), slice(None, -1)), (slice(None), slice(1, None))),
                       ((slice(None, -1), slice(None)), (slice(1, None), slice(None)))):
        la, lb = lab[a_sl], lab[b_sl]
        m = (la != lb) & (la > 0) & (lb > 0)
        if not m.any():
            continue
        lo, hi = np.minimum(la[m], lb[m]), np.maximum(la[m], lb[m])
        v = 0.5 * (img[a_sl][m] + img[b_sl][m])
        for k in np.unique(lo * (n + 1) + hi):
            sel = (lo * (n + 1) + hi) == k
            pairs.setdefault((int(k // (n + 1)), int(k % (n + 1))), []).append(v[sel])
    parent = list(range(n + 1))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b), vs in pairs.items():
        if group is not None and group[a] != group[b]:
            continue
        border = float(np.median(np.concatenate(vs)))
        if border >= seam_ratio * min(med[a], med[b]):
            parent[find(a)] = find(b)
    out = np.zeros_like(lab)
    for i in range(1, n + 1):
        out[lab == i] = find(i)
    return out


def _merge_small(lab, px_um, min_area_um2, gap_um):
    """Merge pieces smaller than ``min_area_um2`` into the nearest other piece within ``gap_um``; drop
    the ones with no such neighbour. Smallest first (a merged piece counts with its new neighbour's
    area). Returns (labels renumbered 1..n, merge log)."""
    from scipy import ndimage as ndi

    gap_px = int(np.ceil(gap_um / px_um))
    log_ = []
    while True:
        areas = np.bincount(lab.ravel(), minlength=lab.max() + 1) * px_um ** 2
        areas[0] = np.inf
        small = [i for i in np.argsort(areas) if 0 < areas[i] < min_area_um2]
        if not small:
            break
        i = small[0]
        sl = ndi.find_objects((lab == i).astype(np.uint8))[0]
        r0, r1 = max(sl[0].start - gap_px - 1, 0), min(sl[0].stop + gap_px + 1, lab.shape[0])
        c0, c1 = max(sl[1].start - gap_px - 1, 0), min(sl[1].stop + gap_px + 1, lab.shape[1])
        win = lab[r0:r1, c0:c1]
        m = win == i
        dist = ndi.distance_transform_edt(~m)
        d = np.where((win > 0) & ~m, dist, np.inf)
        j = np.unravel_index(np.argmin(d), d.shape)
        gap = d[j] * px_um
        touch = win[(win > 0) & ~m & (dist <= 2.0)]
        if len(touch):                        # touching pieces: join the one it shares most border with
            target, gap = int(np.bincount(touch).argmax()), 0.0
        else:
            target = int(win[j])
        if np.isfinite(gap) and gap <= gap_um:
            lab[lab == i] = target
            log_.append(dict(piece_um2=float(areas[i]), action="merged", gap_um=float(gap)))
        else:
            lab[lab == i] = 0
            log_.append(dict(piece_um2=float(areas[i]), action="dropped", gap_um=float(gap)))
    keep = [i for i in np.unique(lab) if i > 0]
    out = np.zeros_like(lab)
    for k, i in enumerate(keep, 1):
        out[lab == i] = k
    return out, log_


def _polygon_of(mask, px_um, close_px, simplify_um):
    """Outline polygon (um, holes filled) of the largest blob of a boolean mask."""
    from scipy import ndimage as ndi
    from shapely.geometry import Polygon
    from skimage.measure import find_contours

    if close_px >= 1:
        m = _closing(mask, close_px)
    else:
        m = mask
    m = ndi.binary_fill_holes(m)
    lab, n = ndi.label(m)
    if n > 1:
        m = lab == (1 + int(np.argmax(np.bincount(lab.ravel())[1:])))
    padded = np.pad(m, 1).astype(np.float32)
    best = max(find_contours(padded, 0.5), key=len)
    xy = (best[:, ::-1] - 1.0 + 0.5) * px_um                    # (x, y), pixel centres -> um
    poly = Polygon(xy).buffer(0)
    if simplify_um:
        poly = poly.simplify(simplify_um)
    return poly


def _label_pieces(mask, sm, px, thr, peaks, p):
    """Split the tissue mask into pieces: (a) at thin bridges; (b) inside each piece, at dim seams found on
    the bright core, undoing the cores' over-splitting where the border is as bright as the tissue.
    Returns (labels, core threshold)."""
    t_tissue = peaks[1] if len(peaks) > 1 else thr * 3.0
    thr_core = thr * (max(t_tissue, thr) / thr) ** p["core_frac"]
    lab_a = _split(mask, p["bridge_um"] / px)
    if p["core_frac"] <= 0:
        return lab_a, thr_core
    lab_b = _split(mask, p["bridge_um"] / px, core=sm > thr_core)
    key = lab_a.astype(np.int64) * (int(lab_b.max()) + 1) + lab_b
    uniq, inv = np.unique(key, return_inverse=True)
    lab = np.where(key > 0, inv.reshape(key.shape), 0).astype(np.int32) if uniq[0] == 0 else \
        (inv.reshape(key.shape) + 1).astype(np.int32)
    group = np.zeros(int(lab.max()) + 1, np.int64)
    group[lab.ravel()] = lab_a.ravel()
    return _merge_without_seam(lab, sm, p["seam_ratio"], group), thr_core


def auto_min_sample(areas_um2, floor_um2, frac):
    """Smallest sample area: ``frac`` of the median area of the pieces that are clearly samples (at least
    5x the floor), but never below ``floor_um2``."""
    areas = np.asarray(areas_um2, float)
    ref = areas[areas >= 5 * floor_um2]
    return max(floor_um2, frac * float(np.median(ref))) if len(ref) else floor_um2


def _pieces_to_polygons(lab, px, p, min_sample=None):
    """Merge small pieces, close gaps and turn every piece into a polygon. Returns (polygons, merge log)."""
    import shapely.affinity

    if min_sample is None:
        min_sample = p["min_sample_um2"]
    if min_sample is None:
        areas = np.bincount(lab.ravel())[1:] * px ** 2
        min_sample = auto_min_sample(areas[areas > 0], p["min_sample_floor_um2"], p["min_sample_frac"])
    lab, merge_log = _merge_small(lab, px, min_sample, p["merge_gap_um"])
    close_px = int(round(p["merge_gap_um"] / 2 / px))
    polys = []
    for i in range(1, int(lab.max()) + 1):
        m = lab == i
        if not m.any():
            continue
        # close gaps up to ``merge_gap_um`` (merged fragments, sparse regions inside a section) in a
        # window around the piece, without taking pixels from another piece
        ys, xs = np.nonzero(m)
        pad = close_px + 4
        r0, r1 = max(ys.min() - pad, 0), min(ys.max() + pad + 1, m.shape[0])
        c0, c1 = max(xs.min() - pad, 0), min(xs.max() + pad + 1, m.shape[1])
        win = m[r0:r1, c0:c1]
        other = (lab[r0:r1, c0:c1] > 0) & ~win
        closed = _closing(win, close_px) & ~other
        g = _polygon_of(closed, px, 0, p["simplify_um"])
        polys.append(shapely.affinity.translate(g, c0 * px, r0 * px))
    polys = [g for g in polys if g.area > 0]
    polys.sort(key=lambda g: g.centroid.x)
    return polys, merge_log


def _load_smoothed(fixed, kind, channel, p):
    """(pooled image, pixel size um, smoothed image) from a path or a 2D array (``p['pixel_size_um']``)."""
    from scipy import ndimage as ndi

    if isinstance(fixed, np.ndarray):
        img, px = fixed.astype(np.float32), float(p["pixel_size_um"])
    else:
        from .channels import resolve_channel_index
        from .loaders import open_pyramid

        levels = open_pyramid(fixed, kind, p["pixel_size_um"])
        ci = resolve_channel_index(channel, levels[0].channel_names)
        img, px = read_pooled(levels, ci, p["work_um"])
    sm = ndi.gaussian_filter(img, max(p["smooth_um"] / px, 0.0)) if p["smooth_um"] else img
    return img, px, sm


@deprecated("hand-drawn sample polygons (export-final --samples-geojson)")
def find_tissue(fixed, kind=None, channel=0, expect=None, **params):
    """EXPERIMENTAL. Find the tissue samples of a slide as polygons (um) from the DAPI channel.

    fixed: a Xenium output dir (or any image ``open_pyramid`` reads), or a 2D array together with
        ``pixel_size_um=`` in params. channel: the DAPI channel (index or name).
    params: ``work_um, smooth_um, threshold, min_speck_um2, bridge_um, min_sample_um2,
        merge_gap_um, simplify_um, core_frac, seam_ratio, min_sample_floor_um2, min_sample_frac`` (see the module docstring; ``DEFAULTS`` lists the defaults).
    Returns (polygons sorted left to right, diagnostics dict). ``expect`` is only used to log a
    warning when the count differs.
    """
    from scipy import ndimage as ndi
    from skimage.morphology import remove_small_objects

    _experimental()
    p = dict(DEFAULTS, threshold=None, pixel_size_um=None, valley="tissue")
    unknown = set(params) - set(p)
    if unknown:
        raise TypeError(f"unknown parameters {sorted(unknown)}")
    p.update(params)
    img, px, sm = _load_smoothed(fixed, kind, channel, p)
    thr, hinfo = background_threshold(sm, mode=p["valley"])
    if p["threshold"] is not None:
        thr, hinfo["method"] = float(p["threshold"]), "manual"
    mask = sm > thr
    min_speck_px = max(int(p["min_speck_um2"] / px ** 2), 1)
    mask = remove_small_objects(mask, max_size=min_speck_px - 1)
    mask = ndi.binary_fill_holes(mask)
    lab, thr_core = _label_pieces(mask, sm, px, thr, hinfo["peaks"], p)
    n_split = len(np.unique(lab)) - 1
    polys, merge_log = _pieces_to_polygons(lab, px, p)
    diag = dict(threshold=thr, threshold_core=thr_core, threshold_method=hinfo["method"], peaks=hinfo["peaks"],
                pixel_size_um=px, shape=img.shape, n_before_merge=n_split, n_samples=len(polys),
                merge_log=merge_log, n_merged=sum(m['action'] == 'merged' for m in merge_log),
                n_dropped=sum(m['action'] == 'dropped' for m in merge_log), params={k: v for k, v in p.items() if k != "pixel_size_um"},
                areas_mm2=[g.area / 1e6 for g in polys],
                _hist=hinfo, _image=sm, _mask=mask)
    if expect is not None and len(polys) != expect:
        log.warning("found %d tissue samples, expected %d (threshold %.1f, %s)", len(polys), expect,
                    thr, hinfo["method"])
    return polys, diag


def _kmeans_split(region, px, n, seed=0):
    """Guaranteed n-way split of a region without any visible seam: k-means of the pixel coordinates, every
    pixel going to its nearest centre (compact, roughly equal parts, straight cuts)."""
    from scipy.cluster.vq import kmeans2

    ys, xs = np.nonzero(region)
    xy = np.column_stack([xs, ys]).astype(float)
    rng = np.random.default_rng(seed)
    sub = xy[rng.choice(len(xy), min(len(xy), 20000), replace=False)]
    cent, _ = kmeans2(sub, n, minit="++", seed=seed)
    d = ((xy[:, None, :] - cent[None, :, :]) ** 2).sum(axis=2) if len(xy) < 200000 else None
    if d is None:
        d = np.concatenate([((xy[i:i + 100000, None, :] - cent[None, :, :]) ** 2).sum(axis=2)
                            for i in range(0, len(xy), 100000)])
    lab = np.zeros(region.shape, np.int32)
    lab[ys, xs] = d.argmin(axis=1) + 1
    return lab


def _fit_pieces(lab, px, n, min_piece_um2, gap_um):
    """Merge pieces smaller than ``min_piece_um2`` and then the smallest remaining ones until n are left
    (only if there are more than n). Returns the labels."""
    lab, _ = _merge_small(lab, px, min_piece_um2, gap_um)
    while len(np.unique(lab)) - 1 > n:
        areas = np.bincount(lab.ravel()) * px ** 2
        areas[0] = np.inf
        smallest = float(areas.min())
        lab, _ = _merge_small(lab, px, smallest * 1.001, 1e9)
    return lab


@deprecated("hand-drawn sample polygons (export-final --samples-geojson)")
def split_sample(polygons, which, n, image, names=None, kind=None, channel=0, **params):
    """EXPERIMENTAL. Revise a segmentation: split one sample polygon into ``n`` samples, with the same principle as
    ``find_tissue`` applied to that part only.

    polygons: the polygons (um) from ``find_tissue`` (or read from your GeoJSON); which: its 1-based
    number or its name (``names``, default ``tissue_1 ...`` in list order); image: the Xenium dir /
    image file, a 2D array (with ``pixel_size_um=`` in params), or the diagnostics dict from
    ``find_tissue`` (reuses its smoothed image: fast). n: how many samples it should become.

    The part is segmented again with a threshold from the histogram around it, then with increasingly
    aggressive split settings (wider bridge opening, a higher seam ratio, a brighter core) until exactly
    ``n`` pieces of at least ``min_piece_frac`` (default 0.2) of the expected size result; if the unforced
    rule (the ``seam_ratio`` / ``core_frac`` given) already gives more, the smallest pieces are merged into
    their neighbours; if no setting
    separates it (no visible seam or bridge), it falls back to a k-means / watershed cut into n
    compact parts (reported as ``method='kmeans'``).
    Returns (new polygon list, sorted left to right, with the new pieces in place of the old one;
    info dict: ``method`` and the settings that worked, ``areas_mm2``, ``index`` (1-based positions of the
    new pieces) and ``names`` (all samples; the new pieces are named ``<old name>_1, _2 ...``)).
    """
    from scipy import ndimage as ndi
    from skimage.draw import polygon as draw_polygon

    _experimental()
    p = dict(DEFAULTS, threshold=None, pixel_size_um=None, valley="tissue", min_piece_frac=0.2)
    unknown = set(params) - set(p)
    if unknown:
        raise TypeError(f"unknown parameters {sorted(unknown)}")
    p.update(params)
    if n < 2:
        raise ValueError("n must be at least 2")
    names = list(names) if names else [f"tissue_{i + 1}" for i in range(len(polygons))]
    idx = (which - 1) if isinstance(which, (int, np.integer)) else names.index(which)
    if not 0 <= idx < len(polygons):
        raise ValueError(f"no sample {which!r} (there are {len(polygons)})")
    if isinstance(image, dict):
        sm, px = image["_image"], float(image["pixel_size_um"])
        glob_thr, glob_peaks = image.get("threshold"), image.get("peaks", [])
    else:
        _, px, sm = _load_smoothed(image, kind, channel, p)
        glob_thr, glob_peaks = None, []
    poly = polygons[idx]
    # window: the polygon's box plus a margin, so the local histogram still contains some background
    x0, y0, x1, y1 = poly.bounds
    m_um = 500.0
    c0, c1 = max(int((x0 - m_um) / px), 0), min(int((x1 + m_um) / px) + 1, sm.shape[1])
    r0, r1 = max(int((y0 - m_um) / px), 0), min(int((y1 + m_um) / px) + 1, sm.shape[0])
    win = sm[r0:r1, c0:c1]
    xy = np.asarray(poly.exterior.coords)
    rr, cc = draw_polygon(xy[:, 1] / px - r0 - 0.5, xy[:, 0] / px - c0 - 0.5, win.shape)
    region = np.zeros(win.shape, bool)
    region[rr, cc] = True
    area = float(poly.area)
    min_piece = p["min_piece_frac"] * area / n
    cands = []
    try:
        t_loc, h_loc = background_threshold(win, mode=p["valley"])
        cands.append(("local", t_loc, h_loc["peaks"]))
    except Exception:                                           # no usable histogram around it
        pass
    if p["threshold"] is not None:
        cands = [("manual", float(p["threshold"]), [])]
    elif glob_thr is not None:
        cands.append(("global", float(glob_thr), glob_peaks))
    closes = ndi.binary_fill_holes
    schedule = [(b, sr_, cf) for b in (p["bridge_um"], 300.0, 500.0, 800.0, 1200.0, 2000.0)
                for sr_, cf in ((p["seam_ratio"], p["core_frac"]), (0.8, 0.8), (0.95, 0.9))]
    best_more, found = None, None
    for src, thr, peaks in cands:
        mask = closes((win > thr) & region)
        if mask.sum() * px ** 2 < 0.2 * area:
            continue
        for b, sr_, cf in schedule:
            q = dict(p, bridge_um=b, seam_ratio=sr_, core_frac=cf)
            lab, _ = _label_pieces(mask, win, px, thr, peaks, q)
            lab, _ = _merge_small(lab, px, min_piece, p["merge_gap_um"])
            k = len(np.unique(lab)) - 1
            if k == n:
                found = (lab, dict(method="split", threshold_source=src, threshold=float(thr),
                                   bridge_um=b, seam_ratio=sr_, core_frac=cf))
                break
            if k > n and best_more is None and (sr_, cf) == (p["seam_ratio"], p["core_frac"]):   # only from the unforced rule
                best_more = (lab, dict(method="split+merged", threshold_source=src, threshold=float(thr),
                                       bridge_um=b, seam_ratio=sr_, core_frac=cf))
        if found:
            break
    if found is None and best_more is not None:
        lab, info = best_more
        found = (_fit_pieces(lab, px, n, min_piece, p["merge_gap_um"]), info)
    if found is None:
        found = (_kmeans_split(region, px, n), dict(method="kmeans"))
    lab, info = found
    pieces, _ = _pieces_to_polygons(lab, px, dict(p, min_sample_um2=0.0))
    import shapely.affinity
    pieces = [shapely.affinity.translate(g, c0 * px, r0 * px) for g in pieces]
    new = [g for i, g in enumerate(polygons) if i != idx] + pieces
    new_names = [n_ for i, n_ in enumerate(names) if i != idx] + \
        [f"{names[idx]}_{j + 1}" for j in range(len(pieces))]            # the pieces: <name>_1, _2 ... left to right
    order = sorted(range(len(new)), key=lambda i: new[i].centroid.x)
    new_sorted = [new[i] for i in order]
    info.update(names=[new_names[i] for i in order], n_pieces=len(pieces), areas_mm2=[g.area / 1e6 for g in pieces],
                index=[order.index(len(polygons) - 1 + j) + 1 for j in range(len(pieces))])
    return new_sorted, info


def polygons_to_geojson(polygons, path=None, px_um=1.0, names=None, prefix="tissue"):
    """GeoJSON FeatureCollection (coordinates divided by ``px_um``: 0.2125 gives Xenium pixels, the
    default input of ``register-samples``). Writes it when ``path`` is given."""
    import shapely

    feats = []
    for i, g in enumerate(polygons):
        gg = shapely.transform(g, lambda xy: xy / px_um)
        feats.append({"type": "Feature",
                      "properties": {"name": (names[i] if names else f"{prefix}_{i + 1}"),
                                     "area_mm2": round(g.area / 1e6, 4)},
                      "geometry": json.loads(shapely.to_geojson(gg))})
    gj = {"type": "FeatureCollection", "features": feats}
    if path is not None:
        Path(path).write_text(json.dumps(gj))
    return gj


@deprecated("hand-drawn sample polygons (export-final --samples-geojson)")
def plot_segmentation(polygons, image, pixel_size_um, path, title=None):
    """The (smoothed) image with the numbered polygons (numbers as ``split_sample`` and the CLI use them)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    px = pixel_size_um
    fig, ax = plt.subplots(figsize=(8, 14))
    ax.imshow(np.log1p(image), cmap="gray", extent=(0, image.shape[1] * px, image.shape[0] * px, 0))
    for i, g in enumerate(polygons, 1):
        x, y = g.exterior.xy
        ax.plot(x, y, color="C1", lw=1.2)
        ax.text(g.centroid.x, g.centroid.y, str(i), color="yellow", ha="center", va="center",
                fontsize=9, fontweight="bold")
    ax.set_title(title or f"{len(polygons)} samples")
    ax.set_xlabel("x (um)")
    ax.set_ylabel("y (um)")
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


@deprecated("hand-drawn sample polygons (export-final --samples-geojson)")
def plot_tissue(polygons, diag, path, title=None):
    """Two panels: the histogram of log intensity with the threshold, and the tissue mask with the
    numbered polygons."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    h = diag["_hist"]
    px = diag["pixel_size_um"]
    fig, ax = plt.subplots(2, 1, figsize=(14, 9), gridspec_kw=dict(height_ratios=[1, 2.2]))
    ax[0].plot(np.expm1(h["centres"]), h["smooth"] ** 2, color="k")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].axvline(diag["threshold"], color="r", label=f"threshold {diag['threshold']:.1f} "
                  f"({diag['threshold_method']})")
    for pk in diag["peaks"]:
        ax[0].axvline(pk, color="C0", ls=":", lw=1)
    ax[0].set_xlabel("smoothed DAPI intensity")
    ax[0].set_ylabel("pixels")
    ax[0].legend()
    img = np.log1p(diag["_image"])
    ax[1].imshow(img, cmap="gray", extent=(0, img.shape[1] * px, img.shape[0] * px, 0))
    for i, g in enumerate(polygons, 1):
        x, y = g.exterior.xy
        ax[1].plot(x, y, color="C1", lw=1.2)
        ax[1].text(g.centroid.x, g.centroid.y, str(i), color="yellow", ha="center", va="center",
                   fontsize=9, fontweight="bold")
    ax[1].set_title(title or f"{len(polygons)} samples")
    ax[1].set_xlabel("x (um)")
    ax[1].set_ylabel("y (um)")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
