"""Tissue pieces of a Xenium slide as polygons, from one morphology TIFF: ``segment_tissues("morphology.ome.tif")``.

Input: a Xenium morphology TIFF / OME-TIFF (only that file is opened: companion files named in its OME-XML are not).
Output: only ``tissues.geojson``, in full-resolution morphology pixels, for manual review in Xenium Explorer.

1. Detect: a ~3.4 um/px level (z maximum projection) is smoothed and thresholded just above the background, like sopa's
   ``staining`` tissue mode but with a background-relative threshold (Otsu loses dim dermis next to bright epidermis).
2. Separate: connected regions are over-split at dark lines and necks, and every contact (and gap below 20 um) is checked
   at ~0.85 um/px. A dark seam, or a bridge that is short relative to the pieces, separates them; otherwise they stay
   together. Doubtful contacts are flagged (review).
3. Margin: all labels grow together (Euclidean distance transform), so pieces can share an edge but never overlap.
4. Export: shared pixel edges -> polygons -> checks on the serialised geometry.

``edit_tissues`` corrects the result after the review: cut a polygon that holds n tissues, merge polygons by number.
"""
from __future__ import annotations

import json
import logging
import os
import re
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .loaders import _level_factor, _tiff_pixel_size_um
from .parallel import resolve_workers

log = logging.getLogger("slidereg")

NOMINAL_PX_UM = 0.2125      # only sets the detection scales when the TIFF has no pixel size
WORK_UM = 4.0               # working pixel: the coarsest level at or below this
FINE_UM = 1.0               # pixel for checking contacts
SMOOTH_UM = 7.0             # Gaussian sigma of the working image
CORE_UM = 25.0              # necks narrower than twice this are checked as possible contacts
GAP_UM = 20.0               # gaps up to this are rechecked at high resolution
SEAM_DEPTH = 0.4            # a seam pixel is below this fraction of the tissue level on its dimmer side
SEAM_CLEAR = 0.95           # fraction of the contact that must be seam to separate two pieces
# Contact rule, calibrated on the 78 hand-marked pieces of one skin slide (DAPI): what bridges two pieces is <= 0.23 of
# the width (sqrt of the area) of the smaller one, necks within a piece are >= 0.32.
SPLIT_BRIDGE = 0.27         # split when the bridge is shorter than this x the width of the smaller side
DOUBT_BRIDGE = (0.2, 0.5)   # bridges in this range are flagged for review, split or not
DOUBT_GAP = 1 / 3           # so is a contact that stays joined with this much open gap
NECK_RATIO = 0.85           # a neck narrower than this fraction of the tissue on both sides is a possible contact
FRAGMENT_UM2 = 20_000.0     # smallest detected fragment; below min_area_um2 it joins a piece within GAP_UM or is dropped
CLEFT_UM = (300.0, 1000.0)  # a piece with a cleft up to this wide and at least this long is flagged as well


# ------------------------------------------------------------------------------------------------ reading
class _Stack:
    """Pages of one TIFF, grouped by channel (z planes of a channel are projected), at every pyramid level."""

    def __init__(self, path, workers):
        import tifffile
        import zarr

        self.workers = workers
        self.tf = tifffile.TiffFile(path, is_ome=False)      # is_ome=False: never follow the OME-XML to other files
        s = self.tf.series[0]
        if s.axes[-2:] != "YX":
            raise ValueError(f"{path}: expected a grey-scale morphology image, got axes {s.axes!r} (shape {s.shape})")
        shapes = [tuple(lv.shape[-2:]) for lv in s.levels]
        self.shape0 = shapes[0]
        self.factors = [_level_factor(shapes[0], sh, path, i) for i, sh in enumerate(shapes)]
        self.levels = [zarr.open(s.aszarr(level=i), mode="r") for i in range(len(shapes))]
        self.lead = s.shape[:-2]
        n = int(np.prod(self.lead, dtype=int))
        page = self.tf.pages[0]
        xml = page.description if "<OME" in (page.description or "")[:2000] else ""
        self.px_um = _ome_pixel_size_um(xml) or _tiff_pixel_size_um(page)
        self.channels = _channel_groups(xml, s.axes[:-2], self.lead, n)

    def level_for(self, px0, target):
        """(level, block-mean factor) giving a pixel at or below ``target`` um."""
        i = max(j for j, f in enumerate(self.factors) if j == 0 or f * px0 <= target)
        return i, max(1, int(target / (self.factors[i] * px0)))

    def read(self, group, level, k=1, box=None):
        """z maximum projection of one channel (float32), block-averaged by k; ``box`` = r0, r1, c0, c1 in output px."""
        z = self.levels[level]
        H, W = z.shape[-2:]
        h, w = -(-H // k), -(-W // k)
        r0, r1, c0, c1 = box or (0, h, 0, w)
        out = np.zeros((r1 - r0, c1 - c0), np.float32)
        step = max(1, 1024 // k)

        def strip(r):
            a = None
            rows, cols = slice(r * k, min(min(r + step, r1) * k, H)), slice(c0 * k, min(c1 * k, W))
            for p in group:
                idx = np.unravel_index(p, self.lead) if self.lead else ()
                b = np.asarray(z[(*map(int, idx), rows, cols)])
                a = b if a is None else np.maximum(a, b)
            if k > 1:
                a = np.pad(a, [(0, -n % k) for n in a.shape], mode="edge").astype(np.float32)
                a = a.reshape(a.shape[0] // k, k, a.shape[1] // k, k).mean((1, 3))
            out[r - r0:r - r0 + a.shape[0]] = a

        with ThreadPoolExecutor(self.workers) as ex:
            list(ex.map(strip, range(r0, r1, step)))
        return out


def _ome_pixel_size_um(xml):
    m = re.search(r'PhysicalSizeX="([^"]+)"', xml)
    if not m:
        return None
    unit = re.search(r'PhysicalSizeXUnit="([^"]+)"', xml)
    scale = {"nm": 1e-3, "mm": 1e3, "cm": 1e4}.get(unit.group(1) if unit else "um", 1.0)
    return float(m.group(1)) * scale or None


def _channel_groups(xml, axes, lead, n):
    """Lists of page numbers, one per channel. Pages that are not channels (z) belong to one group."""
    idx = np.arange(n)
    if "C" in axes:
        return [list(idx[np.unravel_index(idx, lead)[axes.index("C")] == c]) for c in range(lead[axes.index("C")])]
    size = {d: int(v) for d, v in re.findall(r'\bSize([CZ])="(\d+)"', xml)}
    nc, nz = size.get("C", 1), size.get("Z", 1)
    if nc > 1 and n == nc * nz:
        order = re.search(r'DimensionOrder="(\w+)"', xml)
        z_first = order is None or order.group(1).index("Z") < order.group(1).index("C")
        return [list(idx[(idx // nz if z_first else idx % nc) == c]) for c in range(nc)]
    return [list(idx)]


# ---------------------------------------------------------------------------------------------- detection
def _background_threshold(g, raw):
    """(background level, tissue threshold) of a smoothed channel. Pixels that are exactly 0 (outside the scanned
    fields of view) are ignored. The threshold is the histogram valley above the background mode, but not further
    above it than the background's own spread requires (bright stains have a dim-tissue shoulder below the valley),
    nor below 5% of the tissue level (blur next to bright tissue)."""
    from skimage.filters import threshold_otsu

    v = np.log2(g[raw > 0][::max(1, int((raw > 0).sum() // 4_000_000))] + 1)
    if v.size == 0:
        raise ValueError("the image is empty")
    otsu = threshold_otsu(v) if v.max() > v.min() else v.max()
    lo, hi = v[v <= otsu], v[v > otsu]
    if hi.size == 0 or np.median(hi) - np.median(lo) < 1:                 # < 2x contrast: one class only
        if (raw == 0).mean() < 0.01:
            raise ValueError("no contrast between tissue and background; set threshold=")
        return 0.0, float(2 ** np.quantile(v, 0.01) / 2)                  # everything non-zero is tissue
    h, e = np.histogram(v, 256, range=(0, 16))
    h = ndi.gaussian_filter1d(h.astype(float), 3)
    c = (e[:-1] + e[1:]) / 2
    i = int(np.argmax(np.where(c <= otsu, h, -1)))                        # background mode
    j = max(int(np.argmax(np.where(c > otsu, h, -1))), i + 1)             # tissue mode
    valley = c[i + int(np.argmin(h[i:j + 1]))]
    knee = c[i + int(np.argmax(np.r_[h[i:j + 1], 0] <= h[i] / 4))] if h[i:j + 1].min() <= h[i] / 4 else valley
    t = min(valley, max(c[i] + np.log2(3), knee + np.log2(1.5), np.median(hi) + np.log2(0.05)))
    return float(2 ** c[i] - 1), float(2 ** t - 1)


def _detect(st, px0, threshold):
    """Working image in units of the tissue threshold (maximum over channels), its background level, pixel size."""
    level, k = st.level_for(px0, WORK_UM)
    f = st.factors[level] * k
    img, bg, thr = None, 0.0, []
    for grp in st.channels:
        raw = st.read(grp, level, k)
        g = ndi.gaussian_filter(raw, SMOOTH_UM / (f * px0))
        try:
            b, t = (0.0, float(threshold)) if threshold else _background_threshold(g, raw)
        except ValueError:
            if len(st.channels) == 1:
                raise
            thr.append(None)                                              # an empty channel does not count
            continue
        thr.append(t)
        img, bg = (g / t if img is None else np.maximum(img, g / t)), max(bg, b / t)
    if img is None:
        raise ValueError("no channel has contrast between tissue and background; set threshold=")
    log.info("tissues: level %d x%d (%.2f um/px), threshold %s", level, k, f * px0,
             ", ".join("-" if t is None else f"{t:.0f}" for t in thr))
    return img, bg, thr, f


def _drop_small(lab, n_min):
    n = np.bincount(lab.ravel())
    keep = n >= n_min
    keep[0] = False
    new = np.where(keep, np.cumsum(keep), 0).astype(np.int32)
    return new[lab]


def _fill_holes(lab, n_max):
    """Give background regions up to n_max px that are enclosed by exactly one label to that label."""
    holes, n = ndi.label(lab == 0)
    if n == 0:
        return lab
    size = np.bincount(holes.ravel())
    edge = np.unique(np.concatenate([holes[0], holes[-1], holes[:, 0], holes[:, -1]]))
    lo, hi = np.full(n + 1, np.iinfo(np.int32).max, np.int32), np.zeros(n + 1, np.int32)
    for a, b in ((np.s_[1:], np.s_[:-1]), (np.s_[:-1], np.s_[1:]),
                 (np.s_[:, 1:], np.s_[:, :-1]), (np.s_[:, :-1], np.s_[:, 1:])):
        m = (holes[a] > 0) & (lab[b] > 0)
        np.minimum.at(lo, holes[a][m], lab[b][m])
        np.maximum.at(hi, holes[a][m], lab[b][m])
    ok = (lo == hi) & (size <= n_max)
    ok[edge] = False
    ok[0] = False
    return np.where(ok[holes], hi[holes], lab).astype(np.int32)


def _coarse(mask, px, um=15.0):
    """Mask on a grid of about ``um`` (any pixel set), and the block size."""
    s = max(1, int(round(um / px)))
    H, W = mask.shape
    m = np.pad(mask, [(0, -H % s), (0, -W % s)])
    return m.reshape(m.shape[0] // s, s, m.shape[1] // s, s).mean((1, 3)) >= 0.5, s


def _necks(mask, px):
    """Regions of the mask between necks: basins of the distance to the background, merged unless the neck is
    narrower than NECK_RATIO x the thickness on both sides."""
    from skimage.segmentation import watershed

    m, s = _coarse(mask, px)
    d = ndi.gaussian_filter(ndi.distance_transform_edt(np.pad(m, 1, mode="edge"))[1:-1, 1:-1], 1) * m
    top, n = ndi.label((d == ndi.maximum_filter(d, 5)) & (d * s * px > 75))
    if n == 0:
        return np.ones(mask.shape, np.int32)
    ws = watershed(-d, top, mask=m)
    peak = np.r_[0, ndi.maximum(d, ws, np.arange(1, n + 1))]
    saddle = {}
    for a, b in ((np.s_[1:], np.s_[:-1]), (np.s_[:, 1:], np.s_[:, :-1])):
        t = (ws[a] != ws[b]) & (ws[a] > 0) & (ws[b] > 0)
        for i, j, h in zip(ws[a][t], ws[b][t], np.minimum(d[a], d[b])[t]):
            k = (min(i, j), max(i, j))
            saddle[k] = max(saddle.get(k, 0), h)
    root = np.arange(n + 1)
    for (i, j), h in sorted(saddle.items(), key=lambda x: -x[1]):         # highest saddle first
        while root[i] != i:
            i = root[i]
        while root[j] != j:
            j = root[j]
        if i != j and h >= NECK_RATIO * min(peak[i], peak[j]):
            i, j = (i, j) if peak[i] >= peak[j] else (j, i)
            root[j] = i
    for i in range(n + 1):
        while root[i] != root[root[i]]:
            root[i] = root[root[i]]
    # pixels outside the basins (mask edge) take the nearest region
    ir, ic = ndi.distance_transform_edt(ws == 0, return_distances=False, return_indices=True)
    ws = root[ws[ir, ic]]
    return np.repeat(np.repeat(ws, s, 0), s, 1)[:mask.shape[0], :mask.shape[1]].astype(np.int32)


def _clefts(lab, px):
    """Labels with a long narrow cleft of background running into them: possibly two pieces that touch at one end."""
    wide, long = CLEFT_UM
    out = set()
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        if sl is None:
            continue
        m, s = _coarse(lab[sl] == i, px)
        q = s * px
        k = int(np.ceil(wide / 2 / q)) + 1
        far = ndi.distance_transform_edt(~np.pad(m, 2 * k)) * q <= wide / 2
        closed = (ndi.distance_transform_edt(far) * q > wide / 2)[2 * k:-2 * k, 2 * k:-2 * k]
        gaps, n = ndi.label(ndi.binary_opening(closed & ~m, iterations=1))
        if any(np.hypot(*[a.stop - a.start for a in g]) * q >= long for g in ndi.find_objects(gaps)):
            out.add(i)
    return out


def _over_split(img, px, min_area_um2, max_hole_um2, workers):
    """Label the tissue mask, split at dark lines and at necks: every piece is one or more labels."""
    from skimage.segmentation import watershed

    n_min = max(1, int(min_area_um2 / px ** 2))
    mask, _ = ndi.label(img > 1)
    mask = _drop_small(mask, n_min) > 0
    if not mask.any():
        return np.zeros(img.shape, np.int32)
    # tissue level around each pixel (geometric mean, so single nuclei do not set it; sigma 150 um, on a coarse grid)
    s = max(1, int(round(30 / px)))
    H, W = img.shape
    pad = [(0, -H % s), (0, -W % s)]
    block = lambda a: np.pad(a, pad).reshape((H + s - 1) // s, s, (W + s - 1) // s, s).mean((1, 3))    # noqa: E731
    num = ndi.gaussian_filter(block(np.where(mask, np.log(np.maximum(img, 1)), 0)), 150 / (s * px))
    den = ndi.gaussian_filter(block(mask.astype(np.float32)), 150 / (s * px))
    around = np.repeat(np.repeat(np.exp(num / np.maximum(den, 1e-6)), s, 0), s, 1)[:H, :W]
    solid = _fill_holes(mask.astype(np.int32), max_hole_um2 / px ** 2) > 0
    necks = _necks(solid, px)
    bright = _fill_holes((mask & (img > np.maximum(1, SEAM_DEPTH * around))).astype(np.int32),
                         int(5000 / px ** 2)) > 0
    # the image edge is not a tissue edge: pad so that the distance ignores it
    dist = ndi.distance_transform_edt(np.pad(bright, 1, mode="edge"))[1:-1, 1:-1] * px
    cores = ndi.label(dist > CORE_UM)[0]
    cores = np.where(cores > 0, cores.astype(np.int64) * (int(necks.max()) + 1) + necks, 0)
    cores = np.unique(cores, return_inverse=True)[1].reshape(cores.shape)
    if cores.any() and (cores > 0).all():
        cores += 1
    cores = _drop_small(cores, max(1, n_min // 4))
    comp, n = ndi.label(mask)
    lab, first = np.zeros_like(comp), 0
    jobs = []
    for i, sl in enumerate(ndi.find_objects(comp), 1):
        own = np.unique(cores[sl][comp[sl] == i])
        n_own = max(1, int((own > 0).sum()))                              # thin pieces have no core: one label
        jobs.append((i, sl, n_own, first))
        first += n_own

    def grow(job):
        i, sl, n_own, first = job
        m = comp[sl] == i
        if n_own == 1:
            lab[sl][m] = first + 1
            return
        c = np.where(m, cores[sl], 0)
        c = np.searchsorted(np.r_[0, np.unique(c[c > 0])], c)
        ws = watershed(-np.minimum(img[sl], around[sl]), c, mask=m)
        lab[sl][m] = ws[m] + first

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(grow, jobs))
    return _fill_holes(lab, max_hole_um2 / px ** 2)


# ----------------------------------------------------------------------------------------------- contacts
def _neighbours(lab, px):
    """{(a, b): (r0, r1, c0, c1)} of labels that touch or are up to GAP_UM apart, with the box of the contact."""
    d, (ir, ic) = ndi.distance_transform_edt(lab == 0, return_indices=True)
    grown = np.where(d * px <= GAP_UM / 2 + px, lab[ir, ic], 0)
    found = []
    for a, b in ((np.s_[1:], np.s_[:-1]), (np.s_[:, 1:], np.s_[:, :-1])):
        p, q = grown[a], grown[b]
        r, c = np.nonzero((p != q) & (p > 0) & (q > 0))
        found.append(np.c_[np.minimum(p[r, c], q[r, c]), np.maximum(p[r, c], q[r, c]), r, c])
    e = np.concatenate(found)
    if len(e) == 0:
        return grown, {}
    e = e[np.lexsort((e[:, 1], e[:, 0]))]
    cut = np.flatnonzero(np.any(np.diff(e[:, :2], axis=0) != 0, axis=1)) + 1
    return grown, {(int(g[0, 0]), int(g[0, 1])): (int(g[:, 2].min()), int(g[:, 2].max()) + 2,
                                                  int(g[:, 3].min()), int(g[:, 3].max()) + 2) for g in np.split(e, cut)}


def _check_contact(st, px0, thr, bg, grown, f, pair, box):
    """(fraction of the contact that is a dark seam, fraction that is open gap, length in um that is not gap),
    measured at high resolution.

    Both sides are flooded from the tissue towards the darkest line between them; that line is compared with the
    tissue level next to it on the dimmer side."""
    from skimage.segmentation import watershed

    level, k = st.level_for(px0, FINE_UM)
    ff = st.factors[level] * k
    px, m = ff * px0, int(np.ceil(80 / (f * px0)))
    H, W = grown.shape
    r0, r1, c0, c1 = max(box[0] - m, 0), min(box[1] + m, H), max(box[2] - m, 0), min(box[3] + m, W)
    q = f / ff
    fh, fw = (-(-n // k) for n in st.levels[level].shape[-2:])
    R0, R1, C0, C1 = int(r0 * q), min(int(r1 * q), fh), int(c0 * q), min(int(c1 * q), fw)
    img = np.max([ndi.gaussian_filter(st.read(g, level, k, (R0, R1, C0, C1)), 4.0 / px) / t
                  for g, t in zip(st.channels, thr) if t], axis=0)
    rr = np.minimum((np.arange(R0, R1) / q).astype(int), H - 1)
    cc = np.minimum((np.arange(C0, C1) / q).astype(int), W - 1)
    lab = grown[np.ix_(rr, cc)]
    side = [lab == p for p in pair]
    far = [ndi.distance_transform_edt(~o) * px > 12 for o in side[::-1]]
    marks = (side[0] & far[0]) * 1 + (side[1] & far[1]) * 2
    ws = watershed(-img, marks, mask=side[0] | side[1])
    line = np.zeros(ws.shape, bool)
    line[1:] |= (ws[1:] != ws[:-1]) & (ws[1:] > 0) & (ws[:-1] > 0)
    line[:, 1:] |= (ws[:, 1:] != ws[:, :-1]) & (ws[:, 1:] > 0) & (ws[:, :-1] > 0)
    if not line.any():
        return 1.0, 1.0, 0.0
    tissue = []
    for i in (1, 2):
        w = ((ws == i) & (img > 1)).astype(np.float32)
        logs = ndi.gaussian_filter(np.log(np.maximum(img, 1)) * w, 25 / px)
        tissue.append(np.exp(logs / np.maximum(ndi.gaussian_filter(w, 25 / px), 1e-3)))
    ref = np.minimum(*tissue)[line]
    val = img[line]
    if (lab == 0).mean() > 0.02:
        bg = max(bg, float(np.median(img[lab == 0])))                     # the background differs between image tiles
    dark = val - bg < SEAM_DEPTH * np.maximum(ref - bg, 0)
    gap = dark & (val < 1)                                                # dim tissue also dips below the threshold
    return float(dark.mean()), float(gap.mean()), float(np.sum(~gap) * px)


def _join(lab, contacts, px, min_area_um2):
    """Merge labels whose contact is not a boundary, strongest contact first, so that the parts of an over-split piece
    are back together before its contacts with other pieces are judged. Returns (labels, set of labels to review)."""
    area = dict(enumerate(np.bincount(lab.ravel()) * px ** 2))
    root = np.arange(len(area))
    # per pair of pieces, in um: whole contact, open gap, bridge (neither gap nor dark seam)
    links = {}
    for (a, b), (seam, gap, length) in contacts.items():
        total = length / (1 - gap) if gap < 1 else 1.0
        links[a, b] = np.array([total, gap * total, (1 - seam) * total])
    doubt = set()

    def merge(a, b):                                                      # b into a
        root[root == b] = a
        area[a] += area.pop(b)
        if b in doubt:
            doubt.remove(b)
            doubt.add(a)
        for k in [k for k in links if b in k]:
            v = links.pop(k)
            o = k[0] if k[1] == b else k[1]
            if o != a:
                n = (min(a, o), max(a, o))
                links[n] = links.get(n, 0) + v

    def ratio(k):
        return links[k][2] / np.sqrt(min(area[k[0]], area[k[1]]))

    def joined(k):
        return links[k][2] > (1 - SEAM_CLEAR) * links[k][0] and ratio(k) >= SPLIT_BRIDGE

    while True:
        todo = [k for k in links if joined(k)]
        if not todo:
            break
        k = max(todo, key=ratio)
        if min(area[k[0]], area[k[1]]) >= min_area_um2 and (ratio(k) < DOUBT_BRIDGE[1]
                                                            or links[k][1] >= DOUBT_GAP * links[k][0]):
            doubt.add(k[0])
        log.debug("join %s: bridge/width %.2f, gap %.2f", k, ratio(k), links[k][1] / links[k][0])
        merge(*k)
    # fragments: to the neighbour with the longest contact, else dropped
    for i in sorted((i for i in area if i and area[i] < min_area_um2), key=lambda i: area[i]):
        near = [k for k in links if i in k]
        if area[i] < min_area_um2 and near:
            a, b = max(near, key=lambda k: links[k][0])
            merge(b if a == i else a, i)
    small = [i for i in area if i and 0 < area[i] < min_area_um2]
    if small:
        log.info("tissues: %d detached fragments below %.2f mm2 ignored", len(small), min_area_um2 / 1e6)
    for k in links:
        log.debug("boundary %s: bridge/width %.2f, gap %.2f", k, ratio(k), links[k][1] / links[k][0])
        if ratio(k) >= DOUBT_BRIDGE[0]:
            doubt.update(k)
    root[np.isin(root, small)] = 0                                        # with the fragments already joined to them
    return root[lab].astype(np.int32), doubt - set(small)


def _number(lab, review):
    """Renumber 1..n by the top, then the left, of each piece."""
    ids = [i for i in np.unique(lab) if i]
    boxes = ndi.find_objects(lab)
    ids.sort(key=lambda i: (boxes[i - 1][0].start, boxes[i - 1][1].start))
    new = np.zeros(int(lab.max()) + 1, np.int32)
    new[ids] = np.arange(1, len(ids) + 1)
    return new[lab], {int(new[i]) for i in review if new[i]}


# ------------------------------------------------------------------------------------------------- margin
def _expand(lab, r_px, n_hole):
    """Grow all labels together by r_px (nearest label wins; the distance transform resolves ties deterministically)."""
    d, (ir, ic) = ndi.distance_transform_edt(lab == 0, return_indices=True)
    out = np.where(d <= r_px, lab[ir, ic], 0).astype(np.int32)
    # margin pixels cut off from their own piece by a neighbour's margin
    for i, sl in enumerate(ndi.find_objects(out), 1):
        if sl is None:
            continue
        comp, n = ndi.label(out[sl] == i)
        if n > 1:
            keep = np.zeros(n + 1, bool)
            keep[np.unique(comp[lab[sl] == i])] = True
            out[sl][(comp > 0) & ~keep[comp]] = 0
    return _fill_holes(out, n_hole)


# ------------------------------------------------------------------------------------------------- export
def _trace(lab):
    """[(label, polygon)] along the pixel edges, one polygon per 4-connected region."""
    from rasterio import features
    from shapely.geometry import shape

    return [(int(v), shape(g)) for g, v in features.shapes(lab.astype(np.int32), mask=lab > 0, connectivity=4)]


def _partition(lab):
    """Cut labels that surround something (a neighbour or a large gap) until no region has a hole.
    Returns (part image, piece number of every part)."""
    part, piece = lab.copy(), list(range(int(lab.max()) + 1))
    todo = [i for i, g in _trace(lab) if len(g.interiors)]
    while todo:
        i = todo.pop()
        rows, cols = np.nonzero(part == i)
        r0, c0 = rows.min(), cols.min()
        win = part[r0:rows.max() + 1, c0:cols.max() + 1]
        rings = [r for v, g in _trace(np.where(win == i, 1, 0)) for r in g.interiors]
        if not rings:
            continue
        x0, _, x1, _ = max(rings, key=lambda r: (r.bounds[2] - r.bounds[0]) * (r.bounds[3] - r.bounds[1])).bounds
        cut = int(x0 + x1) // 2 if x1 - x0 > 1 else int(x1)
        right = win == i
        right[:, :cut] = False
        piece.append(piece[i])
        win[right] = len(piece) - 1
        todo += [i, len(piece) - 1]
    return part, piece


def _outlines(part):
    """Simple polygons of all parts with common vertices along shared edges: [(part, polygon)]."""
    import shapely

    traced = _trace(part)
    lines = shapely.union_all([g.boundary for _, g in traced])            # nodes the shared edges
    polys = [g for g in shapely.get_parts(shapely.polygonize([lines])) if g.area > 0]
    at = np.array([shapely.point_on_surface(g).coords[0] for g in polys])
    owner = part[at[:, 1].astype(int), at[:, 0].astype(int)]
    return [(int(o), g) for o, g in zip(owner, polys) if o]


def _to_full_res(geoms, f, shape, shape0):
    """Working pixel edges -> full-resolution pixels. The last edge maps to the image border (levels are rounded)."""
    import shapely

    def fn(xy):
        out = xy * f
        for j, (n, n0) in enumerate(((shape[1], shape0[1]), (shape[0], shape0[0]))):
            out[:, j] = np.where(xy[:, j] >= n, n0, np.minimum(out[:, j], n0))
        return out

    return [shapely.transform(g, fn) for g in geoms]


def _features(owners, geoms, piece, review):
    """GeoJSON features, sorted by piece; a piece in several parts gives several features with the same number."""
    out = []
    count = np.bincount([piece[o] for o in owners])
    seen = dict.fromkeys(range(len(count)), 0)
    order = sorted(range(len(geoms)), key=lambda i: (piece[owners[i]], geoms[i].bounds[1], geoms[i].bounds[0]))
    num = lambda v: int(v) if float(v).is_integer() else float(v)                                      # noqa: E731
    for i in order:
        n = piece[owners[i]]
        seen[n] += 1
        name = f"{n:03d}"
        out.append({
            "type": "Feature",
            "id": str(uuid.uuid5(uuid.NAMESPACE_OID, f"slidereg-tissue-{name}-{seen[n]}")),
            "geometry": {"type": "Polygon", "coordinates": [[[num(x), num(y)] for x, y in geoms[i].exterior.coords]]},
            "properties": {"objectType": "annotation", "name": name, "classification": {"name": name},
                           "review": n in review}})
    return out


def _problems(text, shape0, tissue, names):
    """Checks of the serialised GeoJSON against the image shape, the geometry that must be covered and the expected
    piece names; returns a list of violations (empty = valid)."""
    import shapely
    from shapely.geometry import shape

    feats = json.loads(text)["features"]
    geoms = np.array([shape(x["geometry"]) for x in feats], dtype=object)
    bad = []
    if len({x["id"] for x in feats}) != len(feats):
        bad.append("feature ids are not unique")
    if any(g.geom_type != "Polygon" or len(g.interiors) or not g.is_valid or not g.exterior.is_simple or g.area <= 0
           for g in geoms):
        return bad + ["a feature is not a simple polygon with positive area"]
    b = shapely.total_bounds(geoms)
    if b[0] < 0 or b[1] < 0 or b[2] > shape0[1] or b[3] > shape0[0]:
        bad.append("a polygon leaves the image")
    i, j = shapely.STRtree(geoms).query(geoms, predicate="intersects")
    i, j = i[i < j], j[i < j]
    over = float(shapely.area(shapely.intersection(geoms[i], geoms[j])).sum())      # also non-zero for containment
    if over > 0:
        bad.append(f"polygons overlap by {over} px2")
    t, g = shapely.STRtree(geoms).query(tissue, predicate="intersects")
    missed = float(sum(shapely.area(shapely.difference(tissue[k], shapely.union_all(geoms[g[t == k]])))
                       for k in range(len(tissue))))
    if missed > 1e-6 * sum(t.area for t in tissue):
        bad.append(f"{missed:.0f} px2 of the detected tissue is not covered")
    if {x["properties"]["classification"]["name"] for x in feats} != set(names):
        bad.append("a piece has no polygon")
    return bad


def _write(out, text):
    tmp = out.with_name(out.name + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, out)


def segment_tissues(tiff, out="tissues.geojson", margin_um=20.0, min_area_um2=250_000.0, max_hole_um2=250_000.0,
                    threshold=None, workers=None):
    """Outline every tissue piece of a Xenium morphology TIFF and write ``out`` (GeoJSON), for manual review.

    ``tiff``: one morphology TIFF / OME-TIFF (z-stacks are maximum-projected; several channels in the file are all
    used). ``margin_um``: margin around the tissue (two working pixels if the TIFF has no pixel size).
    ``min_area_um2``: a smaller fragment is part of the piece within 20 um of it, or ignored if there is none. ``max_hole_um2``: larger holes stay open. ``threshold``: tissue
    threshold in image counts (default: from the background of each channel).

    Pieces are numbered 001, 002, ... from top to bottom, then left to right (``classification.name``). ``review`` is
    true where a contact is doubtful: mostly two possible pieces kept as one. Returns the FeatureCollection.
    """
    import shapely

    out = Path(out)
    workers = resolve_workers(workers)
    st = _Stack(tiff, workers)
    try:
        px0 = st.px_um or NOMINAL_PX_UM
        if st.px_um is None:
            log.warning("%s has no pixel size: margin of 2 working pixels, detection scales assume %.4f um/px", tiff, px0)
        img, bg, thr, f = _detect(st, px0, threshold)
        px = f * px0
        log.debug("detected")
        lab = _over_split(img, px, min(FRAGMENT_UM2, min_area_um2), max_hole_um2, workers)
        if not lab.any():
            raise ValueError(f"{tiff}: no tissue found")
        log.debug("split")
        grown, pairs = _neighbours(lab, px)
        with ThreadPoolExecutor(workers) as ex:
            res = ex.map(lambda p: _check_contact(st, px0, thr, bg, grown, f, *p), pairs.items())
            contacts = dict(zip(pairs, res))
    finally:
        st.tf.close()
    for p, c in contacts.items():
        log.debug("contact %s: seam %.2f, gap %.2f, length %.0f um, box %s", p, *c, pairs[p])
    lab, review = _join(lab, contacts, px, min_area_um2)
    if not lab.any():
        raise ValueError(f"{tiff}: no tissue piece of at least {min_area_um2 / 1e6:g} mm2")
    n_hole = max_hole_um2 / px ** 2
    lab = _fill_holes(lab, n_hole)
    lab, review = _number(lab, review | _clefts(lab, px))
    grown = _expand(lab, margin_um / px if st.px_um else 2.0, n_hole)

    tissue = {}
    for i, g in _trace(lab):
        tissue.setdefault(i, []).append(g)
    tissue = [shapely.union_all(_to_full_res(tissue[i], f, lab.shape, st.shape0)) for i in sorted(tissue)]
    part, piece = _partition(grown)
    owners, geoms = zip(*_outlines(part))
    versions = [("simplified", shapely.coverage_simplify(np.array(geoms, dtype=object), 1.0)), ("pixel-edge", geoms)]
    for kind, gs in versions:                                             # shared edges stay shared in both
        feats = _features(owners, _to_full_res(gs, f, lab.shape, st.shape0), piece, review)
        fc = {"type": "FeatureCollection", "features": feats}
        text = json.dumps(fc)
        bad = _problems(text, st.shape0, tissue, [f"{n:03d}" for n in range(1, len(tissue) + 1)])
        if not bad:
            break
        log.info("tissues: %s outlines rejected (%s)", kind, "; ".join(bad))
    else:
        raise RuntimeError(f"{tiff}: polygons failed the checks ({'; '.join(bad)}); nothing written")
    _write(out, text)
    log.info("tissues: %d pieces (%d to review), %d %s polygons -> %s", len(tissue), len(review), len(feats), kind, out)
    return fc


# ------------------------------------------------------------------------------------------------ editing
NOTCH_UM = 60.0             # length of the open way into a notch of the outline, at least
RIM_UM = 25.0               # a cut does not run along the empty margin of the outline


def _notches(poly, step, um):
    """Vertex numbers of the notches of the outline, and the length (px) of the open way into each, longest first.

    A notch is the inner end of a cleft or bay: a local maximum along the outline of the shortest way from outside the
    convex hull through the background."""
    from skimage.graph import MCP_Geometric

    x0, y0, x1, y1 = poly.bounds
    corner = np.array([x0, y0]) - 3 * step
    shape = (int((y1 - y0) / step) + 7, int((x1 - x0) / step) + 7)
    body, hull = _raster(poly, corner, step, shape), _raster(poly.convex_hull, corner, step, shape)
    way, _ = MCP_Geometric(np.where(ndi.binary_erosion(body), np.inf, 1.0)).find_costs(
        list(zip(*np.nonzero(~hull & ndi.binary_dilation(hull)))))
    way = ndi.minimum_filter(way, 3) * step                               # a vertex may lie on a body pixel
    xy = np.asarray(poly.exterior.coords)[:-1]
    c, r = ((xy - corner) / step).astype(int).T
    depth = way[r, c]
    depth[~np.isfinite(depth)] = 0
    ring = np.r_[0, np.cumsum(np.hypot(*np.diff(np.asarray(poly.exterior.coords), axis=0).T))]
    out = []
    for i in np.argsort(-depth, kind="stable"):
        if depth[i] * um < NOTCH_UM or len(out) == 30:
            break
        arc = abs(ring[:-1] - ring[i])
        near = np.minimum(arc, ring[-1] - arc) * um < 150                 # along the outline: the two notches of a
        if depth[i] >= depth[near].max() and not near[out].any():         # narrow contact are close in space
            out.append(int(i))
    return out, [float(depth[i]) for i in out]


def _raster(poly, origin, step, shape):
    """Pixels of a grid (corner ``origin``, pixel ``step``, both in full-resolution px) whose centre is in ``poly``."""
    from rasterio.features import rasterize
    from rasterio.transform import Affine

    return rasterize([(poly, 1)], out_shape=shape, transform=Affine(step, 0, origin[0], 0, step, origin[1])) > 0


def _cut_cost(poly, img, origin, step, um):
    """Cost of a cut through each pixel: low where the stain is dark, infinite outside the polygon."""
    m = _raster(poly, origin, step, img.shape[1:])
    inner = ndi.binary_erosion(m)
    if inner.any():
        m = inner                                                         # keeps the line off the outline
    c = np.mean([np.clip(a / max(np.median(a[m]), 1e-6), 0.3, 1.5) for a in img], axis=0)
    rim = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1] * step * um < RIM_UM
    return np.where(m, np.where(rim, np.maximum(c, 1), c), np.inf)


def _starts(poly, cost, points, origin, step):
    """Pixel in which a cut from each outline point starts: the nearest one that is reached without leaving ``poly``
    (the very nearest can lie across a narrow cleft). None if there is none close by."""
    import shapely

    ok = np.argwhere(np.isfinite(cost))
    if len(ok) == 0:
        return [None] * len(points)
    at = (ok[:, ::-1] + 0.5) * step + origin
    out = []
    for p in points:
        near = np.argsort(((at - p) ** 2).sum(1))[:40]
        way = shapely.linestrings(np.stack([np.broadcast_to(p, (len(near), 2)), at[near]], 1))
        # inside, and on the outline only at p
        seen = shapely.covers(poly, way) & (shapely.get_type_id(shapely.intersection(way, poly.exterior)) == 0)
        out.append(tuple(ok[near[np.argmax(seen)]]) if seen.any() else None)
    return out


def _path(poly, cost, a, b, origin, step):
    """Cheapest line between two outline points as full-resolution (x, y) pixel centres, or None."""
    from skimage.graph import MCP_Geometric

    ends = _starts(poly, cost, (a, b), origin, step)
    if None in ends:
        return None
    mcp = MCP_Geometric(cost)
    total, _ = mcp.find_costs([ends[0]], [ends[1]])
    if not np.isfinite(total[ends[1]]):
        return None
    return (np.array(mcp.traceback(ends[1]))[:, ::-1] + 0.5) * step + origin


def _cut_ring(poly, i, j, line):
    """Two polygons of the outline cut from vertex i to vertex j along ``line``. No overlay operation: every vertex is
    kept, so the two share the cut exactly and the neighbours are not touched. None if the line leaves the polygon."""
    from shapely.geometry import LineString, Polygon

    xy = [tuple(p) for p in np.asarray(poly.exterior.coords)[:-1]]
    for tol in (4, 0):                                                    # working-pixel steps -> straight runs
        mid = [tuple(p) for p in np.round(np.asarray(LineString(line).simplify(tol * 4).coords))] if len(line) > 1 \
            else [tuple(np.round(line[0]))]
        mid = [p for p in dict.fromkeys(mid) if p not in (xy[i], xy[j])]
        a, b = min(i, j), max(i, j)
        m = mid if i < j else mid[::-1]                                   # from vertex a to vertex b
        cut = LineString([xy[a], *m, xy[b]])
        one, two = Polygon(xy[a:b + 1] + m[::-1]), Polygon(xy[b:] + xy[:a + 1] + m)
        if cut.is_simple and one.is_valid and two.is_valid and poly.covers(cut) and one.area and two.area \
                and one.intersection(two).area == 0:
            return one, two
    return None


def _best_cut(poly, st, px0, min_area_um2):
    """(score, two parts, found at notches) of the best cut of one polygon in two, or None.

    Two pieces that touch leave a notch in the outline at both ends of the contact. A cut joins two notches along the
    darkest way. Its score is the part of the whole dividing line that is already open, plus how much more convex the two
    parts are than the whole. Without two notches the cheapest cut relative to the size of the smaller part is used."""
    from shapely.geometry import LineString
    from skimage.graph import MCP_Geometric

    level, k = st.level_for(px0, WORK_UM)
    f = st.factors[level] * k
    s = max(1, int(round(14 / (f * px0))))                                # coarse grid for the search
    x0, y0, x1, y1 = poly.bounds
    h, w = (-(-n // k) for n in st.levels[level].shape[-2:])
    c0, r0 = max(int(x0 / f) - 2, 0), max(int(y0 / f) - 2, 0)
    c1, r1 = min(int(np.ceil(x1 / f)) + 2, w), min(int(np.ceil(y1 / f)) + 2, h)
    img = np.array([ndi.gaussian_filter(st.read(g, level, k, (r0, r1, c0, c1)), SMOOTH_UM / (f * px0))
                    for g in st.channels])
    origin = np.array([c0 * f, r0 * f])
    small = np.pad(img, [(0, 0), (0, -img.shape[1] % s), (0, -img.shape[2] % s)], mode="edge")
    small = small.reshape(len(img), small.shape[1] // s, s, small.shape[2] // s, s).mean((2, 4))
    step = f * s
    cost, fine = _cut_cost(poly, small, origin, step, px0), None
    xy = np.asarray(poly.exterior.coords)[:-1]

    def cuts(points, opened):
        found = []
        at = _starts(poly, cost, xy[points], origin, step)
        for a in range(len(points)):
            if at[a] is None:
                continue
            mcp = MCP_Geometric(cost)
            total, _ = mcp.find_costs([at[a]])
            for b in range(a + 1, len(points)):
                if at[b] is None or at[a] == at[b] or not np.isfinite(total[at[b]]):
                    continue
                line = (np.array(mcp.traceback(at[b]))[:, ::-1] + 0.5) * step + origin
                parts = _cut_ring(poly, points[a], points[b], line)
                if parts is None or min(p.area for p in parts) * px0 ** 2 < min_area_um2:
                    continue
                if opened is None:
                    score = -total[at[b]] / np.sqrt(min(p.area for p in parts))
                else:
                    o = 2 * min(opened[a], opened[b])
                    score = o / (o + LineString([xy[points[a]], *line, xy[points[b]]]).length)
                    score += poly.area / sum(p.convex_hull.area for p in parts) - poly.area / poly.convex_hull.area
                found.append((score, points[a], points[b], parts))
        return sorted(found, key=lambda x: -x[0])

    points, opened = _notches(poly, step, px0)
    found, notched = cuts(points, opened), True
    if not found:
        ring = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]      # 32 vertices spread along the outline
        points = sorted({int(np.argmin(abs(ring - d))) for d in np.linspace(0, ring[-1], 32, endpoint=False)})
        found, notched = cuts(points, None), False
    for score, i, j, parts in found:                                      # redraw the best cut at working resolution
        fine = _cut_cost(poly, img, origin, f, px0) if fine is None else fine
        line = _path(poly, fine, xy[i], xy[j], origin, f)
        better = None if line is None else _cut_ring(poly, i, j, line)
        if better and min(p.area for p in better) * px0 ** 2 >= min_area_um2:
            parts = better
        return score, parts, notched
    return None


def _join_polygons(geoms, others):
    """Union of polygons as simple polygons. A hole is filled, unless a piece of ``others`` lies in it: the polygons are
    then left as they are. Polygons that do not touch stay separate."""
    import shapely
    from shapely.geometry import Polygon

    whole = shapely.union_all(np.array(geoms, dtype=object))
    parts = [g for g in shapely.get_parts(whole)]
    filled = [Polygon(g.exterior) for g in parts]
    for g, f in zip(parts, filled):
        if len(g.interiors) and any(f.intersection(o).area > g.intersection(o).area for o in others):
            return list(geoms)
    return filled


def _piece_name(feature):
    p = feature.get("properties") or {}
    return (p.get("classification") or {}).get("name") or p.get("name")


def _key(v):
    """Piece number as written in the file: 3, "3" and "003" are the same piece."""
    v = str(v).strip()
    return v.zfill(3) if v.isdigit() else v


def edit_tissues(geojson, tiff=None, split=None, merge=None, out=None, min_area_um2=250_000.0, renumber=True,
                 workers=None):
    """Correct the polygons of ``segment_tissues`` after the review: cut some, merge others.

    ``split``: {piece: number of tissues in it}, e.g. ``{"003": 2, "069": 3}``; needs ``tiff``, the morphology TIFF. The
    cuts join notches of the outline along the darkest way and leave no part below ``min_area_um2``. ``merge``: groups
    of pieces, e.g. ``[("010", "011"), ("020", "021", "022")]``. Merged polygons that do not touch stay separate polygons
    with the same number. All numbers are those of the input file, and each can be used once.

    The other outlines are not changed. ``renumber`` numbers all pieces again from top to bottom; with False only the
    new pieces get other names (``003-1``, ``003-2``; a merged piece keeps the first name). The review flag of an edited
    piece is cleared, or set if a cut had no notches to go by. Writes ``out`` (default: <input>_edited.geojson) and
    returns the FeatureCollection.
    """
    import shapely
    from shapely.geometry import mapping, shape

    geojson = Path(geojson)
    out = Path(out) if out else geojson.with_name(geojson.stem + "_edited.geojson")
    split = {_key(k): int(n) for k, n in (split or {}).items()}
    merge = [[_key(k) for k in g] for g in (merge or [])]
    fc = json.loads(geojson.read_text())
    pieces = {}
    for x in fc["features"]:
        name = _piece_name(x)
        if name is None or x["geometry"]["type"] != "Polygon":
            raise ValueError(f"{geojson}: every feature must be a Polygon with a classification name")
        pieces.setdefault(_key(name), []).append(x)
    used = [*split, *(k for g in merge for k in g)]
    if not used:
        raise ValueError("nothing to do: give split and/or merge")
    if missing := [k for k in used if k not in pieces]:
        raise ValueError(f"no such piece in {geojson}: {', '.join(missing)}")
    if twice := sorted({k for k in used if used.count(k) > 1}):
        raise ValueError(f"piece used more than once: {', '.join(twice)}")
    if any(n < 2 for n in split.values()) or any(len(g) < 2 for g in merge):
        raise ValueError("split needs a number of tissues of at least 2, merge at least two pieces")
    if split and tiff is None:
        raise ValueError("split needs the morphology TIFF")
    geoms = {k: [shape(x["geometry"]) for x in v] for k, v in pieces.items()}
    before = [shapely.union_all(v) for v in geoms.values()]
    new = {}                                                              # name -> (polygons, review)

    st, shape0 = (_Stack(tiff, resolve_workers(workers)), None) if split else (None, (np.inf, np.inf))
    if st:
        try:
            px0, shape0 = st.px_um or NOMINAL_PX_UM, st.shape0
            for k, n in split.items():
                parts, sure = _join_polygons(geoms[k], [g for o in geoms if o != k for g in geoms[o]]), True
                if len(parts) > n:
                    raise ValueError(f"piece {k} already consists of {len(parts)} separate polygons")
                best = [_best_cut(g, st, px0, min_area_um2) for g in parts]
                while len(parts) < n:
                    # cuts at notches first, then the best score
                    i = max(range(len(parts)), key=lambda i: (-1, 0) if best[i] is None else (best[i][2], best[i][0]))
                    if best[i] is None:
                        raise ValueError(f"piece {k} cannot be cut into {n} parts of at least "
                                         f"{min_area_um2 / 1e6:g} mm2 (min_area_um2)")
                    score, two, notched = best[i]
                    log.info("split %s: %s", k, f"cut between notches, score {score:.2f}"
                             if notched else "no notches, cheapest cut used: check it")
                    sure &= notched
                    parts[i:i + 1] = two
                    if len(parts) < n:
                        best[i:i + 1] = [_best_cut(g, st, px0, min_area_um2) for g in two]
                parts.sort(key=lambda g: (g.bounds[1], g.bounds[0]))
                new.update({f"{k}-{i}": ([g], not sure) for i, g in enumerate(parts, 1)})
        finally:
            st.tf.close()
    for g in merge:
        parts = _join_polygons([x for k in g for x in geoms[k]], [x for o in geoms if o not in g for x in geoms[o]])
        if len(parts) > 1:
            log.info("merge %s: not one simple polygon, kept as %d polygons with the same number", "+".join(g), len(parts))
        new[g[0]] = (parts, False)

    for k in used:
        pieces.pop(k)
    feats = {k: [json.loads(json.dumps(x)) for x in v] for k, v in pieces.items()}
    for k, (parts, review) in new.items():
        feats[k] = [{"type": "Feature", "geometry": json.loads(json.dumps(mapping(g))),
                     "properties": {"objectType": "annotation", "review": review}} for g in parts]
    top = {k: shapely.total_bounds([shape(x["geometry"]) for x in v]) for k, v in feats.items()}
    order = sorted(feats, key=lambda k: (top[k][1], top[k][0]))
    names = {k: f"{i:03d}" if renumber else k for i, k in enumerate(order, 1)}
    features = []
    for k in order:
        for i, x in enumerate(feats[k], 1):
            p = x["properties"]
            p.update(name=names[k], classification={**(p.get("classification") or {}), "name": names[k]})
            if renumber or k in new:
                x["id"] = str(uuid.uuid5(uuid.NAMESPACE_OID, f"slidereg-tissue-{names[k]}-{i}"))
            x["geometry"]["coordinates"] = [[[int(v) if float(v).is_integer() else v for v in p] for p in r]
                                            for r in x["geometry"]["coordinates"]]
            features.append(x)
    result = {**fc, "features": features}
    text = json.dumps(result)
    if bad := _problems(text, shape0, before, names.values()):
        old = _problems(json.dumps(fc), shape0, before, {(x["properties"].get("classification") or {}).get("name")
                                                         for x in fc["features"]})
        if not old:
            raise RuntimeError(f"edited polygons failed the checks ({'; '.join(bad)}); nothing written")
        log.warning("%s already had problems before the edit, not repaired: %s", geojson, "; ".join(old))
    _write(out, text)
    for k in split:
        log.info("%s -> %s", k, ", ".join(names[x] for x in order if x.startswith(f"{k}-") and x in new))
    for g in merge:
        log.info("%s -> %s", "+".join(g), names[g[0]])
    log.info("tissues: %d pieces -> %s", len(order), out)
    return result
