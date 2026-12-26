"""Nucleus outlines of an image, for a registration without a Xenium run.

The fine steps of a registration are measured on nuclei, so the outlines of the fixed image's nuclei must be known. A Xenium
run brings them. For any other image:

* ``segment_nuclei`` finds them: blobs of nucleus size are the seeds, a watershed separates neighbours, and a nucleus is what
  lies above half of its height over the local background. Nothing to train or download.
* ``convert_nuclei`` takes them from another program: GeoJSON (QuPath) or a label image (Cellpose, StarDist).

Both write a folder in the Xenium layout: ``nucleus_boundaries.parquet`` (cell_id, vertex_x, vertex_y in um) and
``cells.parquet`` (cell_id, x_centroid, y_centroid). The nuclei serve as landmarks and templates, so most of them must be
roughly right. Do not count cells with ``segment_nuclei``: in dense tissue it joins nuclei that touch (compared with the nuclei
of two Xenium runs, F1 at IoU 0.5 was 0.7 in a tumour and 0.5 in dense lymphoid tissue).
"""
from __future__ import annotations

import json
import logging
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ..core.parallel import resolve_workers
from ..core.polygons import read_polygons
from ..core.record import INPUTS, complete, content_id, emptied, plain, read_json, write_json, write_table
from ..io.xenium import has_nuclei, load_xenium_polygons
from ..qc.windows import tissue_centres

log = logging.getLogger("slidereg")

WORK_PX_UM = 0.5            # the pyramid level closest to this is segmented
TILE_PX, HALO_UM = 2048, 40.0
AREA_RANGE = (0.3, 6.0)     # accepted area, as a multiple of a disc with the typical diameter
GIVEN_AREA_UM2 = (5, 1000)  # median area of nuclei from another program: outside of this the unit or the labels are wrong


def _heights(a, px, d_um):
    """Smoothed image minus its local background (the darkest place within about two nuclei)."""
    from scipy.ndimage import gaussian_filter, minimum_filter

    smooth = gaussian_filter(a, 0.1 * d_um / px)
    dark = minimum_filter(gaussian_filter(a, 0.2 * d_um / px), size=int(4 * d_um / px) | 1)
    return smooth - gaussian_filter(dark, 2 * d_um / px)


def _seeds(a, px, d_um):
    """Centres (row, column) of the blobs of nucleus size."""
    from scipy.ndimage import gaussian_laplace
    from skimage.feature import peak_local_max

    blob = -gaussian_laplace(a, d_um / 2 / np.sqrt(2) / px, truncate=6)   # cut at 4 sigma (the default), it is not 0 in an area of one value
    return peak_local_max(blob, min_distance=max(int(round(0.4 * d_um / px)), 1), threshold_abs=1e-6 * np.abs(a).max(), exclude_border=False)


def _label_nuclei(a, px, d_um, floor):
    """Label image of the nuclei in ``a`` (0 = background). ``floor``: least height of a nucleus over its background."""
    from scipy import ndimage as ndi
    from skimage.measure import label
    from skimage.segmentation import watershed

    height, at = _heights(a, px, d_um), _seeds(a, px, d_um)
    h = height[tuple(at.T)]
    low = max(floor, 0.25 * np.percentile(h, 90)) if len(h) else floor
    at = at[h > low]
    seeds = np.zeros(a.shape, np.int32)
    seeds[tuple(at.T)] = np.arange(1, len(at) + 1)
    if not len(at):
        return seeds
    lab = watershed(-ndi.gaussian_filter(a, 0.15 * d_um / px), seeds, mask=height > 0.5 * low)
    top = np.concatenate([[0], ndi.maximum(height, lab, np.arange(1, len(at) + 1))])
    lab[height < 0.5 * top[lab]] = 0
    part = label(lab, connectivity=1)                       # keep the piece that holds the seed
    keep = np.zeros(part.max() + 1, bool)
    keep[part[tuple(at.T)]] = True
    keep[0] = False
    return np.where(keep[part], lab, 0)


def _outlines(lab, area_px, inside=None):
    """Outline (N, 2) in pixels (x, y; pixel (0, 0) spans [0, 1)), centroid and area of every label whose centroid is ``inside``."""
    from skimage.measure import find_contours, regionprops

    out = []
    for r in regionprops(lab):
        cy, cx = r.centroid[0] + .5, r.centroid[1] + .5
        if not area_px[0] <= r.area <= area_px[1] or (inside and not inside(cx, cy)):
            continue
        ring = max(find_contours(np.pad(r.image_filled, 1).astype(np.float32), 0.5), key=len)[:, ::-1]
        ring = ring[::max(1, len(ring) // 24)] + [r.bbox[1] - .5, r.bbox[0] - .5]
        out.append((np.vstack([ring, ring[:1]]), (cx, cy), r.area))
    return out


def _floor(source, img, d_um, n=24, win_um=250.0):
    """Least height of a nucleus: a share of the brightest ones in random windows on tissue. It is larger in a colour image, where the
    fibres of the tissue take up some of the stain and look like pale nuclei."""
    heights, half = [np.empty(0)], int(win_um / 2 / img.px_um)
    for x, y in tissue_centres(source.levels(), source.channel, n):
        r, c = int(y / img.px_um), int(x / img.px_um)
        a = img.read(source.channel, max(r - half, 0), min(r + half, img.shape[0]), max(c - half, 0), min(c + half, img.shape[1]), black=0)
        heights.append(_heights(a, img.px_um, d_um)[tuple(_seeds(a, img.px_um, d_um).T)])
    heights = np.concatenate(heights)
    if not (heights > 0).any():
        raise ValueError(f"{source.path}: no nuclei found; is {source.channel!r} the nuclear stain?")
    return (0.2 if img.rgb else 0.1) * float(np.percentile(heights[heights > 0], 99))


def segment_nuclei(source, out_dir, diameter_um=5.0, workers=None):
    """Find the nuclei of an ``ImageSource`` in its nuclear channel and write them to ``out_dir``. ``diameter_um``: typical
    diameter in the section; a smaller value splits dense nuclei better, a larger one keeps big nuclei in one piece. Returns a
    summary."""
    t0 = time.time()
    source = source.with_nuclear_channel()
    img = source.near(WORK_PX_UM)
    px, (H, W) = img.px_um, img.shape
    nominal = np.pi * (diameter_um / 2 / px) ** 2
    area_px, halo, floor = (AREA_RANGE[0] * nominal, AREA_RANGE[1] * nominal), int(HALO_UM / px), _floor(source, img, diameter_um)

    def tile(job):
        r, c = job
        r0, c0 = max(r - halo, 0), max(c - halo, 0)
        a = img.read(source.channel, r0, min(r + TILE_PX + halo, H), c0, min(c + TILE_PX + halo, W), black=0)
        mine = lambda x, y: c <= x + c0 < c + TILE_PX and r <= y + r0 < r + TILE_PX             # a nucleus belongs to one tile
        return [((ring + [c0, r0]) * px + img.shift_um, ((cx + c0) * px + img.shift_um[0], (cy + r0) * px + img.shift_um[1]), n * px**2)
                for ring, (cx, cy), n in _outlines(_label_nuclei(a, px, diameter_um, floor), area_px, mine)]

    jobs = [(r, c) for r in range(0, H, TILE_PX) for c in range(0, W, TILE_PX)]
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        nuclei = [n for part in ex.map(tile, jobs) for n in part]
    info = _write(out_dir, nuclei, image=source.path, channel=source.channel, method="segment_nuclei", diameter_um=diameter_um,
                  pixel_size_um=px, least_height=floor)
    log.info("%d nuclei in %.0f s", info["n_nuclei"], time.time() - t0)
    return info


def convert_nuclei(outlines, source, out_dir):
    """Nuclei from a GeoJSON (polygons in full-resolution pixels of the image; for QuPath cells the nucleus outline is taken) or
    a label TIFF (the image's own grid, or a coarser one that covers the same area), written to ``out_dir``."""
    full = source.full()
    if Path(outlines).suffix.lower() in (".geojson", ".json"):
        import shapely
        from shapely.geometry import shape

        nuclei = []
        for f in read_polygons(outlines):
            for g in shapely.get_parts(shape(f.get("nucleusGeometry") or f["geometry"])):
                if g.geom_type == "Polygon" and g.area > 0:
                    nuclei.append((np.asarray(g.exterior.coords)[:, :2] * full.px0_um, (g.centroid.x * full.px0_um, g.centroid.y * full.px0_um),
                                   g.area * full.px0_um**2))
    else:
        import tifffile

        try:
            lab = np.squeeze(tifffile.imread(outlines))
        except tifffile.TiffFileError as e:
            raise ValueError(f"{outlines}: neither a GeoJSON nor a label image: {e}") from None
        py, px = (e / n for e, n in zip(full.extent_um, lab.shape))
        if lab.ndim != 2 or abs(py / px - 1) > 0.01:
            raise ValueError(f"{outlines}: a {lab.shape} label image does not cover the {full.shape0} image {source.path}")
        nuclei = [(ring * [px, py], (cx * px, cy * py), n * px * py) for ring, (cx, cy), n in _outlines(lab.astype(np.int64), (4, np.inf))]
    area = np.median([n[2] for n in nuclei]) if nuclei else 0
    if nuclei and not GIVEN_AREA_UM2[0] < area < GIVEN_AREA_UM2[1]:
        raise ValueError(f"{outlines}: {len(nuclei)} nuclei with a median area of {area:.3g} um2 are no nuclei. A label image needs a number of "
                         "its own for every nucleus (not one value for all), a GeoJSON the full-resolution pixels of the image as its unit")
    return _write(out_dir, nuclei, image=source.path, method=str(outlines))


def _write(out_dir, nuclei, **info):
    """The two tables in the Xenium layout and ``nuclei.json``."""
    import pandas as pd

    if not nuclei:
        raise ValueError(f"{info['image']}: no nuclei found; is {info.get('channel', info['method'])!r} the nuclear stain?")
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rings, centres, areas = zip(*nuclei)
    ids = np.array([f"n{i}" for i in range(1, len(rings) + 1)])
    xy, n = np.concatenate(rings), [len(r) for r in rings]
    write_table(out / "cells.parquet", pd.DataFrame(dict(
        cell_id=ids, x_centroid=[c[0] for c in centres], y_centroid=[c[1] for c in centres], nucleus_area=areas)))
    write_table(out / "nucleus_boundaries.parquet", pd.DataFrame(dict(
        cell_id=np.repeat(ids, n), vertex_x=xy[:, 0], vertex_y=xy[:, 1], label_id=np.repeat(np.arange(1, len(ids) + 1), n))))
    info.update(n_nuclei=len(ids), median_area_um2=float(np.median(areas)))
    (out / "nuclei.json").write_text(json.dumps(info, indent=1, default=float))
    return dict(info, out=str(out))


def holds_nuclei_of(folder, source, nuclei=None):
    """True if ``folder`` has the nuclei of this image already, and those of the file or folder ``nuclei`` when one is given."""
    note = read_json(Path(folder) / INPUTS)
    return has_nuclei(folder) and (note is None or note["image"] == plain(source.identity()) and
                                   (not nuclei or note["outlines"] == _outlines_id(nuclei)))


def _outlines_id(nuclei):
    return content_id(Path(nuclei) / "nucleus_boundaries.parquet" if Path(nuclei).is_dir() else nuclei)


def fill_nuclei_folder(folder, source, nuclei=None, workers=None):
    """Put the nucleus outlines of an image into ``folder``, unless they are there already: those of ``nuclei`` (a folder in the
    Xenium layout, a GeoJSON or a label image), else a new segmentation."""
    if holds_nuclei_of(folder, source, nuclei):
        return
    folder = emptied(folder)
    if nuclei and Path(nuclei).is_dir():
        for name in ("cells.parquet", "nucleus_boundaries.parquet"):
            if (Path(nuclei) / name).exists():
                with complete(folder / name) as part:
                    shutil.copy(Path(nuclei) / name, part)
    elif nuclei:
        convert_nuclei(nuclei, source, folder)
    else:
        segment_nuclei(source, folder, workers=workers)
    write_json(folder / INPUTS, dict(image=source.identity(), outlines=_outlines_id(nuclei) if nuclei else None))


def nuclei_figure(source, folder, png, n=6, win_um=120.0, seed=0):
    """The nuclear channel in ``n`` windows on tissue, without and with the outlines: check that they enclose single nuclei."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    source = source.with_nuclear_channel()
    img, polygons = source.near(WORK_PX_UM / 2), load_xenium_polygons(folder, "nucleus", per_nucleus=True)
    half, windows = int(win_um / 2 / img.px_um), []
    for x, y in tissue_centres(source.levels(), source.channel, 200, seed):
        r, c = int(y / img.px_um), int(x / img.px_um)
        if min(r, c) >= half and r + half <= img.shape[0] and c + half <= img.shape[1]:
            windows.append((r, c))
    windows = windows[:n]
    fig, axes = plt.subplots(2, len(windows), figsize=(3 * len(windows), 6.2), squeeze=False, constrained_layout=True)
    for k, (r, c) in enumerate(windows):
        a = img.read(source.channel, r - half, r + half, c - half, c + half, black=0)
        box = [(c - half) * img.px_um, (c + half) * img.px_um, (r + half) * img.px_um, (r - half) * img.px_um]
        lo, hi = np.percentile(a, [1, 99.7])
        for ax in axes[:, k]:
            ax.imshow(a, cmap="gray", vmin=lo, vmax=hi, extent=box)
            ax.set(xticks=[], yticks=[])
        for g in polygons.cx[box[0]:box[1], box[3]:box[2]].geometry:
            axes[1, k].plot(*g.exterior.xy, color="yellow", lw=.8)
        axes[1, k].set(xlim=box[:2], ylim=box[2:])
    fig.suptitle(f"{Path(source.path).name}: {len(polygons):,} nuclei, {win_um:.0f} um windows", fontsize=10)
    fig.savefig(png, dpi=130)
    plt.close(fig)
    return png
