"""Per-sample registration for slides that carry several separate tissue samples.

A single whole-slide B-spline is a compromise: every section on a slide can shift, rotate or deform a
little on its own. This module registers each sample separately and stitches the results:

 1. whole slide: similarity -> affine (with the silhouette pre-alignment) at coarse resolution;
 2. the sample polygons are moved onto the moving image with that transform;
 3. per sample, the fixed image is cropped to the polygon's box plus a margin, and the moving image is
    **pre-warped through the global transform onto the fixed grid**, so both crops start nearly
    aligned; both are blanked outside the (slightly dilated) polygon so neighbouring samples cannot
    pull the fit (this elastix build's fixed-mask option misbehaves, so blanking is used);
 4. each crop pair is registered with the preset's affine -> B-spline stages (samples in parallel, one
    process each, threads split between them);
 5. each sample's transform is composed with the global one, T(p) = T0(p + D_r(p)), accepted only if it
    beats the global transform on an independent nucleus-contrast check inside that polygon, and
    stitched into one whole-slide field (full weight inside the polygon, blended into the global
    field across a margin outside it);
 6. one global translation refinement runs once on the stitched result.

The result is an ordinary ``RegistrationResult``, so every other command works unchanged.
"""
from __future__ import annotations

import copy
import logging
import multiprocessing as mp
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import numpy as np

from ..core.field import DisplacementField
from ..core.image import Level, robust_normalise
from ..core.parallel import main_script_hidden, resolve_workers, set_workers
from ..core.polygons import XENIUM_PX_UM, polygons_id, single_polygons
from ..core.record import INPUTS, emptied, made_from, write_json
from ..core.result import RegistrationResult, has_result, load_result
from ..io.source import Pair
from ..io.xenium import has_nuclei
from .elastix import register, register_pair
from .presets import Preset, get_preset

log = logging.getLogger("slidereg")


def _init_worker(threads):
    set_workers(threads)


def compose_field(residual: DisplacementField, global_res: RegistrationResult):
    """Total displacement of ``T(p) = T0(p + D_r(p))`` on the nodes of ``residual``.

    ``residual`` maps fixed p to a point q of the pre-warped moving image (which lives in the fixed
    frame); ``T0`` is the global transform (to the oriented moving frame), so the composition is
    evaluated by moving to q first and then applying T0 there. Returns (dx, dy) of T(p) - p.
    """
    ny, nx = residual.dx.shape
    xs = residual.origin_um[0] + np.arange(nx) * residual.spacing_um
    ys = residual.origin_um[1] + np.arange(ny) * residual.spacing_um
    X, Y = np.meshgrid(xs, ys)
    qx, qy = X + residual.dx, Y + residual.dy
    tx, ty = global_res.field(qx, qy)
    return tx - X, ty - Y


def accept_sample(contrast_sample, contrast_global, min_gain=0.0):
    """Acceptance rule: keep the per-sample transform only if its nucleus contrast beats the
    whole-slide transform's by more than ``min_gain``. NaN (nothing measurable) is a rejection."""
    return bool(contrast_sample > contrast_global + min_gain)


def _register_one(t):
    """Worker: register one sample. Takes and returns plain data (arrays, dicts)."""
    import shapely
    from scipy.ndimage import map_coordinates
    from skimage.draw import polygon as draw_polygon

    from ..qc.contrast import nuclear_contrast

    t0 = time.time()
    res0: RegistrationResult = t["global"]
    pair: Pair = t["pair"]
    poly = shapely.from_wkt(t["polygon_wkt"])
    x0, y0, x1, y1 = t["crop_um"]
    f_img = pair.fixed.near(t["target_um"])
    px, (sx, sy) = f_img.px_um, f_img.shift_um
    c0, c1 = max(int(np.floor((x0 - sx) / px)), 0), min(int(np.ceil((x1 - sx) / px)),
                                                         f_img.shape[1])
    r0, r1 = max(int(np.floor((y0 - sy) / px)), 0), min(int(np.ceil((y1 - sy) / px)),
                                                         f_img.shape[0])
    fixed_arr = f_img.read(pair.fixed.channel, r0, r1, c0, c1)
    ny, nx = fixed_arr.shape
    ox, oy = c0 * px, r0 * px                                  # crop origin (um)

    # moving crop, pre-warped through the global transform onto the fixed crop grid
    jj, ii = np.mgrid[0:ny, 0:nx]
    X = (ii + .5) * px + ox + sx
    Y = (jj + .5) * px + oy + sy
    m_img = pair.moving.near(t["target_um"], t["cache_dir"])
    mx, my = res0.to_moving_px(X, Y, m_img.px_um, m_img.shift_um)
    del X, Y, ii, jj
    a0, a1 = max(int(np.floor(my.min())) - 3, 0), min(int(np.ceil(my.max())) + 4, m_img.shape[0])
    b0, b1 = max(int(np.floor(mx.min())) - 3, 0), min(int(np.ceil(mx.max())) + 4, m_img.shape[1])
    win = m_img.read(pair.moving.channel, a0, a1, b0, b1)
    warped = map_coordinates(win, [my - .5 - a0, mx - .5 - b0], order=1, mode="constant", cval=0.0)
    del mx, my, win

    # blank both outside the (dilated) polygon so neighbours cannot pull the fit
    ring = shapely.get_coordinates(shapely.get_exterior_ring(
        shapely.buffer(poly, t["blank_margin_um"])))
    rr, cc = draw_polygon((ring[:, 1] - oy - sy) / px - .5, (ring[:, 0] - ox - sx) / px - .5,
                          (ny, nx))
    mask = np.zeros((ny, nx), np.float32)
    mask[rr, cc] = 1.0
    fixed_lv = Level(robust_normalise(fixed_arr * mask), px, f_img.px0_um, f_img.shape0,
                     f_img.level, tuple(f_img.shift_um), None, (ox, oy), True)
    moving_lv = Level(robust_normalise(warped * mask), px, f_img.px0_um, f_img.shape0,
                      f_img.level, tuple(f_img.shift_um), None, (ox, oy), True)
    del fixed_arr, warped, mask

    pre: Preset = t["preset"]
    stages = [copy.deepcopy(s) for s in pre.stages if s.kind in ("affine", "bspline")]
    stages[0].init = "none"                                    # identity start: the crops are pre-aligned
    res_r = register(fixed_lv, moving_lv, pre, stages=stages, orientation=None, qc=False,
                     prealign=False, out_dir=t["sample_dir"])
    dx, dy = compose_field(res_r.field, res0)
    out = dict(name=t["name"], origin_um=list(res_r.field.origin_um),
               spacing_um=res_r.field.spacing_um, dx=dx, dy=dy, accepted=True,
               crop_um=[x0, y0, x1, y1], stages=res_r.stages)

    # independent acceptance check: nucleus-outline contrast inside this polygon
    if t["accept_check"]:
        try:
            tmp = RegistrationResult(
                op=res0.op, field=DisplacementField(dx, dy, res_r.field.spacing_um,
                                                    tuple(res_r.field.origin_um)),
                fixed_extent_um=res0.fixed_extent_um, moving_extent_um=res0.moving_extent_um,
                moving_px0_um=res0.moving_px0_um, fixed_px0_um=res0.fixed_px0_um)
            level0 = pair.moving.full()
            kw = dict(n=t["n_check"], seed=0, workers=t["threads"], polygon=poly)
            c_glob = nuclear_contrast(res0, pair.nuclei_dir, level0, pair.moving.channel, **kw)
            c_samp = nuclear_contrast(tmp, pair.nuclei_dir, level0, pair.moving.channel, **kw)
            out.update(contrast_global=float(c_glob.contrast.median()),
                       contrast_sample=float(c_samp.contrast.median()), n_check=len(c_samp))
            out["accepted"] = accept_sample(out["contrast_sample"], out["contrast_global"],
                                            t["min_contrast_gain"])
        except Exception as e:                                  # no nucleus outlines etc.
            out["check_error"] = str(e)
    out["seconds"] = time.time() - t0
    return out


def stitch(global_res: RegistrationResult, results, geoms_by_name, feather_um=150.0,
           exclude_neighbours=True):
    """One whole-slide result: the global field, replaced inside each accepted sample's polygon by that
    sample's field (full weight inside, linear blend to the global field across ``feather_um`` outside;
    weights are normalised where two samples' bands overlap, the global field takes the remainder).
    With ``exclude_neighbours`` (default) a sample's weight is zero inside every OTHER polygon, so a
    neighbour closer than ``feather_um`` can never act inside a polygon (nor inside one that fell back
    to the global field)."""
    import shapely
    from scipy.ndimage import distance_transform_edt

    f = global_res.field
    ny, nx = f.dx.shape
    xs = f.origin_um[0] + np.arange(nx) * f.spacing_um
    ys = f.origin_um[1] + np.arange(ny) * f.spacing_um
    X, Y = np.meshgrid(xs, ys)
    parts = []
    for r in results:
        if not r["accepted"]:
            continue
        g = geoms_by_name[r["name"]]
        minx, miny, maxx, maxy = g.bounds
        pad = feather_um + 2 * f.spacing_um
        i0, i1 = max(int((minx - pad - xs[0]) // f.spacing_um), 0), min(int((maxx + pad - xs[0]) // f.spacing_um) + 2, nx)
        j0, j1 = max(int((miny - pad - ys[0]) // f.spacing_um), 0), min(int((maxy + pad - ys[0]) // f.spacing_um) + 2, ny)
        sub = (slice(j0, j1), slice(i0, i1))
        inside = shapely.contains_xy(g, X[sub].ravel(), Y[sub].ravel()).reshape(X[sub].shape)
        dist = distance_transform_edt(~inside) * f.spacing_um
        w = np.where(inside, 1.0, np.clip(1.0 - dist / feather_um, 0.0, 1.0))
        if exclude_neighbours:        # a sample must not act inside another polygon (nor in a fallback one)
            for other, og in geoms_by_name.items():
                if other == r["name"] or not shapely.intersects(og, shapely.box(
                        xs[i0], ys[j0], xs[min(i1, nx) - 1], ys[min(j1, ny) - 1])):
                    continue
                w = np.where(shapely.contains_xy(og, X[sub].ravel(), Y[sub].ravel())
                             .reshape(w.shape), 0.0, w)
        sf = DisplacementField(r["dx"], r["dy"], r["spacing_um"], tuple(r["origin_um"]))
        ox, oy = sf.origin_um
        in_domain = ((X[sub] >= ox) & (X[sub] <= ox + (r["dx"].shape[1] - 1) * sf.spacing_um)
                     & (Y[sub] >= oy) & (Y[sub] <= oy + (r["dx"].shape[0] - 1) * sf.spacing_um))
        w = w * in_domain
        tx, ty = sf(X[sub], Y[sub])
        parts.append((sub, w, tx - X[sub], ty - Y[sub]))
    W = np.zeros((ny, nx))
    for sub, w, _, _ in parts:
        W[sub] += w
    scale = np.where(W > 1.0, 1.0 / np.maximum(W, 1e-9), 1.0)
    dx, dy = f.dx.copy(), f.dy.copy()
    w0 = 1.0 - np.minimum(W, 1.0)
    dx *= w0
    dy *= w0
    for sub, w, ddx, ddy in parts:
        ws = w * scale[sub]
        dx[sub] += ws * ddx
        dy[sub] += ws * ddy
    out = copy.deepcopy(global_res)
    out.field = DisplacementField(dx, dy, f.spacing_um, tuple(f.origin_um))
    return out


def register_pair_samples(pair, geojson, out_dir, preset="he_dapi_affine", in_px_um=XENIUM_PX_UM, global_target_um=None,
                          target_um=None, margin_um=300.0, blank_margin_um=40.0, feather_um=150.0, parallel=None, workers=None,
                          min_contrast_gain=0.0, n_check=300, cache_dir=None, only=None):
    """Register every sample polygon separately and return one stitched whole-slide result (the per-sample affine of
    ``register-nuclei --geojson``). ``in_px_um``: um per unit of the polygon coordinates. ``global_target_um``: pixel size of the
    registration of the whole slide that comes first (default 1.7, for a piece below 2 mm that of the preset).

    ``parallel``: samples registered at the same time (processes; default ``workers // 3``); each gets ``workers // parallel``
    threads. ``only``: just these sample names. Writes to ``out_dir``: ``global/``, ``samples/<name>/`` and the stitched transform
    (``transform/``)."""
    pre = get_preset(preset)
    pair = pair.with_channels(pre.fixed_channel, pre.moving_channel)
    out = Path(out_dir)
    cache_dir = Path(cache_dir) if cache_dir else out / "cache"
    n_workers = resolve_workers(workers)
    polygons = single_polygons(geojson, in_px_um)       # touching pieces of one sample are registered together
    if global_target_um is None:
        global_target_um = 1.7 if min(pair.fixed.full().extent_um) > 2000 else pre.target_um
    # build/verify the moving-image cache once, in the parent, before any worker starts
    pair.moving.levels(cache_dir, n_workers)

    t0 = time.time()
    g_stages = [s for s in pre.stages if s.kind != "bspline"]
    res0 = register_pair(pair, pre, out / "global", global_target_um, refine=False, workers=n_workers, cache_dir=cache_dir,
                         stages=g_stages, qc=False)
    timings = dict(global_s=time.time() - t0)

    ext_y, ext_x = res0.fixed_extent_um
    tasks = []
    for n, g in polygons.items():
        if only and n not in only:
            continue
        minx, miny, maxx, maxy = g.bounds
        crop = (max(minx - margin_um, 0.0), max(miny - margin_um, 0.0),
                min(maxx + margin_um, ext_x), min(maxy + margin_um, ext_y))
        tasks.append(dict(name=n, polygon_wkt=g.wkt, crop_um=crop))
    tasks.sort(key=lambda d: -(d["crop_um"][2] - d["crop_um"][0]) * (d["crop_um"][3] - d["crop_um"][1]))
    n_par = max(1, min(parallel or max(1, n_workers // 3), len(tasks)))
    threads = max(1, n_workers // n_par)
    common = dict(pair=pair, target_um=target_um or pre.target_um, cache_dir=str(cache_dir), blank_margin_um=blank_margin_um,
                  preset=pre, threads=threads, accept_check=has_nuclei(pair.nuclei_dir), n_check=n_check,
                  min_contrast_gain=min_contrast_gain)
    for tk in tasks:
        tk.update(common, **{"global": res0, "sample_dir": str(out / "samples" / tk["name"])})
    log.info("per-sample registration: %d samples, %d at a time x %d threads", len(tasks), n_par,
             threads)
    t1 = time.time()
    results = []
    with ProcessPoolExecutor(n_par, mp_context=mp.get_context("spawn"), initializer=_init_worker,
                             initargs=(threads,)) as ex:
        with main_script_hidden():
            futs = {ex.submit(_register_one, tk): tk["name"] for tk in tasks}
        for fu in as_completed(futs):
            name = futs[fu]
            try:
                r = fu.result()
                log.info("sample %s done in %.0f s: %s", name, r["seconds"],
                         "accepted" if r["accepted"] else "FALLBACK to global (%s)" % (
                             r["reason"] if "reason" in r else
                             "contrast %.2f vs global %.2f" % (r.get("contrast_sample", np.nan),
                                                              r.get("contrast_global", np.nan))))
            except BrokenProcessPool as e:
                raise RuntimeError("the system stopped a process that was registering a sample, most often because the memory ran out: "
                                   "give the job more memory or use fewer workers") from e
            except Exception as e:                       # one failed sample must not lose the rest
                log.error("sample %s failed (%s); the global transform is kept there", name, e)
                r = dict(name=name, accepted=False, error=str(e))
            results.append(r)
    timings["samples_s"] = time.time() - t1
    stitched = stitch(res0, results, polygons, feather_um)
    info = {r["name"]: {k: v for k, v in r.items() if k not in ("dx", "dy")} for r in results}
    stitched.samples = dict(per_sample=info, margin_um=margin_um, feather_um=feather_um,
                            parallel=n_par, threads_per_sample=threads,
                            n_accepted=int(sum(bool(r.get("accepted")) for r in results)))
    stitched.timings = dict(res0.timings, **timings)
    stitched.preset = pre.name
    stitched.stages = res0.stages                       # the whole-slide stages (valid stage dicts)
    stitched.samples["stages_per_sample"] = [s.to_dict() for s in pre.stages
                                             if s.kind in ("affine", "bspline")]
    if pre.refine:
        # one global translation, as for a whole-slide registration: measured on the stitched
        # transform (about 0.5 um here; skipping it left the per-sample result behind the whole-slide
        # one before the local step in half of the cases, applying it in 19 of 20 cases ahead)
        from ..qc.windows import refine_translation

        stitched = refine_translation(stitched, pair, workers=n_workers)
    stitched.save(out)
    return stitched


def affine_step(pair, preset, folder, geojson=None, in_px_um=XENIUM_PX_UM, workers=None, cache_dir=None, reuse=True):
    """The first step of both recipes: one affine for the slide, or one per sample polygon, stitched. With ``reuse``, a finished
    one in ``folder`` is used again if it was made from the same images and polygons."""
    folder, inputs = Path(folder), dict(pair.identity(), samples=polygons_id(geojson, in_px_um))
    if reuse and has_result(folder) and made_from(folder, inputs):
        log.info("using the affine step in %s again", folder)
        return load_result(folder)
    emptied(folder)
    if geojson:
        register_pair_samples(pair, geojson, folder, preset, in_px_um=in_px_um, workers=workers, cache_dir=cache_dir)
    else:
        register_pair(pair, preset, folder, workers=workers, cache_dir=cache_dir)
    write_json(folder / INPUTS, inputs)
    return load_result(folder)                  # as stored, so that a run that goes on later works with the same numbers


def register_samples(fixed_path, moving_path, geojson, out_dir, preset="he_dapi_affine", fixed_kind=None, moving_kind=None,
                     fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None, moving_pixel_size_um=None, **options):
    """``register_pair_samples`` for two paths."""
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um)
    return register_pair_samples(pair, geojson, out_dir, preset, **options)
