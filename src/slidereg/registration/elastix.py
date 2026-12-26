"""Intensity-based registration with elastix: orientation search, a list of stages, the transform as a field.

``fixed`` is the reference; ``moving`` is mapped onto it. Everything is in physical um. ``register_pair`` is the affine that
every nucleus-level registration starts from.
"""
from __future__ import annotations

import copy
import logging
import tempfile
import time
from pathlib import Path

import numpy as np

from ..core.field import DisplacementField
from ..core.image import Level, downsample_mean, to_itk
from ..core.orient import OPS, apply_op, oriented_shift
from ..core.result import BUNDLE, RegistrationResult
from ..io.source import Pair
from .prealign import density_fit, possible_overlap
from .prealign import prealign as find_position
from .presets import Preset, get_preset
from .stages import Affine, apply_overrides, stages_from_dicts

log = logging.getLogger("slidereg")

GOOD_FIT = 0.7              # correlation of the nuclear densities (``prealign.density_fit``) of a first alignment that is not doubted


def parse_orientation(op):
    """None | 'auto' | 'none' | (transpose, k) | 't,k' -> None | 'auto' | (bool, int)."""
    if op is None or op == "auto":
        return op
    if isinstance(op, str):
        if op == "none":
            return (False, 0)
        t, k = op.split(",")
        return (bool(int(t)), int(k))
    return (bool(op[0]), int(op[1]))


def write_parameter_file(pmap, path):
    """Write one elastix parameter map as a text file elastix/transformix can read back."""
    lines = [f'({k} {" ".join(chr(34) + str(v) + chr(34) for v in vals)})'
             for k, vals in pmap.items()]
    Path(path).write_text("\n".join(lines) + "\n")


def _run(fixed, moving, maps, log_dir=None):
    import itk

    po = itk.ParameterObject.New()
    for m in maps:
        po.AddParameterMap(m)
    kw = dict(parameter_object=po, log_to_console=False)
    if log_dir:
        Path(log_dir).mkdir(parents=True, exist_ok=True)
        kw.update(log_to_file=True, output_directory=str(log_dir))
    try:
        return itk.elastix_registration_method(fixed, moving, **kw)
    except RuntimeError as e:
        raise RuntimeError("elastix found no alignment of the two images. Do they show the same piece of tissue, in the right "
                           "channels and with the right pixel sizes?" + (f" Its log is in {log_dir}" if log_dir else "")) from e


def choose_orientation(fixed_lv: Level, moving_lv: Level, search_um=30.0, ops=OPS):
    """Affine at coarse resolution for each of the 8 orientations; score = NCC of the result.

    Returns (best_op, {op: score}, margin over the runner-up). Runs serially: elastix is itself
    multithreaded and not known to be re-entrant.
    """
    import itk

    fa, fs = downsample_mean(fixed_lv, search_um)
    ma, ms = downsample_mean(moving_lv, search_um)
    fixed = to_itk(fa, fs, fixed_lv.shift_um)
    fa_n = (fa - fa.mean()) / (fa.std() + 1e-6)
    probe = Affine(factors=(4, 2, 1), samples=4000, iters=200)

    def score(op):
        moving = to_itk(apply_op(ma, op), ms,
                        oriented_shift(moving_lv.shift_um, op, moving_lv.extent_um))
        po = itk.ParameterObject.New()
        m = probe.to_parameter_map(po, fs)
        m["WriteResultImage"] = ("true",)       # need the warped image to score it
        try:
            res, _ = _run(fixed, moving, [m])
        except RuntimeError:                    # nothing in common this way round
            return -np.inf
        r = itk.array_from_image(res)
        mask = r > 0
        if r.std() < 1e-6 or mask.sum() < 100:
            return -np.inf
        a, b = fa_n[mask], (r[mask] - r[mask].mean()) / (r[mask].std() + 1e-6)
        return float((a * b).mean())

    scores = {op: score(op) for op in ops}
    ranked = sorted(scores.items(), key=lambda kv: -kv[1])
    log.info("orientation scores (NCC): %s", [(o, round(s, 3)) for o, s in ranked])
    if ranked[0][1] == -np.inf:
        raise RuntimeError("the two images have nothing in common in any orientation. Do they show the same piece of tissue, in the "
                           "right channels and with the right pixel sizes?")
    return ranked[0][0], scores, ranked[0][1] - ranked[1][1]


def _shown_part(fixed: Level, moving_extent_um, t_um):
    """Rows and columns of the fixed image that an (oriented) moving one of this (Y, X) extent covers at the translation ``t_um``."""
    return tuple(slice(max(int(-t / fixed.spacing_um), 0), min(int((extent - t) / fixed.spacing_um) + 1, n))
                 for n, extent, t in zip(fixed.array.shape, moving_extent_um, t_um[::-1]))


def field_from_elastix(transform_parameter_object, moving_itk, extent_um, spacing_um=20.0,
                       origin_um=(0.0, 0.0)):
    """Sample the full transform chain on a coarse grid covering the fixed extent.

    extent_um = (Y, X) fixed-image extent. Grid nodes sit at origin + 0, s, 2s, ... (edge-based um;
    ``origin_um`` = (x, y) of the first node, non-zero for a crop of a larger image).
    """
    import itk

    ny = int(np.ceil(extent_um[0] / spacing_um)) + 2
    nx = int(np.ceil(extent_um[1] / spacing_um)) + 2
    po = itk.ParameterObject.New()
    for i in range(transform_parameter_object.GetNumberOfParameterMaps()):
        m = dict(transform_parameter_object.GetParameterMap(i))
        m["Size"] = (str(nx), str(ny))
        m["Spacing"] = (str(spacing_um), str(spacing_um))
        m["Origin"] = (str(origin_um[0]), str(origin_um[1]))
        po.AddParameterMap(m)
    # transformix writes deformationField.nii into its output directory (default: the cwd)
    with tempfile.TemporaryDirectory() as tmp:
        deform = itk.transformix_deformation_field(moving_itk, po, output_directory=tmp)
        arr = itk.array_from_image(deform).copy()    # (ny, nx, 2), displacement in (x, y)
    return DisplacementField(arr[..., 0].copy(), arr[..., 1].copy(), spacing_um,
                             (float(origin_um[0]), float(origin_um[1])))


def register(fixed: Level, moving: Level, preset="dapi_affine", stages=None, orientation="preset",
             field_spacing_um=None, qc=True, out_dir=None, overrides=(),
             prealign=None, save=True) -> RegistrationResult:
    """Register ``moving`` onto ``fixed`` with elastix.

    ``preset``: name or ``Preset``; gives the stages and how to find the orientation. ``stages``: list of ``Stage`` objects
    (or dicts) instead of the preset's. ``orientation``: 'preset', 'auto' (try the 8 flips and rotations), None or 'none' (as it
    is), or ``(transpose, k)``. ``overrides``: ``["affine.iters=500", ...]`` on top of the stages. ``field_spacing_um``: node
    spacing of the saved field; default 20 um, or a sixth of the last B-spline grid. ``qc``: compare patches through the saved
    field and store the result in ``result.qc``. ``prealign``: find the orientation and a first translation from the tissue
    silhouettes and the nuclear density before elastix starts (default: as the preset says, and always when the moving image shows
    only a part of the fixed one); needed where elastix alone would lock onto a similar-looking structure, as H&E against DAPI on
    a slide with many alike sections. ``save``: False leaves only elastix's log in ``out_dir``."""
    import itk

    pre = get_preset(preset) if not isinstance(preset, Preset) else preset.copy()
    st = stages if stages is not None else pre.stages
    if st and isinstance(st[0], dict):
        st = stages_from_dicts(st)
    st = apply_overrides(st, overrides)
    if not st:
        raise ValueError("at least one stage is required")
    orientation = pre.orientation if orientation == "preset" else parse_orientation(orientation)

    grids = [s.grid_um for s in st if s.kind == "bspline"]
    if field_spacing_um is None:
        field_spacing_um = 20.0 if not grids else min(20.0, min(grids) / 6)

    t = {}
    t0 = time.time()
    scores, op = {}, orientation
    partial = possible_overlap(fixed, moving) < 0.75            # the moving image shows only a part of the fixed one
    if prealign is None:
        prealign = pre.prealign or partial
    pa, t_pre = None, (0.0, 0.0)
    if prealign:
        pa = find_position(fixed, moving, "auto" if orientation == "auto" else (orientation or (False, 0)))
        op, t_pre, scores = pa.op, pa.t_um, pa.scores
        st = copy.deepcopy(st)
        st[0].init = "none"                 # the origin shift below is the initialisation
    elif orientation == "auto":
        op, scores, margin = choose_orientation(fixed, moving)
        if margin < 0.05:
            log.warning("orientation %s wins by only %.3f NCC; check the QC overlay", op, margin)
    elif orientation is None:
        op = (False, 0)
    t["orientation_s"] = time.time() - t0

    ms = oriented_shift(moving.shift_um, op, moving.extent_um)
    oriented = apply_op(moving.array, op)
    # the mutual information of a small overlap can beat that of the right one, so of a fixed image that is shown only in part
    # elastix gets just that part
    rows, cols = _shown_part(fixed, [n * moving.spacing_um for n in oriented.shape], t_pre) if pa and partial else (slice(0, None),) * 2
    fixed_itk = to_itk(fixed.array[rows, cols], fixed.spacing_um,
                       (fixed.shift_um[0] + fixed.origin_um[0] + cols.start * fixed.spacing_um,
                        fixed.shift_um[1] + fixed.origin_um[1] + rows.start * fixed.spacing_um))
    # a pre-alignment translation t (fixed p <-> moving p + t) is applied by moving the moving
    # image's origin by -t, so elastix starts near the solution; t is added back to the field
    moving_itk = to_itk(oriented, moving.spacing_um,
                        (ms[0] + moving.origin_um[0] - t_pre[0],
                         ms[1] + moving.origin_um[1] - t_pre[1]))

    t1 = time.time()
    po = itk.ParameterObject.New()
    first_linear = True
    maps = []
    for s in st:
        maps.append(s.to_parameter_map(po, fixed.spacing_um, first=first_linear))
        first_linear = False
    _, tp = _run(fixed_itk, moving_itk, maps,
                 log_dir=(Path(out_dir) / "elastix_log") if out_dir else None)
    t["registration_s"] = time.time() - t1

    t2 = time.time()
    fld = field_from_elastix(tp, moving_itk, fixed.extent_um, field_spacing_um,
                             fixed.origin_um)
    fld.dx = fld.dx + t_pre[0]
    fld.dy = fld.dy + t_pre[1]
    t["field_s"] = time.time() - t2

    res = RegistrationResult(
        op=op, field=fld, fixed_extent_um=fixed.extent_um, moving_extent_um=moving.extent_um,
        moving_px0_um=moving.px0_um, fixed_px0_um=fixed.px0_um, preset=pre.name,
        stages=[s.to_dict() for s in st], timings=t,
        orientation_scores={str(k): v for k, v in scores.items()},
        transform_maps=[{k: list(v) for k, v in dict(tp.GetParameterMap(i)).items()}
                        for i in range(tp.GetNumberOfParameterMaps())],
        prealign=({} if pa is None else dict(t_um=list(pa.t_um), score=pa.score,
                                             peak_ratio=pa.peak_ratio, by=pa.by)))

    if qc:
        from ..qc.windows import local_shifts, shift_summary, warp_level

        t3 = time.time()
        sh = local_shifts(fixed.array, warp_level(moving, res, fixed), fixed.spacing_um)
        res.qc = shift_summary(sh) if len(sh) else {"n": 0}
        t["qc_s"] = time.time() - t3
        if not res.qc["n"]:
            log.info("coarse QC left out: the tissue is too small for its patches of 256 px")
        elif res.qc["median_um"] > 2.0:
            log.warning("coarse QC: residual misalignment is large: %s", res.qc)
    t["total_s"] = time.time() - t0
    log.info("alignment done in %.0f s", t["total_s"])
    if out_dir and save:
        _save(res, out_dir)
    return res


def _save(res, out_dir):
    """The transform bundle, with elastix's own parameter files next to it."""
    folder = Path(out_dir) / BUNDLE / "elastix"
    folder.mkdir(parents=True, exist_ok=True)
    for i, m in enumerate(res.transform_maps):
        write_parameter_file(m, folder / f"TransformParameters.{i}.txt")
    res.save(out_dir)


def _register_checked(fixed, moving, preset, **kwargs):
    """``register``. It starts from the image centres unless the preset looks for the position first; where that does not lead to the
    same tissue (which may lie anywhere in its image), it looks for the position and registers once more. The better one counts."""
    try:
        first = register(fixed, moving, preset, **kwargs)
        fit = density_fit(fixed, moving, first)
        if first.prealign or fit >= GOOD_FIT:
            return first
        log.warning("the images do not fit yet (their nuclear densities correlate by %.2f); starting again from the position of the tissue", fit)
    except RuntimeError:
        if preset.prealign:
            raise
        first, fit = None, -1.0
        log.warning("no alignment from the image centres; starting again from the position of the tissue")
    second = register(fixed, moving, preset, **dict(kwargs, prealign=True))
    again = density_fit(fixed, moving, second)
    log.info("second alignment: the nuclear densities correlate by %.2f", again)
    return second if first is None or again > np.nan_to_num(fit, nan=-1.0) else first


def register_pair(pair, preset="dapi_affine", out_dir=None, target_um=None, refine=None, workers=None, cache_dir=None,
                  **kwargs) -> RegistrationResult:
    """Load both images of a ``Pair`` at the preset's registration resolution, then ``register``, a second time if the first
    alignment does not fit.

    Channels and target pixel size default to the preset's; ``kwargs`` go to ``register``. ``refine`` (default: the preset's)
    removes the global sub-pixel offset left by registering at a coarse level, measured at full resolution
    (``qc.windows.refine_translation``). ``cache_dir`` (default: ``out_dir/cache``) is where a reduced pyramid of a huge
    single-level RGB image is built once.
    """
    pre = get_preset(preset)
    pair = pair.with_channels(pre.fixed_channel, pre.moving_channel)
    if cache_dir is None and out_dir:
        cache_dir = Path(out_dir) / "cache"
    fx, mv = (im.load(target_um or pre.target_um, cache_dir, workers) for im in (pair.fixed, pair.moving))
    res = (register if "prealign" in kwargs else _register_checked)(fx, mv, pre, out_dir=out_dir, save=False, **kwargs)
    if pre.refine if refine is None else refine:
        from ..qc.windows import refine_translation

        res = refine_translation(res, pair, workers=workers)
    if out_dir:
        _save(res, out_dir)
    return res


def register_paths(fixed_path, moving_path, preset="dapi_affine", out_dir=None, fixed_kind=None, moving_kind=None,
                   fixed_channel=None, moving_channel=None, target_um=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                   refine=None, workers=None, cache_dir=None, **kwargs) -> RegistrationResult:
    """``register_pair`` for two paths."""
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um)
    return register_pair(pair, preset, out_dir, target_um, refine, workers, cache_dir, **kwargs)
