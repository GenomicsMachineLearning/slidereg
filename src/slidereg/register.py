"""Registration driver: orientation search, a list of elastix stages, field sampling, QC.

``fixed`` is the reference; ``moving`` is mapped onto it. Everything is in physical um.
"""
from __future__ import annotations

import copy
import json
import logging
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .image import Level, downsample_mean, to_itk
from .loaders import load_level
from .orient import OPS, apply_op, oriented_shift
from .presets import Preset, get_preset
from .stages import Affine, Stage, apply_overrides, stages_from_dicts
from .transform import DisplacementField, field_from_elastix

log = logging.getLogger("slidereg")

BUNDLE = "transform"                      # sub-directory of an output dir holding the transform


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
    return itk.elastix_registration_method(fixed, moving, **kw)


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
        res, _ = _run(fixed, moving, [m])
        r = itk.array_from_image(res)
        mask = r > 0
        if r.std() < 1e-6 or mask.sum() < 100:
            return -np.inf
        a, b = fa_n[mask], (r[mask] - r[mask].mean()) / (r[mask].std() + 1e-6)
        return float((a * b).mean())

    scores = {op: score(op) for op in ops}
    ranked = sorted(scores.items(), key=lambda kv: -kv[1])
    log.info("orientation scores (NCC): %s", [(o, round(s, 3)) for o, s in ranked])
    return ranked[0][0], scores, ranked[0][1] - ranked[1][1]


@dataclass
class RegistrationResult:
    """The transform T: fixed um -> oriented-moving um, plus what is needed to apply it."""

    op: tuple                         # orientation applied to the moving array before elastix
    field: DisplacementField          # T sampled on a coarse grid (the only thing apply needs)
    fixed_extent_um: tuple            # (Y, X)
    moving_extent_um: tuple           # (Y, X) of the ORIGINAL (un-oriented) moving image
    moving_px0_um: float
    fixed_px0_um: float
    preset: str = ""
    stages: list = field(default_factory=list)       # stage dicts (what was run)
    timings: dict = field(default_factory=dict)
    orientation_scores: dict = field(default_factory=dict)
    transform_maps: list = field(default_factory=list)   # elastix parameter maps
    qc: dict = field(default_factory=dict)
    refinement: dict = field(default_factory=dict)       # global shift applied by ``refine``
    prealign: dict = field(default_factory=dict)         # silhouette pre-alignment (if used)
    samples: dict = field(default_factory=dict)          # per-sample registration info (if used)

    # -- applying the transform ----------------------------------------------------------
    def to_moving_um(self, x_um, y_um):
        """Fixed-frame um -> ORIGINAL moving-image um (orientation undone)."""
        from .orient import oriented_to_original_um

        X, Y = self.field(x_um, y_um)
        return oriented_to_original_um(X, Y, self.op, self.moving_extent_um)

    def to_moving_px(self, x_um, y_um, px_um=None, shift_um=(0.0, 0.0)):
        """Fixed-frame um -> continuous moving pixel coords (edge-based) at ``px_um`` um/px
        (default: the moving image's scale0 pixel size). ``shift_um`` is the (x, y) grid shift of
        a calibrated pyramid level (``Image.shift_um``); scale0 has none."""
        xo, yo = self.to_moving_um(x_um, y_um)
        px = px_um or self.moving_px0_um
        return (xo - shift_um[0]) / px, (yo - shift_um[1]) / px

    # -- persistence ---------------------------------------------------------------------
    def save(self, out_dir, elastix_params=None):
        """Write the transform bundle to ``out_dir/transform``: field.npz, transform.json and
        (if given) the elastix parameter files."""
        from . import __version__

        b = Path(out_dir) / BUNDLE
        b.mkdir(parents=True, exist_ok=True)
        self.field.save(b / "field.npz")
        meta = dict(
            slidereg_version=__version__,
            convention=("T maps fixed edge-based um -> oriented-moving edge-based um: "
                        "T(p) = p + D(p). `op` = (transpose, k): oriented = rot90(arr.T if "
                        "transpose else arr, k)."),
            op=list(self.op), fixed_extent_um=list(self.fixed_extent_um),
            moving_extent_um=list(self.moving_extent_um), moving_px0_um=self.moving_px0_um,
            fixed_px0_um=self.fixed_px0_um, preset=self.preset, stages=self.stages,
            timings=self.timings,
            orientation_scores={str(k): v for k, v in self.orientation_scores.items()},
            transform_maps=self.transform_maps, qc=self.qc, refinement=self.refinement,
            prealign=self.prealign, samples=self.samples,
            field_is_authoritative=("field.npz is the transform that apply/export/qc use. The "
                                    "elastix parameter maps describe only the elastix stages; "
                                    "refinements, local corrections and per-sample stitching "
                                    "change field.npz only."))
        (b / "transform.json").write_text(json.dumps(meta, indent=1))
        if elastix_params is not None:
            e = b / "elastix"
            e.mkdir(exist_ok=True)
            for i in range(elastix_params.GetNumberOfParameterMaps()):
                write_parameter_file(dict(elastix_params.GetParameterMap(i)),
                                     e / f"TransformParameters.{i}.txt")


def load_result(out_dir) -> RegistrationResult:
    """Load a bundle written by ``register`` (accepts the output dir or its transform/ folder)."""
    b = Path(out_dir)
    if (b / BUNDLE).is_dir():
        b = b / BUNDLE
    m = json.loads((b / "transform.json").read_text())
    return RegistrationResult(
        op=tuple(m["op"]), field=DisplacementField.load(b / "field.npz"),
        fixed_extent_um=tuple(m["fixed_extent_um"]), moving_extent_um=tuple(m["moving_extent_um"]),
        moving_px0_um=m["moving_px0_um"], fixed_px0_um=m["fixed_px0_um"],
        preset=m.get("preset", ""), stages=m.get("stages", []), timings=m.get("timings", {}),
        orientation_scores=m.get("orientation_scores", {}),
        transform_maps=m.get("transform_maps", []), qc=m.get("qc", {}),
        refinement=m.get("refinement", {}), prealign=m.get("prealign", {}),
        samples=m.get("samples", {}))


def register(fixed: Level, moving: Level, preset="dapi_affine", stages=None, orientation="preset",
             field_spacing_um=None, qc=True, out_dir=None, overrides=(),
             prealign=None) -> RegistrationResult:
    """Register ``moving`` onto ``fixed``.

    preset:      name or ``Preset``; supplies default stages and orientation handling.
    stages:      list of ``Stage`` objects (or dicts) replacing the preset's stages.
    orientation: 'preset' (use the preset's), 'auto' (search the 8 flips/rotations), None/'none'
                 (identity) or an explicit ``(transpose, k)``.
    overrides:   ``["bspline.grid_um=60", ...]`` applied on top of the stages.
    field_spacing_um: sampling of the saved field; default min(20, final B-spline grid / 6).
    qc:          run the coarse patch QC through the saved field and store it in ``result.qc``.
    prealign:    True/False/None (the preset's). Find the orientation and a first translation from
                 tissue silhouettes (see ``prealign``), then let elastix refine from there. Use it
                 when the intensity registration locks onto a wrong, similar-looking structure
                 (e.g. H&E vs DAPI on a slide of many alike sections).
    """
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
    do_pre = pre.prealign if prealign is None else prealign
    pa, t_pre = None, (0.0, 0.0)
    if do_pre:
        from .prealign import prealign as _prealign

        pa = _prealign(fixed, moving, "auto" if orientation == "auto" else (orientation or (False, 0)))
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
    fixed_itk = to_itk(fixed.array, fixed.spacing_um,
                       (fixed.shift_um[0] + fixed.origin_um[0], fixed.shift_um[1] + fixed.origin_um[1]))
    # a pre-alignment translation t (fixed p <-> moving p + t) is applied by moving the moving
    # image's origin by -t, so elastix starts near the solution; t is added back to the field
    moving_itk = to_itk(apply_op(moving.array, op), moving.spacing_um,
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
                                             peak_ratio=pa.peak_ratio)))

    if qc:
        from .qc import local_shifts, shift_summary, warp_level

        t3 = time.time()
        sh = local_shifts(fixed.array, warp_level(moving, res, fixed), fixed.spacing_um)
        res.qc = shift_summary(sh) if len(sh) else {"n": 0}
        t["qc_s"] = time.time() - t3
        if res.qc.get("n", 0) == 0 or res.qc["median_um"] > 2.0:
            log.warning("coarse QC: residual misalignment is large or unmeasurable: %s", res.qc)
    t["total_s"] = time.time() - t0
    log.info("timings %s", t)
    if out_dir:
        res.save(out_dir, tp)
    return res


def register_paths(fixed_path, moving_path, preset="dapi_affine", out_dir=None,
                   fixed_kind=None, moving_kind=None, fixed_channel=None, moving_channel=None,
                   target_um=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                   refine=None, workers=None, cache_dir=None,
                   **kwargs) -> RegistrationResult:
    """Load both images at the preset's registration resolution, then ``register``.

    Channel, target pixel size and kinds default to the preset's; ``kwargs`` go to ``register``.
    ``refine`` (default: the preset's) removes the global sub-pixel offset left by registering at
    a coarse level, measured at full resolution (see ``qc.refine_translation``). ``workers`` sets the
    thread count of the thread pools (default: ``slidereg.default_workers()``). ``cache_dir`` (default:
    ``out_dir/cache``) is where a reduced pyramid of a huge single-level RGB image is built once.
    """
    pre = get_preset(preset)
    tgt = target_um or pre.target_um
    fch = fixed_channel if fixed_channel is not None else pre.fixed_channel
    mch = moving_channel if moving_channel is not None else pre.moving_channel
    if cache_dir is None and out_dir:
        cache_dir = Path(out_dir) / "cache"
    fx = load_level(fixed_path, fixed_kind, tgt, fch, fixed_pixel_size_um, cache_dir=cache_dir,
                    workers=workers)
    mv = load_level(moving_path, moving_kind, tgt, mch, moving_pixel_size_um, cache_dir=cache_dir,
                    workers=workers)
    res = register(fx, mv, pre, out_dir=out_dir, **kwargs)
    if pre.refine if refine is None else refine:
        from .qc import refine_translation

        res = refine_translation(res, fixed_path, moving_path, fch, mch, fixed_kind, moving_kind,
                                 fixed_pixel_size_um, moving_pixel_size_um, workers=workers)
    if out_dir:
        res.save(out_dir)
    return res
