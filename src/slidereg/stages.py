"""Registration stages: small dataclasses that turn into elastix parameter maps.

A registration is an ordered list of stages, e.g. ``[Affine(), BSpline(grid_um=125)]``; each
stage starts from the previous stage's result. Every field is documented where it is defined.
Anything not covered by a field can be set (or overridden) with ``extra={"ElastixKey": "value"}``.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields
from typing import ClassVar, Optional

import numpy as np

_METRICS = {
    "mi": "AdvancedMattesMutualInformation",
    "ncc": "AdvancedNormalizedCorrelation",
    "msd": "AdvancedMeanSquares",
}
_SAMPLERS = {"random": "Random", "full": "Full", "grid": "Grid",
             "random_coordinate": "RandomCoordinate"}
_INITS = {"geometrical_center": "GeometricalCenter", "center_of_gravity": "CenterOfGravity"}


def physical_factors(spacing_um, coarsest_um):
    """Shrink schedule 2^n..1 whose coarsest level is >= coarsest_um per pixel.

    Defined physically, so the capture range does not shrink when registering at a finer pyramid
    level (a fixed 32x schedule at 0.85 um/px left an affine ~100 um off on a CODEX test slide).
    """
    n = max(0, int(np.ceil(np.log2(max(coarsest_um, spacing_um) / spacing_um))))
    return tuple(2 ** i for i in range(n, -1, -1))


@dataclass
class Stage:
    """Common settings. Subclasses set ``kind`` (the elastix transform) and their own defaults."""

    kind: ClassVar[str] = ""
    metric: str = "mi"                    # 'mi' | 'ncc' | 'msd'
    bins: int = 32                        # histogram bins (mi only)
    sampler: str = "random"               # 'random' | 'full' | 'grid' | 'random_coordinate'
    samples: int = 8000                   # spatial samples per iteration (not used by 'full')
    iters: int = 256                      # max optimiser iterations per resolution
    coarsest_um: float = 50.0             # coarsest pyramid level, um/px (ignored if factors set)
    factors: Optional[tuple] = None       # explicit shrink factors, e.g. (32, 16, 8, 4, 2, 1)
    init: str = "geometrical_center"      # first stage only: 'geometrical_center' |
    #                                       'center_of_gravity' | 'none'
    extra: dict = field(default_factory=dict)   # raw elastix overrides, applied last

    # -- elastix ------------------------------------------------------------------------
    def schedule(self, spacing_um):
        return tuple(self.factors) if self.factors else physical_factors(spacing_um,
                                                                         self.coarsest_um)

    def _base(self, po, kind, factors):
        m = po.GetDefaultParameterMap(kind, len(factors))
        m["Metric"] = (_METRICS[self.metric],)
        if self.metric == "mi":
            m["NumberOfHistogramBins"] = (str(self.bins),)
        m["ImageSampler"] = (_SAMPLERS[self.sampler],)
        if self.sampler.startswith("random"):
            m["NewSamplesEveryIteration"] = ("true",)
        m["Optimizer"] = ("AdaptiveStochasticGradientDescent",)
        m["AutomaticParameterEstimation"] = ("true",)
        m["WriteResultImage"] = ("false",)
        m["ResultImagePixelType"] = ("float",)
        m["DefaultPixelValue"] = ("0",)
        m["NumberOfResolutions"] = (str(len(factors)),)
        # Recursive (downsampling) pyramid with an explicit shrink schedule. The default smoothing
        # pyramid never downsamples, so an affine starts on nuclei-scale texture and locks onto a
        # local optimum (observed ~125 um off). A deep schedule gives tissue-scale capture range.
        m["FixedImagePyramid"] = ("FixedRecursiveImagePyramid",)
        m["MovingImagePyramid"] = ("MovingRecursiveImagePyramid",)
        m["ImagePyramidSchedule"] = tuple(str(f) for f in factors for _ in range(2))
        m["NumberOfSpatialSamples"] = (str(self.samples),)
        m["MaximumNumberOfIterations"] = (str(self.iters),)
        return m

    def to_parameter_map(self, po, spacing_um, first=True):
        raise NotImplementedError

    def _finish(self, m):
        for k, v in self.extra.items():
            m[k] = tuple(str(x) for x in v) if isinstance(v, (list, tuple)) else (str(v),)
        return m

    def to_dict(self):
        d = asdict(self)
        d["kind"] = self.kind
        return d


@dataclass
class _Linear(Stage):
    def to_parameter_map(self, po, spacing_um, first=True):
        # elastix ships no default map for "similarity": start from "affine", change the transform
        m = self._base(po, "affine" if self.kind == "similarity" else self.kind,
                       self.schedule(spacing_um))
        if self.kind == "similarity":
            m["Transform"] = ("SimilarityTransform",)
        if first and self.init != "none":
            m["AutomaticTransformInitialization"] = ("true",)
            m["AutomaticTransformInitializationMethod"] = (_INITS[self.init],)
        m["AutomaticScalesEstimation"] = ("true",)
        return self._finish(m)


@dataclass
class Translation(_Linear):
    kind: ClassVar[str] = "translation"


@dataclass
class Rigid(_Linear):
    kind: ClassVar[str] = "rigid"


@dataclass
class Similarity(_Linear):
    kind: ClassVar[str] = "similarity"


@dataclass
class Affine(_Linear):
    kind: ClassVar[str] = "affine"


@dataclass
class BSpline(Stage):
    """Free-form deformation on a regular control-point grid, refined over the resolutions."""

    kind: ClassVar[str] = "bspline"
    coarsest_um: float = 13.0
    samples: int = 10000
    grid_um: float = 125.0                # final control-point spacing in um
    bending_weight: float = 1.0           # weight of the bending-energy penalty (0 = none)

    def to_parameter_map(self, po, spacing_um, first=True):
        f = self.schedule(spacing_um)
        m = self._base(po, "bspline", f)
        m["FinalGridSpacingInPhysicalUnits"] = (str(self.grid_um),) * 2
        m["GridSpacingSchedule"] = tuple(str(2 ** (len(f) - 1 - i)) for i in range(len(f)))
        if self.bending_weight > 0:
            m["Registration"] = ("MultiMetricMultiResolutionRegistration",)
            m["Metric"] = (_METRICS[self.metric], "TransformBendingEnergyPenalty")
            m["Metric0Weight"] = ("1.0",)
            m["Metric1Weight"] = (str(self.bending_weight),)
        return self._finish(m)


STAGE_TYPES = {c.kind: c for c in (Translation, Rigid, Similarity, Affine, BSpline)}


def stages_from_dicts(items):
    """Build stages from dicts like ``{"kind": "affine", "iters": 512}`` (YAML/JSON friendly)."""
    out = []
    for d in items:
        d = dict(d)
        kind = d.pop("kind")
        if kind not in STAGE_TYPES:
            raise ValueError(f"unknown stage kind {kind!r}; use one of {sorted(STAGE_TYPES)}")
        cls = STAGE_TYPES[kind]
        valid = {f.name for f in fields(cls)}
        bad = set(d) - valid
        if bad:
            raise ValueError(f"{kind}: unknown parameter(s) {sorted(bad)}; valid: {sorted(valid)}")
        if d.get("factors") is not None:
            d["factors"] = tuple(d["factors"])
        out.append(cls(**d))
    return out


def apply_overrides(stages, overrides):
    """Apply ``["bspline.grid_um=60", "0.iters=512", "affine.extra.MaximumStepLength=1"]``.

    The first part selects stages by kind (all of that kind) or by integer position; values are
    parsed as YAML scalars/lists. Returns a new list, leaving the input untouched.
    """
    import copy

    import yaml

    out = copy.deepcopy(list(stages))
    for ov in overrides:
        key, _, val = ov.partition("=")
        if not _:
            raise ValueError(f"override {ov!r} must look like stage.param=value")
        sel, _, rest = key.partition(".")
        targets = [out[int(sel)]] if sel.lstrip("-").isdigit() else [s for s in out if s.kind == sel]
        if not targets:
            raise ValueError(f"override {ov!r}: no stage matches {sel!r} (stages: "
                             f"{[s.kind for s in out]})")
        value = yaml.safe_load(val)
        for s in targets:
            if rest.startswith("extra."):
                s.extra[rest[len("extra."):]] = value
            elif rest in {f.name for f in fields(s)}:
                setattr(s, rest, tuple(value) if rest == "factors" and value is not None else value)
            else:
                raise ValueError(f"override {ov!r}: {s.kind} has no parameter {rest!r}")
    return out
