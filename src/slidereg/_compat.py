"""The import paths of slidereg 0.3 keep working (``slidereg.loaders``, ``slidereg.nucleusreg`` ...).

Each old module is a stand-in that looks the name up in its new module and says where it went (DeprecationWarning). The
functions below have new arguments (a ``Pair`` of images in place of eight separate ones); under their old path they still
take the old ones. To drop this support, delete this file and its two lines in ``__init__``.
"""
from __future__ import annotations

import importlib
import sys
import warnings
from types import ModuleType

from .core.polygons import XENIUM_PX_UM
from .io.source import Pair

# old module -> the new modules that hold its names
MOVED = dict(
    apply=["io.xenium"],
    archive=["io.archive"],
    cellanchor=["refine.cell_anchor"],
    channels=["core.channels"],
    codexmasks=["export.masks", "core.compose"],
    codexreg=["registration.same_stain"],
    explorer=["export.explorer"],
    figure=["qc.figures"],
    finalexport=["export.final", "export.archives", "export.figures", "export.polygons", "export.protein", "export.report",
                 "export.samples", "export.sdata", "export.tables", "export.transcripts", "export.warp", "refine.clusters",
                 "refine.relax", "core.labels"],
    geo=["core.polygons", "io.xenium"],
    image=["core.image"],
    loaders=["io.images"],
    mapping=["tissue.mapping", "tissue.propose", "tissue.readers", "tissue.figures"],
    nucleimatch=["registration.matching"],
    nucleusreg=["registration.nuclei", "registration.cross_stain", "registration.fine", "registration.heldout",
                "registration.bspline", "registration.anchors"],
    orient=["core.orient"],
    parallel=["core.parallel"],
    prealign=["registration.prealign"],
    presets=["registration.presets"],
    pyramid_cache=["io.pyramid_cache"],
    register=["registration.elastix", "core.result"],
    samples=["registration.samples"],
    stages=["registration.stages"],
    tissues=["tissue.segment", "tissue.edit", "tissue.stack"],
    transform=["core.field", "registration.elastix"],
)

# functions of this file with the arguments of 0.3 -> the functions with new arguments that they call
CHANGED = {
    "codexreg.register_codex_two_stage": "registration.same_stain.fit_two_bsplines",
    "nucleusreg.refine_stage2": "registration.fine.refine_stage2",
    "nucleimatch.match_nuclei": "registration.matching.match_nuclei",
    "cellanchor.run_cell_anchor": "refine.cell_anchor.run_cell_anchor",
    "cellanchor.evaluate_independent": "refine.cell_anchor.evaluate_independent",
    "figure.make_case_overlay_grid": "qc.figures.make_case_overlay_grid",
    "figure.make_cell_outline_panels": "qc.figures.make_cell_outline_panels",
}
PACKAGE = ["codexreg.register_codex_two_stage", "cellanchor.run_cell_anchor", "cellanchor.evaluate_independent"]    # slidereg.<name>


def _new(name):
    """The function ``name`` = 'registration.fine.refine_stage2' of the new layout."""
    module, _, function = name.rpartition(".")
    return getattr(importlib.import_module(f"slidereg.{module}"), function)


# ------------------------------------------------------------------------------------------- functions with their old arguments
def register_codex_two_stage(xenium_dir, codex_path, base_dir, out_dir, fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None,
                             moving_pixel_size_um=None, workers=None, p1=None, p2=None, stage2=True):
    pair = Pair.of(xenium_dir, codex_path, "DAPI", "DAPI", fixed_kind, moving_kind, fixed_pixel_size_um, moving_pixel_size_um)
    return _new(CHANGED["codexreg.register_codex_two_stage"])(pair, base_dir, out_dir, workers, p1, p2, stage2)


def refine_stage2(res1, fixed_path, moving_path, fixed_channel, moving_channel, out_dir, fixed_kind=None, moving_kind=None,
                  fixed_pixel_size_um=None, moving_pixel_size_um=None, p2=None, workers=None, reuse_vectors=True):
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um)
    return _new(CHANGED["nucleusreg.refine_stage2"])(res1, pair, out_dir, p2, workers, reuse_vectors)


def match_nuclei(res, xenium_dir, fixed_path, moving_path, fixed_channel=0, moving_channel="hematoxylin", fixed_kind=None,
                 moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None, *more, **options):
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um, nuclei=xenium_dir)
    return _new(CHANGED["nucleimatch.match_nuclei"])(res, pair, *more, **options)


def _anchor_pair(xenium_dir, moving_path, fixed_kind, moving_kind, fixed_pixel_size_um, moving_pixel_size_um, preset):
    pre = _new("registration.presets.get_preset")(preset)
    return Pair.of(xenium_dir, moving_path, pre.fixed_channel, pre.moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um)


def run_cell_anchor(xenium_dir, moving_path, stage2_dir, out_dir, fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None,
                    moving_pixel_size_um=None, workers=None, reuse=True, null_control=True, wide_check=True, preset="he_dapi_affine",
                    **params):
    pair = _anchor_pair(xenium_dir, moving_path, fixed_kind, moving_kind, fixed_pixel_size_um, moving_pixel_size_um, preset)
    return _new(CHANGED["cellanchor.run_cell_anchor"])(pair, stage2_dir, out_dir, workers, reuse, **params)


def evaluate_independent(out_dir, xenium_dir, moving_path, stage2_dir, moving_kind=None, moving_pixel_size_um=None, fixed_kind=None,
                         fixed_pixel_size_um=None, workers=None, p=None, preset="he_dapi_affine"):
    pair = _anchor_pair(xenium_dir, moving_path, fixed_kind, moving_kind, fixed_pixel_size_um, moving_pixel_size_um, preset)
    return _new(CHANGED["cellanchor.evaluate_independent"])(pair, stage2_dir, out_dir, workers, p)


def make_case_overlay_grid(res, fixed_path, moving_path, geojson, out_png, fixed_channel="DAPI", moving_channel="hematoxylin",
                           fixed_kind=None, moving_kind=None, fixed_pixel_size_um=None, moving_pixel_size_um=None, *more, **options):
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um)
    return _new(CHANGED["figure.make_case_overlay_grid"])(res, pair, geojson, out_png, *more, **options)


def make_cell_outline_panels(res, xenium_dir, moving_path, geojson, out_png, centres=None, cases=None, fixed_channel="DAPI",
                             fixed_kind=None, moving_kind=None, moving_pixel_size_um=None, in_px_um=XENIUM_PX_UM, size_um=120.0,
                             n_panels=6, seed=0, dpi=130, moving_channel="hematoxylin"):
    pair = Pair.of(xenium_dir, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, None, moving_pixel_size_um)
    return _new(CHANGED["figure.make_cell_outline_panels"])(res, pair, geojson, out_png, centres, cases, in_px_um, size_um, n_panels,
                                                            seed, dpi)


# --------------------------------------------------------------------------------------------------------------- the stand-ins
class _OldModule(ModuleType):
    def __getattr__(self, name):
        old = self.__name__.rpartition(".")[2]
        if name == "__all__":                                                   # from slidereg.<old> import *
            return dir(self)
        if name.startswith("__"):
            raise AttributeError(name)
        if f"{old}.{name}" in CHANGED:
            _warn(f"slidereg.{old}.{name} has new arguments under its new path, slidereg.{CHANGED[f'{old}.{name}']}")
            return globals()[name]
        module = self._home(name)
        if not module:
            raise AttributeError(f"module 'slidereg.{old}' (slidereg 0.3) has no attribute {name!r}")
        _warn(f"slidereg.{old} is now {module.__name__}: import {name} from there")
        return getattr(module, name)

    def __setattr__(self, name, value):
        """A setting that is changed here is changed where it is used."""
        holders = [] if name.startswith("__") else [m for m in self._modules() if hasattr(m, name)]
        for module in holders:
            setattr(module, name, value)
        if not holders:
            super().__setattr__(name, value)

    def __dir__(self):
        return sorted({n for m in self._modules() for n, v in vars(m).items() if not n.startswith("_") and not isinstance(v, ModuleType)
                       and getattr(v, "__module__", m.__name__) == m.__name__})

    def _modules(self):
        return [importlib.import_module(f"slidereg.{m}") for m in MOVED[self.__name__.rpartition(".")[2]]]

    def _home(self, name):
        """The new module that holds ``name``."""
        return next((m for m in self._modules() if hasattr(m, name)), None)


def _warn(text):
    warnings.warn(text, DeprecationWarning, stacklevel=3)


def package_getattr(name):
    """``slidereg.loaders`` and the functions that left the package's top level."""
    if name in MOVED:
        return sys.modules[f"slidereg.{name}"]
    for old in PACKAGE:
        if old.endswith(f".{name}"):
            _warn(f"slidereg.{name} has new arguments under its new path, slidereg.{CHANGED[old]}")
            return globals()[name]
    raise AttributeError(f"module 'slidereg' has no attribute {name!r}")


for _name in MOVED:
    sys.modules[f"slidereg.{_name}"] = _OldModule(f"slidereg.{_name}", f"slidereg 0.3 path of {', '.join(MOVED[_name])}")
