"""Scripts written for slidereg 0.3 keep running: its import paths, its argument lists, its command line."""
import importlib
import inspect
import subprocess
import sys

import pytest

import slidereg
from slidereg import _compat

# what scripts import: {old module: names}
USED = dict(finalexport=["export_final", "FINAL"], register=["load_result", "register", "register_paths"], loaders=["open_pyramid", "load_level", "Image"],
            nucleusreg=["register_nuclei", "refine_stage2", "fit_bspline", "stage2_vectors", "DEFAULTS", "STAGE2"], nucleimatch=["match_nuclei"],
            cellanchor=["contrast_table", "run_cell_anchor", "evaluate_independent", "CELL_ANCHOR"], apply=["load_xenium_polygons"],
            codexreg=["register_codex_two_stage", "CODEX_STAGE1", "CODEX_RESIDUAL"], codexmasks=["build_canonical_masks"], transform=["DisplacementField"],
            explorer=["export_explorer"], archive=["build_zarr_targz", "open_zarr_targz"], tissues=["segment_tissues", "edit_tissues"],
            mapping=["map_tissues", "apply_mapping"], samples=["register_samples", "stitch"], presets=["get_preset"], stages=["Affine", "BSpline"],
            parallel=["set_workers"], image=["Level"], orient=["OPS", "apply_op"], channels=["nuclear_channel"], prealign=["prealign"],
            geo=["XENIUM_PX_UM"], figure=["make_case_overlay_grid", "make_cell_outline_panels"], pyramid_cache=[])


def test_every_old_module_is_covered():
    assert set(USED) == set(_compat.MOVED)


@pytest.mark.parametrize("module", sorted(USED))
def test_old_import_paths(module):
    old = importlib.import_module(f"slidereg.{module}")
    for name in USED[module]:
        with pytest.warns(DeprecationWarning, match=f"slidereg.{module}"):
            assert getattr(old, name) is not None
    with pytest.raises(AttributeError, match="has no attribute 'nothing_like_this'"):
        old.nothing_like_this
    assert getattr(slidereg, module) is old or not inspect.ismodule(getattr(slidereg, module))      # slidereg.register is a function


def test_the_same_objects_under_both_paths():
    with pytest.warns(DeprecationWarning):
        from slidereg.finalexport import export_final
        from slidereg.nucleusreg import register_nuclei
        from slidereg.register import load_result
    assert (export_final, register_nuclei, load_result) == (slidereg.export_final, slidereg.register_nuclei, slidereg.load_result)


OLD_CALLS = [                                                                   # (old path, the arguments scripts pass)
    ("nucleusreg.refine_stage2", ("res", "x", "h", "DAPI", "hematoxylin", "out"), dict(moving_pixel_size_um=0.25, workers=12)),
    ("nucleimatch.match_nuclei", ("res", "x", "x", "h"), dict(moving_pixel_size_um=0.25, workers=4, search_um=14.0)),
    ("cellanchor.run_cell_anchor", ("x", "h", "stage2", "out"), dict(moving_pixel_size_um=0.25, workers=4)),
    ("cellanchor.evaluate_independent", ("out", "x", "h", "stage2"), dict(moving_pixel_size_um=0.25)),
    ("codexreg.register_codex_two_stage", ("x", "c", "base", "out"), dict(workers=4)),
    ("figure.make_case_overlay_grid", ("res", "x", "h", "g", "png"), dict(moving_pixel_size_um=0.25, size_um=120.0)),
    ("figure.make_cell_outline_panels", ("res", "x", "h", "g", "png"), dict(moving_pixel_size_um=0.25)),
    # every argument by position, up to one that comes after the images
    ("nucleimatch.match_nuclei", ("res", "x", "x", "h", 0, "hematoxylin", None, None, None, 0.25, 800.0), dict()),
    ("figure.make_case_overlay_grid", ("res", "x", "h", "g", "png", "DAPI", "hematoxylin", None, None, None, 0.25, 1.0, 90.0), dict()),
    ("figure.make_cell_outline_panels", ("res", "x", "h", "g", "png", None, None, "DAPI", None, None, 0.25, 1.0, 90.0), dict())]
LATER = {"nucleimatch.match_nuclei": dict(tile_um=800.0), "figure.make_case_overlay_grid": dict(in_px_um=1.0, size_um=90.0),
         "figure.make_cell_outline_panels": dict(in_px_um=1.0, size_um=90.0)}


@pytest.mark.parametrize("path, args, kwargs", OLD_CALLS, ids=[f"{c[0]}-{len(c[1])}" for c in OLD_CALLS])
def test_functions_with_new_arguments_still_take_the_old_ones(monkeypatch, path, args, kwargs):
    """The two images arrive in the new function as one ``Pair``; every other argument fits its signature."""
    seen = {}

    def new(name):
        signature = inspect.signature(getattr(importlib.import_module("slidereg." + name.rpartition(".")[0]), name.rpartition(".")[2]))

        def call(*a, **k):
            seen.update(signature.bind(*a, **k).arguments)
            return "done"
        return call if not name.endswith("get_preset") else slidereg.get_preset

    monkeypatch.setattr(_compat, "_new", new)
    module, _, name = path.partition(".")
    with pytest.warns(DeprecationWarning, match=f"new arguments under its new path, slidereg.{_compat.CHANGED[path]}"):
        old = getattr(importlib.import_module(f"slidereg.{module}"), name)
    assert old(*args, **kwargs) == "done"
    pair = seen["pair"]
    assert pair.fixed.path == "x" and pair.moving.path in ("h", "c")
    assert "moving_pixel_size_um" not in kwargs or pair.moving.px_um == 0.25
    if len(args) > 10:
        assert pair.moving.px_um == 0.25 and all(seen[k] == v for k, v in LATER[path].items())


def test_old_modules_behave_like_modules(monkeypatch):
    from slidereg.registration import cross_stain, fine, nuclei

    old = importlib.import_module("slidereg.nucleusreg")
    assert {"STAGE2", "register_nuclei", "refine_stage2", "fit_bspline"} <= set(dir(old)) and "np" not in dir(old)
    names = {}
    with pytest.warns(DeprecationWarning):
        exec("from slidereg.loaders import *", names)
    assert names["open_pyramid"] is slidereg.open_pyramid
    monkeypatch.setattr(fine, "STAGE2", fine.STAGE2)                            # put back afterwards
    for module in (cross_stain, nuclei):
        monkeypatch.setattr(module, "DEFAULTS", module.DEFAULTS)
    old.STAGE2 = dict(fine.STAGE2, spacing_um=60.0)                             # a setting changed there takes effect, as in 0.3
    old.DEFAULTS = dict(cross_stain.DEFAULTS, anchor_um=30.0)
    assert fine.STAGE2["spacing_um"] == 60.0 and cross_stain.DEFAULTS["anchor_um"] == nuclei.DEFAULTS["anchor_um"] == 30.0


def test_the_main_functions_keep_their_arguments():
    """The calls found in analysis scripts written for 0.3."""
    fits = lambda f, *a, **k: inspect.signature(f).bind(*a, **k)
    fits(slidereg.register_nuclei, "x", "c", "out", workers=4)
    fits(slidereg.register_nuclei, "x", "h", "out", geojson="g", moving_pixel_size_um=0.25, workers=12, cache_dir="c", stage2=True)
    fits(slidereg.export_final, "x", "h", "stage2", "out", slide="s", target_px_um=0.25, samples_geojson="g", workers=12, canonical_dir="c")
    fits(slidereg.export_explorer, "a.zarr.tar.gz", "out", cells="stage2", annotation="a.csv")
    fits(slidereg.segment_tissues, "x", "out")
    assert list(inspect.signature(slidereg.export_final).parameters)[:4] == ["xenium_dir", "target", "stage2_dir", "out_dir"]


def test_importing_slidereg_alone_warns_about_nothing():
    code = "import warnings; warnings.simplefilter('error', DeprecationWarning); import slidereg; assert 'slidereg.loaders' in __import__('sys').modules"
    subprocess.run([sys.executable, "-c", code], check=True, timeout=120)
