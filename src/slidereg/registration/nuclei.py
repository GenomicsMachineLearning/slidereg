"""``register_nuclei``: one moving image onto one fixed image, down to single nuclei. Picks the recipe from the stains.

========================  ==========================================  =====================================================
fixed and moving stain    recipe (``modality``)                       steps
========================  ==========================================  =====================================================
DAPI and hematoxylin      ``cross_stain.register_cross_stain`` (he)   affine, B-spline on patch offsets, B-spline on nuclei
the same kind in both     ``same_stain.register_same_stain`` (codex)  affine, two B-splines on nuclei (100 um, 30 um)
========================  ==========================================  =====================================================
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

from ..core.names import check_names
from ..core.polygons import XENIUM_PX_UM, read_polygons, sample_polygons
from ..core.record import read_json
from ..core.result import BUNDLE
from ..io.source import Pair
from ..io.xenium import has_nuclei
from .cross_stain import DEFAULTS, register_cross_stain
from .same_stain import register_same_stain

log = logging.getLogger("slidereg")

MODALITIES = ("he", "codex")
HE_SETTINGS = dict(affine_dir=None, refit_all=False, qc_max_nuclei=100_000, matcher_diagnostic=True, **DEFAULTS)


def choose_modality(pair):
    """'codex' when both images show the same kind of nuclear stain (two fluorescence or two RGB images), else 'he'."""
    return "codex" if pair.fixed.full().rgb == pair.moving.full().rgb else "he"


def recipe(pair, modality=None, **given):
    """All settings for a pair: the recipe that its stains call for (or ``modality``), its defaults, and what is ``given``."""
    modality = modality or choose_modality(pair)
    if modality not in MODALITIES:
        raise ValueError(f"modality must be one of {MODALITIES}, got {modality!r}")
    settings = HE_SETTINGS if modality == "he" else dict(affine_dir=None)
    if unknown := sorted(set(given) - set(settings)):
        raise TypeError(f"{', '.join(unknown)}: no setting of the {modality} recipe, which has {', '.join(settings)}")
    return dict(settings, **given, modality=modality)


def register_nuclei(fixed_path, moving_path, out_dir, geojson=None, no_crop=False, fixed_kind=None, moving_kind=None,
                    fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
                    cache_dir=None, workers=None, affine_dir=None, refit_all=False, qc_max_nuclei=100_000,
                    matcher_diagnostic=True, reuse_measurements=True, stage2=True, modality=None, mapping=None,
                    allow_unverified=False, nuclei=None, in_px_um=None, **params):
    """Register the moving image (H&E, CODEX, IHC ...) onto the fixed one (usually a Xenium run), down to single nuclei.

    ``geojson``: sample polygons, one affine per sample, stitched into one transform (not used with ``no_crop``); their
    coordinates are full-resolution pixels of the fixed image, ``in_px_um`` um each (default 0.2125, a Xenium pixel, or the
    fixed image's own pixel size when it is no Xenium run). ``mapping``: CSV that gives these polygons their sample ids
    (``tissue.mapping``; the named polygons are written to ``out_dir/samples.geojson``). ``nuclei``: folder with the nucleus
    outlines of the fixed image in the Xenium layout; needed when the fixed image is no Xenium run
    (``registration.nucleus_masks``). ``modality``: 'he' | 'codex', default from the images. ``affine_dir``: reuse the output of
    an earlier affine step. ``params`` override the settings of the cross-stain recipe (``cross_stain.DEFAULTS``); the same-stain
    recipe has none, so it leaves them out with a warning.
    ``reuse_measurements``: a run in the folder of an earlier one uses each of its finished steps again whose inputs are still
    the same; False measures everything anew.

    Writes to ``out_dir``: ``affine/``, ``stage2/`` (the final transform, input of ``export-final``), the transform before
    it (``transform/`` or ``stage1/``) and ``nucleus_registration.json``. Returns (result, QC table or None, report)."""
    from ..tissue.mapping import named_polygons

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    geojson = named_polygons(geojson, mapping, out / "samples.geojson", allow_unverified)
    polygons = None if no_crop or not geojson else read_polygons(geojson)
    check_names(p["properties"]["name"] for p in polygons or [])
    pair = Pair.of(fixed_path, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind, fixed_pixel_size_um,
                   moving_pixel_size_um, nuclei)
    if not has_nuclei(pair.nuclei_dir):
        raise FileNotFoundError(f"{pair.nuclei_dir}: no nucleus_boundaries.parquet. The fixed image must be a Xenium run, or give "
                                "the folder with its nucleus outlines: --nuclei, in Python nuclei= (`slidereg segment-nuclei` makes one)")
    pair = pair.with_nuclear_channels()
    modality = modality or choose_modality(pair)
    if modality == "codex" and (unused := [k for k in params if k in DEFAULTS]):
        log.warning("not used, because only the he recipe has them and this pair calls for the codex recipe: %s", ", ".join(unused))
        params = {k: v for k, v in params.items() if k not in DEFAULTS}
    recipe(pair, modality, **params)                                            # raises an error for unknown settings
    if in_px_um is None:
        fixed = pair.fixed.full()
        in_px_um = XENIUM_PX_UM if fixed.kind == "xenium" else fixed.px0_um
    if polygons:
        _check_polygons(polygons, in_px_um, pair.nuclei_dir)
    if reuse_measurements:
        _check_03(out, pair)
    common = dict(geojson=polygons, in_px_um=in_px_um, workers=workers, affine_dir=affine_dir, stage2=stage2, cache_dir=cache_dir)
    if modality == "codex":
        return register_same_stain(pair, out, reuse_measurements=reuse_measurements, **common)
    return register_cross_stain(pair, out, refit_all=refit_all, qc_max_nuclei=qc_max_nuclei,
                                matcher_diagnostic=matcher_diagnostic, reuse_measurements=reuse_measurements, **common, **params)


def _check_polygons(polygons, in_px_um, nuclei_dir):
    """Stop when no nucleus lies in any sample polygon. Every sample would silently keep the alignment of the whole slide."""
    import pandas as pd
    import shapely

    corners = pd.read_parquet(Path(nuclei_dir) / "nucleus_boundaries.parquet", columns=["vertex_x", "vertex_y"])
    samples = sample_polygons(polygons, in_px_um).values()
    hit = lambda points: any(shapely.contains_xy(g, *points.values.T).any() for g in samples)
    if not hit(corners.sample(min(len(corners), 50_000), random_state=0)) and not hit(corners):           # a small sample needs all of them
        raise ValueError(f"no nucleus lies in any of the sample polygons. They must be drawn on the fixed image (for `register`: on the Xenium "
                         f"run, if there is one), and one unit is taken as {in_px_um} um (--in-px-um; 0.2125: Xenium pixels, 1: um)")


def _check_03(out, pair):
    """Finished steps of slidereg 0.3 are used as they are. They do not tell their images, only how large these were."""
    images = dict(fixed=pair.fixed.full(), moving=pair.moving.full())
    for step in ("affine", "stage1", "stage2", "."):
        made = read_json(out / step / BUNDLE / "transform.json")
        if made is None or tuple(map(int, made["slidereg_version"].split(".")[:2])) >= (0, 4):
            continue
        for side, im in images.items():
            if not (np.allclose(made[f"{side}_extent_um"], im.extent_um, atol=2 * im.px0_um, rtol=1e-3)
                    and np.isclose(made[f"{side}_px0_um"], im.px0_um, rtol=1e-3)):
                raise ValueError(f"{out} holds the registration of other images, made with slidereg {made['slidereg_version']}: use a new output folder")
        log.warning("%s holds a registration made with slidereg %s. It is used as it is; to register again (0.4 also matches the nuclei "
                    "near the upper and left border), give a new output folder", out, made["slidereg_version"])
        return
