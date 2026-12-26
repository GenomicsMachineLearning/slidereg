"""Elastix recipes of the affine step: ``dapi_affine`` (the same kind of nuclear stain in both images) and
``he_dapi_affine`` (hematoxylin against a fluorescent nuclear stain)."""
from __future__ import annotations

import copy
from dataclasses import dataclass

from .stages import Affine, Similarity


@dataclass
class Preset:
    """A recipe for elastix: its stages, the pixel size to work at, and how to find a first position."""

    name: str
    description: str
    stages: list
    target_um: float = 0.85            # registration pixel size; the nearest pyramid level is used
    orientation: object = None         # None | 'auto' (try the 8 flips/rotations) | (transpose, k)
    fixed_channel: object = 0          # default channel spec for the fixed image
    moving_channel: object = 0         # default channel spec for the moving image
    refine: bool = False               # remove the global sub-pixel offset at full resolution
    prealign: bool = False             # orientation + translation from silhouettes before elastix
    notes: str = ""

    def copy(self):
        return copy.deepcopy(self)


def _dapi_affine():
    return Preset(
        name="dapi_affine",
        description="DAPI (fixed) <- DAPI (moving), affine only: orientation search (8 flips / rotations), affine, "
                    "full-resolution refine. The first step of `register-nuclei` for CODEX.",
        stages=[Affine(coarsest_um=50.0)],
        target_um=0.85, orientation="auto", fixed_channel="DAPI", moving_channel="DAPI", refine=True,
        notes="The B-splines come from register-nuclei (fitted to per-nucleus vectors), not from intensities.")


def _he_dapi_affine():
    return Preset(
        name="he_dapi_affine",
        description="H&E -> Xenium DAPI, affine only (similarity -> affine with the silhouette pre-alignment): the "
                    "starting point of the nucleus-level pipeline (`slidereg register-nuclei`), which replaces the "
                    "MI B-spline by a B-spline fitted to cell-centred patch offsets.",
        stages=[Similarity(coarsest_um=100.0, init="center_of_gravity"), Affine(coarsest_um=50.0)],
        target_um=0.85, orientation="auto", fixed_channel="DAPI", moving_channel="hematoxylin",
        refine=True, prealign=True,
        notes="The B-splines come from register-nuclei (fitted to patch offsets and per-nucleus vectors).")


_PRESETS = {f().name: f for f in (_dapi_affine, _he_dapi_affine)}


def list_presets():
    """{name: ``Preset``} of the recipes of the affine step."""
    return {n: f() for n, f in _PRESETS.items()}


def get_preset(name) -> Preset:
    """A fresh copy of a preset (safe to modify)."""
    if isinstance(name, Preset):
        return name.copy()
    if name not in _PRESETS:
        raise ValueError(f"unknown preset {name!r}; available: {sorted(_PRESETS)}")
    return _PRESETS[name]()
