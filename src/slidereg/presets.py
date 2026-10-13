"""Elastix recipes of the affine step of ``register-nuclei``: ``dapi_affine`` (CODEX target, DAPI vs DAPI) and
``he_dapi_affine`` (H&E target, hematoxylin vs DAPI). They also name the channels used by the later steps."""
from __future__ import annotations

import copy
from dataclasses import dataclass

from .stages import Affine, Similarity


@dataclass
class Preset:
    name: str
    description: str
    stages: list
    target_um: float = 0.85            # registration pixel size; the nearest pyramid level is used
    orientation: object = None         # None | 'auto' (try the 8 flips/rotations) | (transpose, k)
    fixed_channel: object = 0          # default channel spec for the fixed image
    moving_channel: object = 0         # default channel spec for the moving image
    refine: bool = False               # remove the global sub-pixel offset at full resolution
    prealign: bool = False             # silhouette-based orientation + translation before elastix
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
        notes="The H&E start of register-nuclei; the B-splines come from `nucleusreg`.")


_PRESETS = {f().name: f for f in (_dapi_affine, _he_dapi_affine)}


def list_presets():
    return {n: f() for n, f in _PRESETS.items()}


def get_preset(name) -> Preset:
    """A fresh copy of a preset (safe to modify)."""
    if isinstance(name, Preset):
        return name.copy()
    if name not in _PRESETS:
        raise KeyError(f"unknown preset {name!r}; available: {sorted(_PRESETS)}")
    return _PRESETS[name]()
