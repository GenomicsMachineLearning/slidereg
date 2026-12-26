"""The result of a registration: the transform, the geometry of both images, and the folder it is saved in."""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .._version import __version__
from .field import DisplacementField
from .orient import oriented_to_original_um
from .record import write_json

BUNDLE = "transform"                      # sub-directory of an output dir holding the transform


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
    prealign: dict = field(default_factory=dict)         # first alignment by silhouettes (if used)
    samples: dict = field(default_factory=dict)          # per-sample registration info (if used)

    # -- applying the transform ----------------------------------------------------------
    def to_moving_um(self, x_um, y_um):
        """Fixed-frame um -> ORIGINAL moving-image um (orientation undone)."""
        X, Y = self.field(x_um, y_um)
        return oriented_to_original_um(X, Y, self.op, self.moving_extent_um)

    def to_moving_px(self, x_um, y_um, px_um=None, shift_um=(0.0, 0.0)):
        """Fixed-frame um -> continuous moving pixel coords (edge-based) at ``px_um`` um/px
        (default: the moving image's scale0 pixel size). ``shift_um`` is the (x, y) grid shift of
        a calibrated pyramid level (``Image.shift_um``); scale0 has none."""
        xo, yo = self.to_moving_um(x_um, y_um)
        px = px_um or self.moving_px0_um
        return (xo - shift_um[0]) / px, (yo - shift_um[1]) / px

    def fingerprint(self):
        """A short text that changes when the transform changes: it tells whether something was measured under this one."""
        h = hashlib.sha1(repr([list(self.op), float(self.field.spacing_um), [float(o) for o in self.field.origin_um]]).encode())
        for d in (self.field.dx, self.field.dy):                               # as stored (float32), to 0.01 um
            h.update((np.round(np.asarray(d, np.float32).astype(float), 2) + 0.0).tobytes())
        return h.hexdigest()[:16]

    # -- persistence ---------------------------------------------------------------------
    def save(self, out_dir):
        """Write the transform bundle to ``out_dir/transform``: field.npz and transform.json. Returns that folder."""
        b = Path(out_dir) / BUNDLE
        b.mkdir(parents=True, exist_ok=True)
        (b / "transform.json").unlink(missing_ok=True)                             # written last: it marks the folder as whole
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
        write_json(b / "transform.json", meta)
        return b


def has_result(out_dir):
    """True if a whole transform is saved in ``out_dir``."""
    return (Path(out_dir) / BUNDLE / "transform.json").exists()


def final_transform(folder):
    """``folder`` (or a ``RegistrationResult``) as it is, unless it holds the transform before the last step beside the final one:
    then it is an error that names both."""
    if not isinstance(folder, RegistrationResult) and has_result(folder) and has_result(Path(folder) / "stage2"):
        raise ValueError(f"{folder} holds two transforms: give the final one, {Path(folder) / 'stage2'} (or, to see the one before the last "
                         f"step, {Path(folder) / BUNDLE})")
    return folder


def load_result(out_dir) -> RegistrationResult:
    """Load a saved transform (accepts the output dir or its transform/ folder; a ``RegistrationResult`` is returned as it is)."""
    if isinstance(out_dir, RegistrationResult):
        return out_dir
    b = Path(out_dir)
    if (b / BUNDLE).is_dir():
        b = b / BUNDLE
    if not (b / "transform.json").exists():
        inside = next((f"; there is one in {b / k}" for k in ("stage2", "nuclei/stage2") if has_result(b / k)), "")
        if (b / "registration.json").exists():
            inside = " but the folder of `slidereg register`: use --registration, or name one of its transforms (pairs/<name>/stage2)"
        raise FileNotFoundError(f"{out_dir}: no transform here{inside}")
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
