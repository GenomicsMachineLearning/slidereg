"""Export a registration as standard ITK files, usable from SimpleITK, ANTs, 3D Slicer, ...

The exported transform maps FIXED physical um -> MOVING physical um (ITK's resampling convention:
``sitk.Resample(moving, fixed_grid, tx)``), where both images must be given edge-based physical
coordinates: spacing = pixel size in um and origin = spacing / 2 (see docs/conventions.md).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .register import RegistrationResult


def _grid(res: RegistrationResult, frame):
    """Sample T (fixed um -> moving um in ``frame``) on the stored field grid as displacements."""
    f = res.field
    ny, nx = f.dx.shape
    xs = f.origin_um[0] + np.arange(nx) * f.spacing_um
    ys = f.origin_um[1] + np.arange(ny) * f.spacing_um
    X, Y = np.meshgrid(xs, ys)
    if frame == "oriented":
        mx, my = f(X, Y)
    elif frame == "original":
        mx, my = res.to_moving_um(X, Y)
    else:
        raise ValueError("frame must be 'original' or 'oriented'")
    return mx - X, my - Y, f


def _sitk_displacement_image(res, frame):
    import SimpleITK as sitk

    dx, dy, f = _grid(res, frame)
    vec = np.stack([dx, dy], axis=-1).astype(np.float64)
    img = sitk.GetImageFromArray(vec, isVector=True)
    img.SetSpacing((f.spacing_um, f.spacing_um))
    img.SetOrigin((float(f.origin_um[0]), float(f.origin_um[1])))
    return img


def export_transform(res: RegistrationResult, out_dir, formats=("h5", "nifti"),
                     frame="original"):
    """Write the transform as ITK ``.h5`` (DisplacementFieldTransform) and/or a NIfTI
    displacement image (+ a JSON sidecar with the conventions). Returns the written paths.

    frame='original': fixed um -> the ORIGINAL moving image um (orientation search folded in;
                      what you want for resampling the moving image you loaded).
    frame='oriented': fixed um -> the oriented moving frame (what elastix optimised).
    """
    import SimpleITK as sitk

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = []
    if "h5" in formats:
        # DisplacementFieldTransform takes ownership of the image buffer (leaving it empty),
        # so every consumer gets its own image
        tx = sitk.DisplacementFieldTransform(_sitk_displacement_image(res, frame))
        p = out / f"transform_{frame}.h5"
        sitk.WriteTransform(tx, str(p))
        written.append(p)
    if "nifti" in formats:
        p = out / f"displacement_{frame}.nii.gz"
        sitk.WriteImage(sitk.Cast(_sitk_displacement_image(res, frame), sitk.sitkVectorFloat32),
                        str(p))
        written.append(p)
    side = out / f"transform_{frame}.json"
    side.write_text(json.dumps(dict(
        frame=frame, direction="fixed -> moving", units="um (edge-based; origin = spacing / 2 "
        "for images)", field_spacing_um=res.field.spacing_um,
        fixed_extent_um=list(res.fixed_extent_um), moving_extent_um=list(res.moving_extent_um),
        moving_px0_um=res.moving_px0_um, fixed_px0_um=res.fixed_px0_um, op=list(res.op),
        preset=res.preset), indent=1))
    written.append(side)
    return written
