"""Evaluate the elastix transform as a coarse displacement field, then use numpy.

T maps fixed physical um -> moving (oriented) physical um:  T(p) = p + D(p).
The transform is smooth (affine + B-spline with >=100 um knots), so a 20 um grid with
bilinear interpolation is accurate to far below a pixel, and applying it to tens of
millions of polygon vertices is a vectorised map_coordinates call (no itk point sets).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import map_coordinates


@dataclass
class DisplacementField:
    dx: np.ndarray          # (ny, nx) um, x-displacement sampled at grid nodes
    dy: np.ndarray
    spacing_um: float
    origin_um: tuple        # (x0, y0) um of node [0, 0]

    def __call__(self, x, y):
        """Apply T to arrays of fixed-space um coordinates; returns moving-space um."""
        x = np.asarray(x, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        gx = (x - self.origin_um[0]) / self.spacing_um
        gy = (y - self.origin_um[1]) / self.spacing_um
        coords = np.stack([gy.ravel(), gx.ravel()])
        # mode="nearest" extrapolates by clamping at the border, harmless for the smooth field
        ddx = map_coordinates(self.dx, coords, order=1, mode="nearest").reshape(x.shape)
        ddy = map_coordinates(self.dy, coords, order=1, mode="nearest").reshape(y.shape)
        return x + ddx, y + ddy

    def resampled(self, spacing_um):
        """The same field on a finer (or coarser) node grid of ``spacing_um``, bilinearly interpolated; same
        origin and extent. Used before a local correction that varies faster than the nodes (default 20 um) allow."""
        if abs(spacing_um - self.spacing_um) < 1e-9:
            return self
        ny0, nx0 = self.dx.shape
        ny = int(np.ceil((ny0 - 1) * self.spacing_um / spacing_um)) + 1
        nx = int(np.ceil((nx0 - 1) * self.spacing_um / spacing_um)) + 1
        gy, gx = np.mgrid[0:ny, 0:nx]
        co = [gy * spacing_um / self.spacing_um, gx * spacing_um / self.spacing_um]
        return DisplacementField(map_coordinates(self.dx, co, order=1, mode="nearest"),
                                 map_coordinates(self.dy, co, order=1, mode="nearest"), spacing_um,
                                 tuple(self.origin_um))

    def save(self, path):
        np.savez_compressed(path, dx=self.dx.astype(np.float32), dy=self.dy.astype(np.float32),
                            spacing_um=self.spacing_um, origin_um=np.asarray(self.origin_um))

    @classmethod
    def load(cls, path):
        z = np.load(path)
        return cls(z["dx"], z["dy"], float(z["spacing_um"]), tuple(z["origin_um"]))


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
    import tempfile

    # transformix writes deformationField.nii into its output directory (default: the cwd)
    with tempfile.TemporaryDirectory() as tmp:
        deform = itk.transformix_deformation_field(moving_itk, po, output_directory=tmp)
        arr = itk.array_from_image(deform).copy()    # (ny, nx, 2), displacement in (x, y)
    return DisplacementField(arr[..., 0].copy(), arr[..., 1].copy(), spacing_um,
                             (float(origin_um[0]), float(origin_um[1])))
