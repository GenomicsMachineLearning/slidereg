"""The 2D single-channel image that registration works on, plus its physical geometry."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Level:
    """A 2D (Y, X) float32 image in [0, 1] plus the geometry needed to go back to scale0.

    ``spacing_um`` is um/px of *this* array; ``px0_um`` and ``shape0`` describe the full-resolution
    image it was taken from, so pixel coordinates at scale0 can be recovered.
    """

    array: np.ndarray        # (Y, X)
    spacing_um: float        # um per pixel at this level
    px0_um: float            # um per pixel at scale0
    shape0: tuple            # (Y, X) at scale0
    level: int = 0
    shift_um: tuple = (0.0, 0.0)   # (x, y) um: true pixel-centre position minus the assumed
    #                                (i + 0.5) * spacing. Non-zero for pyramid levels that were
    #                                subsampled rather than mean-pooled (see io.images.Image.calibrate)
    tissue: object = None          # optional (Y, X) bool tissue mask (set by the readers for RGB)
    origin_um: tuple = (0.0, 0.0)  # (x, y) um of this array's top-left corner in the full image
    crop: bool = False             # True for a crop: extent_um then comes from the array itself

    def tissue_mask(self, smooth_um=40.0):
        """Bool (Y, X) tissue silhouette: the stored mask (RGB images), else Otsu of the blurred
        channel (fluorescence: nuclei-dense tissue vs dark background)."""
        if self.tissue is not None:
            return np.asarray(self.tissue, dtype=bool)
        from scipy.ndimage import gaussian_filter
        from skimage.filters import threshold_otsu

        a = gaussian_filter(self.array, max(smooth_um / self.spacing_um, 0.5))
        return a > threshold_otsu(a)

    @property
    def extent_um(self):
        """(Y, X) physical extent; identical for every pyramid level by construction (for a crop:
        the extent of the crop itself)."""
        if self.crop:
            return (self.array.shape[0] * self.spacing_um, self.array.shape[1] * self.spacing_um)
        return (self.shape0[0] * self.px0_um, self.shape0[1] * self.px0_um)

    @classmethod
    def from_array(cls, array, spacing_um):
        """Wrap an in-memory (Y, X) array with a known pixel size (no pyramid)."""
        a = robust_normalise(array)
        return cls(a, float(spacing_um), float(spacing_um), tuple(a.shape), 0)


def robust_normalise(arr, lo=1.0, hi=99.5):
    """Percentile clip to [0, 1] (computed on non-zero pixels). Tames hot pixels for MI."""
    arr = np.asarray(arr, dtype=np.float32)
    nz = arr[arr > 0]
    if nz.size == 0:
        return np.zeros_like(arr)
    a, b = np.percentile(nz[:: max(1, nz.size // 2_000_000)], [lo, hi])
    return np.clip((arr - a) / max(b - a, 1e-6), 0, 1).astype(np.float32)


def downsample_mean(level: Level, target_um):
    """Block-mean to ~target_um spacing. Returns (array, spacing_um)."""
    f = max(1, int(round(target_um / level.spacing_um)))
    a = level.array
    H, W = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    a = a[:H, :W].reshape(H // f, f, W // f, f).mean(axis=(1, 3))
    return a.astype(np.float32), level.spacing_um * f


def to_itk(arr, spacing_um, shift_um=(0.0, 0.0)):
    """float32 itk image whose physical coords are edge-based um (origin = spacing / 2 + shift)."""
    import itk

    img = itk.image_from_array(np.ascontiguousarray(arr, dtype=np.float32))
    img.SetSpacing([spacing_um, spacing_um])
    img.SetOrigin([spacing_um / 2 + shift_um[0], spacing_um / 2 + shift_um[1]])
    return img
