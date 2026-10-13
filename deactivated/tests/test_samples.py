import json

import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter, map_coordinates
from shapely.geometry import box

import slidereg as sr
from slidereg import DisplacementField, RegistrationResult
from slidereg.presets import Preset
from slidereg.stages import Affine, BSpline


def test_a_quality_mask_blanks_the_bad_region_and_a_sample_without_good_tissue_keeps_the_global_transform(tmp_path):
    from slidereg.masking import QualityMask

    pre, true_disp = _two_region_slide(tmp_path)
    g = 25.0                                                    # mask grid (um); the slide is 700 x 1500 um
    ny, nx = 28, 60
    good = np.ones((ny, nx), bool)
    good[:, int(850 / g):] = False                              # sample B (x 850..1350 um) is not usable
    z = np.zeros_like(good)
    qm = QualityMask(g, good, good, good, z, z, {"he_detector": "test"}, feather_um=25.0)
    out = sr.register_samples(tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", tmp_path / "s.geojson",
                              tmp_path / "out", pre, in_px_um=1.0, global_target_um=1.0, margin_um=60,
                              feather_um=40, parallel=2, workers=4, local_refine=False, quality_mask=qm)
    ps = out.samples["per_sample"]
    assert ps["A"]["accepted"] and ps["A"]["good_frac"] > 0.95
    assert not ps["B"]["accepted"] and ps["B"]["good_frac"] < 0.1 and "usable" in ps["B"]["reason"]
    assert (tmp_path / "out" / "masks" / "quality_mask.npz").exists()
    back = QualityMask.load(tmp_path / "out" / "masks" / "quality_mask.npz")
    assert back.good.sum() == good.sum() and out.samples["quality_mask"]["min_good_frac"] == 0.2
