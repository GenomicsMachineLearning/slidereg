"""Loaders, channel functions, transform bundle, exports and apply on a known transform."""
import numpy as np
import pytest
import tifffile

from slidereg import (DisplacementField, Image, Level, RegistrationResult, export_transform,
                      load_level, load_result, open_pyramid, transform_points, transform_polygons,
                      warp_image, warp_labels)
from slidereg.channels import apply_rgb


@pytest.mark.parametrize("frame", ["original", "oriented"])
def test_export_h5_and_nifti_match_field(tmp_path, frame):
    import SimpleITK as sitk

    res = known_result()
    paths = export_transform(res, tmp_path, frame=frame)
    assert {p.suffix for p in paths} >= {".h5", ".json"}
    tx = sitk.ReadTransform(str(tmp_path / f"transform_{frame}.h5"))
    pts = np.array([[100.0, 50.0], [333.0, 250.0], [20.0, 380.0]])
    want = res.to_moving_um(pts[:, 0], pts[:, 1]) if frame == "original" else res.field(pts[:, 0], pts[:, 1])
    got = np.array([tx.TransformPoint(tuple(p)) for p in pts])
    # the exported grid is bilinearly resampled from the field, so small deviations only
    assert np.allclose(got, np.column_stack(want), atol=0.1)
    img = sitk.ReadImage(str(tmp_path / f"displacement_{frame}.nii.gz"))
    assert img.GetNumberOfComponentsPerPixel() == 2


def test_points_and_polygons():
    import geopandas as gpd
    from shapely.geometry import Polygon

    res = known_result()
    xy = np.array([[100.0, 50.0], [300.0, 250.0]])
    px = transform_points(xy, res, "px")
    um = transform_points(xy, res, "um")
    assert np.allclose(px * res.moving_px0_um, um)
    g = gpd.GeoDataFrame(geometry=[Polygon([(100, 50), (110, 50), (110, 60)])])
    out = transform_polygons(g, res, "um")
    v = np.array(out.geometry[0].exterior.coords)[:3]
    assert np.allclose(v, transform_points(np.array([(100, 50), (110, 50), (110, 60)]), res, "um"))


def test_warp_image_and_labels(tmp_path):
    import zarr

    res = known_result((False, 0))
    res.moving_extent_um = res.fixed_extent_um
    ny, nx = 200, 300                                   # moving px = 2 um -> 400 x 600 um
    yy, xx = np.mgrid[0:ny, 0:nx]
    lab = ((yy // 20) * 100 + (xx // 20) + 1).astype(np.uint32)
    inten = (xx * 100).astype(np.uint16)
    for arr, fn, order in ((inten, warp_image, 1), (lab, warp_labels, 0)):
        img = Image(arr[None], 2.0, 2.0, (ny, nx), ["c0"])
        out = tmp_path / f"o{order}.zarr"
        fn(img, res, out, out_px_um=2.0, tile=64, workers=2)
        z = zarr.open(str(out), mode="r")
        assert z.dtype == arr.dtype
        # output pixel (i, j) centre at fixed um (2j+1, 2i+1) samples the moving image at
        # T(p)/2 px; for the interior this matches the analytic sample
        i, j = 100, 150
        X, Y = res.to_moving_um(np.array([(2 * j + 1.0)]), np.array([(2 * i + 1.0)]))
        ri, ci = int(Y[0] // 2), int(X[0] // 2)
        if order == 0:
            assert z[0, i, j] == arr[ri, ci]
            assert set(np.unique(z[0, 20:180, 20:280])) <= set(np.unique(lab))     # no new IDs
        else:
            assert abs(float(z[0, i, j]) - float(X[0] / 2 - .5) * 100) < 150
