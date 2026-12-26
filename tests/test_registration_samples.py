import json

import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter, map_coordinates
from shapely.geometry import box

import slidereg as sr
from slidereg import DisplacementField, RegistrationResult
from slidereg.registration.presets import Preset
from slidereg.registration.stages import Affine, BSpline


def _res(dx, dy, spacing=20.0, origin=(0.0, 0.0), extent=(400.0, 600.0), op=(False, 0)):
    return RegistrationResult(op=op, field=DisplacementField(dx, dy, spacing, origin),
                              fixed_extent_um=extent, moving_extent_um=extent, moving_px0_um=1.0,
                              fixed_px0_um=1.0)


def test_compose_is_T0_of_p_plus_residual_not_a_sum():
    ny, nx = 20, 30
    gy, gx = np.mgrid[0:ny, 0:nx]
    x = gx * 20.0
    glob = _res(0.05 * x, np.zeros((ny, nx)))                 # a scaling: T0(q) = q + 0.05 q.x
    resid = DisplacementField(np.full((10, 12), 8.0), np.full((10, 12), -3.0), 20.0, (100.0, 60.0))
    dx, dy = sr.compose_field(resid, glob)
    X = 100.0 + np.arange(12) * 20.0
    want_dx = 8.0 + 0.05 * (X + 8.0)                          # T0(p + D_r(p)) - p
    assert np.allclose(dx[0], want_dx) and np.allclose(dy, -3.0)
    assert not np.allclose(dx[0], 8.0 + 0.05 * X)             # the additive shortcut would differ


def test_acceptance_rule_falls_back_when_the_sample_is_not_better():
    from slidereg.registration.samples import accept_sample
    assert accept_sample(1.4, 1.3)
    assert not accept_sample(1.3, 1.3)                       # a tie keeps the whole-slide transform
    assert not accept_sample(1.31, 1.3, min_gain=0.05)
    assert not accept_sample(float("nan"), 1.3)              # nothing measurable: fall back


def _two_geoms():
    return {"A": box(100, 100, 300, 300), "B": box(500, 100, 700, 300)}


def test_stitch_full_weight_inside_blend_outside_global_elsewhere():
    ny, nx = 40, 60
    glob = _res(np.zeros((ny, nx)), np.zeros((ny, nx)), extent=(800.0, 1200.0))

    def sample(offset, box_um):
        x0, y0, x1, y1 = box_um
        n_x, n_y = int((x1 - x0) / 20) + 1, int((y1 - y0) / 20) + 1
        return dict(name=None, accepted=True, dx=np.full((n_y, n_x), offset[0]),
                    dy=np.full((n_y, n_x), offset[1]), spacing_um=20.0, origin_um=[x0, y0])

    ra, rb = sample((5.0, 0.0), (0, 0, 420, 420)), sample((0.0, -7.0), (400, 0, 900, 420))
    ra["name"], rb["name"] = "A", "B"
    out = sr.stitch(glob, [ra, rb], _two_geoms(), feather_um=100.0)
    f = out.field
    at = lambda x, y: (float(f.dx[int(y // 20), int(x // 20)]), float(f.dy[int(y // 20), int(x // 20)]))
    assert at(200, 200) == pytest.approx((5.0, 0.0))             # inside A: A's field, full weight
    assert at(600, 200) == pytest.approx((0.0, -7.0))            # inside B
    assert at(1100, 700) == pytest.approx((0.0, 0.0))            # far from everything: global
    x_edge = at(340, 200)[0]                                     # outside A: partly blended
    assert 1.5 < x_edge < 4.0 and at(380, 200)[0] < x_edge       # decreasing with distance
    # a sample that failed its acceptance check is ignored
    rb["accepted"] = False
    out2 = sr.stitch(glob, [ra, rb], _two_geoms(), feather_um=100.0)
    assert out2.field.dy[int(200 // 20), int(600 // 20)] == pytest.approx(0.0)
    assert glob.field.dx.max() == 0.0                            # input untouched


def _texture(h, w, seed):
    rng = np.random.default_rng(seed)
    a = (rng.random((h, w)) > 0.996).astype(np.float32)
    return gaussian_filter(a, 3.0) * 40


def _two_region_slide(tmp_path):
    """Two textured regions on a dark slide, each moved by its own rotation and shift."""
    H, W = 700, 1500
    F = np.zeros((H, W), np.float32)
    A = (slice(100, 600), slice(100, 600))
    B = (slice(100, 600), slice(850, 1350))
    F[A] = _texture(500, 500, 1)
    F[B] = _texture(500, 500, 2)
    # moving: each region is moved by its OWN rotation (opposite signs) and shift; a single global
    # affine cannot represent two opposite rotations about different centres
    spec = {"A": (np.array([350.0, 350.0]), np.radians(3.0), np.array([9.0, 4.0]), A),
            "B": (np.array([1100.0, 350.0]), np.radians(-3.0), np.array([-8.0, 6.0]), B)}

    def true_disp(name, x, y):                                    # T_k(p) - p
        c, th, t, _ = spec[name]
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        return c + R @ (np.array([x, y]) - c) + t - np.array([x, y])
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float64)
    M = np.zeros_like(F)
    for name, (c, th, t, region) in spec.items():
        Fk = np.zeros_like(F)
        Fk[region] = F[region]
        # moving pixel q -> fixed point p = c + R^-1 (q - t - c)
        qx, qy = xx - t[0] - c[0], yy - t[1] - c[1]
        px_ = c[0] + np.cos(th) * qx + np.sin(th) * qy
        py_ = c[1] - np.sin(th) * qx + np.cos(th) * qy
        M += map_coordinates(Fk, [py_, px_], order=1, mode="constant")
    for name, img in (("fixed", F), ("moving", M)):
        with tifffile.TiffWriter(tmp_path / f"{name}.ome.tif", ome=True) as tw:
            tw.write((img / img.max() * 4000).astype(np.uint16)[None],
                     metadata={"axes": "CYX", "PhysicalSizeX": 1.0, "PhysicalSizeY": 1.0,
                               "Channel": {"Name": ["c"]}})
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": n}, "geometry": {"type": "Polygon", "coordinates": [
            [[x0, 60], [x1, 60], [x1, 640], [x0, 640], [x0, 60]]]}}
        for n, (x0, x1) in (("A", (60, 640)), ("B", (810, 1390)))]}
    (tmp_path / "s.geojson").write_text(json.dumps(gj))
    pre = Preset("t", "test", [Affine(coarsest_um=8, iters=150, samples=3000),
                               BSpline(grid_um=80, coarsest_um=4, iters=150, samples=3000)],
                 target_um=1.0, orientation=None, fixed_channel=0, moving_channel=0)
    return pre, true_disp


@pytest.mark.slow
def test_two_samples_that_move_differently_are_each_registered(tmp_path):
    """A single global affine cannot fit two regions with opposite shifts; per-sample registration
    can."""
    pre, true_disp = _two_region_slide(tmp_path)
    out = sr.register_samples(tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif",
                              tmp_path / "s.geojson", tmp_path / "out", pre, in_px_um=1.0,
                              global_target_um=1.0, margin_um=60, feather_um=40, parallel=2,
                              workers=4)
    assert out.samples["n_accepted"] == 2
    # no Xenium nucleus outlines here: every sample is accepted without a contrast check
    assert all("contrast_sample" not in v for v in out.samples["per_sample"].values())
    f = out.field

    def disp(x, y):
        return np.array([f.dx[int(y // f.spacing_um), int(x // f.spacing_um)],
                         f.dy[int(y // f.spacing_um), int(x // f.spacing_um)]])
    glob = sr.load_result(tmp_path / "out" / "global")
    gd = lambda x, y: np.array(glob.field(np.array([x]), np.array([y]))) .ravel() - np.array([x, y])
    global_err = []
    for name, pts in (("A", [(200.0, 200.0), (500.0, 500.0)]), ("B", [(950.0, 200.0), (1250.0, 500.0)])):
        for x, y in pts:
            t = true_disp(name, x, y)
            assert np.abs(disp(x, y) - t).max() < 2.0, (name, x, y, disp(x, y), t)
            global_err.append(np.abs(gd(x, y) - t).max())
    assert max(global_err) > 4.0, global_err        # one affine for both regions is wrong in at least one


@pytest.mark.slow
def test_a_small_piece_with_samples(tmp_path):
    """460 um of tissue: the affine of the whole piece, which comes first, needs more than its few hundred pixels at 1.7 um."""
    from slidereg.example import write_example
    from slidereg.registration.samples import affine_step

    slide = write_example(tmp_path / "demo", 460)
    pair = sr.Pair.of(slide / "xenium", slide / "he.tif", moving_pixel_size_um=0.25).with_nuclear_channels()
    res = affine_step(pair, "he_dapi_affine", tmp_path / "affine", slide / "samples.geojson", workers=2)
    assert res.samples["n_accepted"] == 2 and not [v for v in res.samples["per_sample"].values() if "error" in v]


@pytest.mark.slow
def test_two_pieces_of_one_sample_are_each_registered(tmp_path):
    pre, true_disp = _two_region_slide(tmp_path)
    gj = json.loads((tmp_path / "s.geojson").read_text())
    for f in gj["features"]:
        f["properties"]["name"] = "S"
    (tmp_path / "s.geojson").write_text(json.dumps(gj))
    out = sr.register_samples(tmp_path / "fixed.ome.tif", tmp_path / "moving.ome.tif", tmp_path / "s.geojson",
                              tmp_path / "out", pre, in_px_um=1.0, global_target_um=1.0, margin_um=60, feather_um=40,
                              parallel=2, workers=4)
    assert sorted(out.samples["per_sample"]) == ["S_part1", "S_part2"] and out.samples["n_accepted"] == 2
    f = out.field
    for name, x, y in (("A", 200.0, 200.0), ("B", 1250.0, 500.0)):
        i = int(y // f.spacing_um), int(x // f.spacing_um)
        assert np.abs(np.array([f.dx[i], f.dy[i]]) - true_disp(name, x, y)).max() < 2.0


def test_a_neighbour_never_reaches_into_a_polygon_closer_than_the_feather_width():
    """Two samples 30 um apart with a 100 um feather: inside B only B's field may act (and inside a
    sample that fell back to the global field, neither neighbour may act)."""
    ny, nx = 40, 60
    glob = _res(np.zeros((ny, nx)), np.zeros((ny, nx)), extent=(800.0, 1200.0))
    geoms = {"A": box(100, 100, 300, 300), "B": box(330, 100, 530, 300), "C": box(560, 100, 760, 300)}

    def sample(name, offset, box_um):
        x0, y0, x1, y1 = box_um
        n_x, n_y = int((x1 - x0) / 20) + 1, int((y1 - y0) / 20) + 1
        return dict(name=name, accepted=True, dx=np.full((n_y, n_x), offset[0]),
                    dy=np.full((n_y, n_x), offset[1]), spacing_um=20.0, origin_um=[x0, y0])
    ra = sample("A", (5.0, 0.0), (0, 0, 420, 420))
    rb = sample("B", (0.0, -7.0), (230, 0, 630, 420))
    rc = sample("C", (3.0, 3.0), (460, 0, 860, 420))
    rc["accepted"] = False                                         # C fell back to the global field
    out = sr.stitch(glob, [ra, rb, rc], geoms, feather_um=100.0)
    f = out.field
    at = lambda x, y: (float(f.dx[int(y // 20), int(x // 20)]), float(f.dy[int(y // 20), int(x // 20)]))
    for x in (340, 400, 500):                                      # inside B, within 30-110 um of A
        assert at(x, 200) == pytest.approx((0.0, -7.0)), (x, at(x, 200))
    for x in (580, 660, 740):                                      # inside C (fallback): global only
        assert at(x, 200) == pytest.approx((0.0, 0.0)), (x, at(x, 200))
    assert at(200, 200) == pytest.approx((5.0, 0.0))               # inside A
