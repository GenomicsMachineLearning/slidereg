"""End-to-end on synthetic data with known ground truth (different pixel sizes, D4 op, warp)."""
import logging
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter, map_coordinates

from slidereg import Level, Preset, register
from slidereg.registration.stages import Affine, BSpline
from slidereg.core.orient import apply_op, oriented_to_original_um

logging.basicConfig(level=logging.INFO)

# affine + 125 um B-spline on DAPI vs DAPI: the generic recipe the synthetic ground truth is checked with
PRESET = Preset("synthetic", "affine + 125 um B-spline", [Affine(coarsest_um=50.0), BSpline(grid_um=125.0, coarsest_um=13.0, bending_weight=1.0)],
                target_um=0.85, orientation="auto", fixed_channel="DAPI", moving_channel="DAPI", refine=True)


def make(op=(True, 1), seed=0):
    rng = np.random.default_rng(seed)
    sx_um, sc_um = 2.0, 3.0                     # level spacings
    H, W = 600, 400                             # xenium px -> 1200 x 800 um
    F = gaussian_filter((rng.random((H, W)) > 0.993).astype(np.float32), 2.0)
    F = gaussian_filter(F, 0.7) + 0.3 * gaussian_filter(rng.random((H, W)).astype(np.float32), 8)
    # tissue-like asymmetric outline so the coarse orientation search has shape to latch onto
    yy, xx = np.mgrid[0:H, 0:W]
    tissue = sum(np.exp(-(((yy - cy) / sy) ** 2 + ((xx - cx) / sx) ** 2))
                 for cy, cx, sy, sx in [(200, 120, 160, 70), (420, 250, 110, 120), (520, 90, 60, 50)])
    F = F * (0.15 + np.clip(tissue, 0, 1))
    F /= F.max()
    # oriented-CODEX grid covers a bit more than the xenium area (like the real data)
    ext = (1250.0, 850.0)                       # um (Y, X) of ORIGINAL codex
    shape_c = (int(ext[0] / sc_um), int(ext[1] / sc_um))
    oh, ow = (shape_c[1], shape_c[0]) if (op[1] % 2) ^ 0 else shape_c   # oriented shape
    if op[0]:
        oh, ow = (shape_c[0], shape_c[1])       # placeholder, fixed below
    # build oriented shape via a dummy array
    dummy = apply_op(np.zeros(shape_c, np.float32), op)
    oh, ow = dummy.shape
    qy, qx = np.mgrid[0:oh, 0:ow]
    qx_um, qy_um = (qx + .5) * sc_um, (qy + .5) * sc_um

    def S(qx, qy):                              # oriented-codex um -> xenium um (ground truth)
        return (1.02 * qx - 30 + 10 * np.sin(qy / 150.0),
                1.02 * qy - 20 + 10 * np.cos(qx / 200.0))
    px, py = S(qx_um, qy_um)
    M = map_coordinates(F, [py / sx_um - .5, px / sx_um - .5], order=1, mode="constant")
    # original codex image such that apply_op(C, op) == M
    for o in [(t, k) for t in (False, True) for k in range(4)]:
        C = apply_op(M, o)
        if C.shape == shape_c and np.array_equal(apply_op(C, op), M):
            break
    xen = Level(F, sx_um, 1.0, (H * 2, W * 2), 1)                 # px0 = 1um, level = 2x
    # fix extents: shape0 * px0 must equal level shape * spacing
    xen = Level(F, sx_um, 0.5, (H * 4, W * 4), 1)
    cod = Level(C, sc_um, 1.5, (shape_c[0] * 2, shape_c[1] * 2), 1)
    return xen, cod, S


@pytest.mark.slow
def test_register_recovers_points(tmp_path):
    op = (True, 1)
    xen, cod, S = make(op)
    assert np.allclose(cod.extent_um, (cod.array.shape[0] * 3.0, cod.array.shape[1] * 3.0))
    res = register(xen, cod, PRESET, out_dir=tmp_path)
    assert res.op == op, res.orientation_scores
    # ground truth: xenium point p -> q (oriented codex um) with S(q)=p, by fixed point iteration
    rng = np.random.default_rng(1)
    px = rng.uniform(100, 700, 200); py = rng.uniform(100, 1100, 200)
    qx, qy = px.copy(), py.copy()
    for _ in range(50):
        sx_, sy_ = S(qx, qy)
        qx, qy = qx - (sx_ - px) / 1.02, qy - (sy_ - py) / 1.02
    xo, yo = oriented_to_original_um(qx, qy, op, cod.extent_um)
    gx, gy = xo / cod.px0_um, yo / cod.px0_um
    ex, ey = res.to_moving_px(px, py)
    err_um = np.hypot(ex - gx, ey - gy) * cod.px0_um
    print("timings", res.timings, "err um median/p95/max", np.median(err_um),
          np.percentile(err_um, 95), err_um.max())
    assert np.median(err_um) < 3.0 and np.percentile(err_um, 95) < 6.0


if __name__ == "__main__":
    import tempfile, pathlib
    test_register_recovers_points(pathlib.Path(tempfile.mkdtemp()))
