"""Inverse, identity and composition of transforms, for every orientation."""
import numpy as np
import pytest

from slidereg.core.compose import identity, invert_points, transform_between
from slidereg.core.orient import OPS
from slidereg.core.result import load_result
from slidereg.example import Truth


@pytest.fixture(scope="module")
def points():
    return np.random.default_rng(0).uniform(40, 460, (500, 2))


@pytest.mark.parametrize("quarter", range(4))
def test_the_transform_between_two_images_of_one_reference(points, quarter):
    a, b = Truth(500., quarter, 1.01, (7., -4.), 3.), Truth(500., (quarter + 1) % 4, .99, (-5., 9.), 2., 800.)
    ra, rb = a.result(0.2125, 0.25), b.result(0.2125, 0.5)
    assert np.allclose(np.column_stack(ra.to_moving_um(*points.T)), np.column_stack(a(*points.T)), atol=0.02)
    qa, qb = np.column_stack(a(*points.T)), np.column_stack(b(*points.T))
    ab = transform_between(ra, rb)
    assert np.allclose(np.column_stack(ab.to_moving_um(*qa.T)), qb, atol=0.03)
    assert ab.fixed_px0_um == 0.25 and ab.moving_px0_um == 0.5 and np.abs(ab.field.dx).max() < 30          # a small, smooth field
    back = transform_between(ab, identity(ab.fixed_extent_um, 0.25))            # b -> a is the inverse
    assert np.allclose(np.column_stack(back.to_moving_um(*qb.T)), qa, atol=0.05)
    p, info = invert_points(ra, qa)
    assert np.allclose(p, points, atol=0.02) and info["max_node_residual_um"] < 1e-2


def test_identity(points):
    one = identity((500.0, 500.0), 0.5)
    assert np.allclose(np.column_stack(one.to_moving_um(*points.T)), points)
    x, y = one.to_moving_px(np.array([10.0]), np.array([20.0]))
    assert (x[0], y[0]) == (20.0, 40.0)


def test_mirrored_images_compose_too(points):
    from slidereg import DisplacementField, RegistrationResult

    zero = lambda op: RegistrationResult(op=op, field=DisplacementField(np.zeros((30, 30)), np.zeros((30, 30)), 20.0, (0.0, 0.0)),
                                         fixed_extent_um=(500.0, 500.0), moving_extent_um=(500.0, 500.0), moving_px0_um=.5, fixed_px0_um=.5)
    for op_a in OPS:
        for op_b in OPS[::3]:
            a, b = zero(op_a), zero(op_b)
            ab = transform_between(a, b, spacing_um=50.0)
            qa, qb = (np.column_stack(r.to_moving_um(*points.T)) for r in (a, b))
            assert np.allclose(np.column_stack(ab.to_moving_um(*qa.T)), qb, atol=1e-6)


def test_beyond_the_reference_the_affine_part_goes_on():
    """Image a shows 200 um more than the reference: a rotation or scale must not stop at the edge of the reference."""
    from slidereg import DisplacementField, RegistrationResult

    y, x = np.mgrid[0:27, 0:27] * 20.0
    turn = lambda k: RegistrationResult(op=(False, 0), field=DisplacementField(k * y, -k * x, 20.0, (0.0, 0.0)), fixed_extent_um=(500.0, 500.0),
                                        moving_extent_um=(900.0, 900.0), moving_px0_um=.5, fixed_px0_um=.5)
    ab = transform_between(turn(0.0), turn(0.02))
    px, py = ab.to_moving_um(np.array([700.0]), np.array([800.0]))
    assert px[0] == pytest.approx(700 + 0.02 * 800, abs=0.1) and py[0] == pytest.approx(800 - 0.02 * 700, abs=0.1)


def test_a_transform_is_known_by_its_fingerprint(tmp_path):
    """The same in memory and read back from its folder; another one for a transform that is a tenth of a um off."""
    res = Truth(400.0, quarter=1, scale=1.004, shift=(6.0, -9.0)).result(0.2125, 0.25)
    res.save(tmp_path)
    assert load_result(tmp_path).fingerprint() == res.fingerprint()
    res.field.dx = res.field.dx + 0.1
    assert load_result(tmp_path).fingerprint() != res.fingerprint()
