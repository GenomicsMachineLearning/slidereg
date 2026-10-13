import numpy as np
from slidereg.orient import OPS, apply_op, oriented_to_original_um


def test_roundtrip_all_ops():
    rng = np.random.default_rng(0)
    A = rng.random((7, 11))
    s = 2.0                                           # um / px
    for op in OPS:
        B = apply_op(A, op)
        for _ in range(20):
            r, c = rng.integers(0, A.shape[0]), rng.integers(0, A.shape[1])
            # locate this pixel in B
            marker = np.zeros_like(A); marker[r, c] = 1
            rb, cb = np.argwhere(apply_op(marker, op) == 1)[0]
            x, y = (cb + .5) * s, (rb + .5) * s           # pixel centre in oriented um
            xo, yo = oriented_to_original_um(x, y, op, (A.shape[0] * s, A.shape[1] * s))
            assert np.allclose([xo, yo], [(c + .5) * s, (r + .5) * s]), (op, r, c, xo, yo)
