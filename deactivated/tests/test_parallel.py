import numpy as np
import pytest

from slidereg import DisplacementField, RegistrationResult, default_workers, transform_points
from slidereg.cli import build_parser
from slidereg.parallel import resolve_workers, set_workers

VARS = ("SLURM_CPUS_PER_TASK", "PBS_CPUS", "PBS_NCPUS", "NCPUS", "PBS_NUM_PPN")


@pytest.fixture


def test_chunked_points_equal_serial():
    ny, nx, s = 30, 40, 20.0
    gy, gx = np.mgrid[0:ny, 0:nx]
    f = DisplacementField(3 + 2 * np.sin(gx * s / 150), -2 + 2 * np.cos(gy * s / 120), s, (0, 0))
    res = RegistrationResult(op=(True, 1), field=f, fixed_extent_um=(400.0, 600.0),
                             moving_extent_um=(600.0, 400.0), moving_px0_um=2.0, fixed_px0_um=1.0)
    rng = np.random.default_rng(0)
    xy = np.column_stack([rng.uniform(0, 600, 5000), rng.uniform(0, 400, 5000)])
    serial = transform_points(xy, res, "px", workers=1)
    threaded = transform_points(xy, res, "px", workers=4, chunk=700)     # forces several chunks
    assert np.array_equal(serial, threaded)
