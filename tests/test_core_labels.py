"""Label masks that are too large to be loaded."""
import numpy as np

from slidereg.core.labels import WORK_CHUNK, create_zarr, values_at


def test_labels_at_points_are_read_chunk_by_chunk(tmp_path):
    rng = np.random.default_rng(0)
    mask = rng.integers(0, 9, (2 * WORK_CHUNK + 70, 3 * WORK_CHUNK + 5), dtype=np.uint32)
    z = create_zarr(tmp_path / "mask.zarr", mask.shape)
    z[:] = mask
    rows, cols = rng.integers(-5, mask.shape[0] + 5, 4000), rng.integers(-5, mask.shape[1] + 5, 4000)
    inside = (rows >= 0) & (cols >= 0) & (rows < mask.shape[0]) & (cols < mask.shape[1])
    want = np.zeros(len(rows), np.uint32)
    want[inside] = mask[rows[inside], cols[inside]]
    assert 0 < inside.sum() < len(rows) and np.array_equal(values_at(z, rows, cols), want)
    assert values_at(z, rows[:0], cols[:0]).shape == (0,) and not values_at(z, rows[~inside], cols[~inside]).any()

    class Counted:                                                              # points in one corner: one chunk is read
        shape, dtype, reads = mask.shape, mask.dtype, 0

        def __getitem__(self, key):
            self.reads += 1
            return mask[key]
    few = Counted()
    values_at(few, np.arange(100), np.arange(100))
    assert few.reads == 1
