"""Label images: one zarr per mask, read and written tile by tile, and the pixel statistics of every label.

A label is the row of the cell in ``cells.parquet`` + 1, in every mask that slidereg writes; 0 is background.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .parallel import resolve_workers
from .record import write_arrays

WORK_CHUNK = 512


def create_zarr(path, shape, dtype=np.uint32, chunk=WORK_CHUNK, **attrs):
    import zarr

    z = zarr.open(str(path), mode="w", shape=shape, chunks=(chunk, chunk), dtype=dtype)
    z.attrs.update(attrs)
    return z


def tiles(shape, tile):
    return [(r, c) for r in range(0, shape[0], tile) for c in range(0, shape[1], tile)]


def values_at(mask, rows, cols):
    """The labels of ``mask`` (zarr) at the pixels ``rows``, ``cols``; 0 outside. Only the chunks that hold one of them are read."""
    out = np.zeros(len(rows), mask.dtype)
    ok = np.flatnonzero((rows >= 0) & (cols >= 0) & (rows < mask.shape[0]) & (cols < mask.shape[1]))
    chunk = rows[ok] // WORK_CHUNK * mask.shape[1] + cols[ok] // WORK_CHUNK
    order = np.argsort(chunk, kind="stable")
    for i in np.split(ok[order], np.flatnonzero(np.diff(chunk[order])) + 1) if len(ok) else []:
        r0, c0 = rows[i[0]] // WORK_CHUNK * WORK_CHUNK, cols[i[0]] // WORK_CHUNK * WORK_CHUNK
        out[i] = np.asarray(mask[r0:r0 + WORK_CHUNK, c0:c0 + WORK_CHUNK])[rows[i] - r0, cols[i] - c0]
    return out


class LabelStats:
    """Pixel count, centroid (px, target grid) and bounding box of every label (index = label_id), merged over tiles."""

    def __init__(self, n):
        self.n_px = np.zeros(n + 1)
        self.sr, self.sc = np.zeros(n + 1), np.zeros(n + 1)
        self.r0 = np.full(n + 1, np.iinfo(np.int64).max)
        self.c0 = self.r0.copy()
        self.r1 = np.full(n + 1, -1)
        self.c1 = self.r1.copy()

    @staticmethod
    def tile(lab, r0, c0):
        """Per-tile partial statistics (thread-safe: no shared state)."""
        from scipy.ndimage import find_objects

        if not lab.any():
            return None
        n = int(lab.max())
        cnt = np.bincount(lab.ravel(), minlength=n + 1)
        ids = np.nonzero(cnt[1:])[0] + 1
        rr, cc = np.nonzero(lab)
        lk = lab[rr, cc]
        sr = np.bincount(lk, weights=rr + r0 + .5, minlength=n + 1)[ids]
        sc = np.bincount(lk, weights=cc + c0 + .5, minlength=n + 1)[ids]
        sl = find_objects(lab.astype(np.int64))
        bb = np.array([(sl[k - 1][0].start, sl[k - 1][0].stop, sl[k - 1][1].start, sl[k - 1][1].stop) for k in ids])
        return ids, cnt[ids], sr, sc, bb + np.array([r0, r0, c0, c0])

    def add(self, part):
        if part is None:
            return
        ids, cnt, sr, sc, bb = part
        self.n_px[ids] += cnt
        self.sr[ids] += sr
        self.sc[ids] += sc
        np.minimum.at(self.r0, ids, bb[:, 0])
        np.maximum.at(self.r1, ids, bb[:, 1])
        np.minimum.at(self.c0, ids, bb[:, 2])
        np.maximum.at(self.c1, ids, bb[:, 3])

    def frame(self, prefix, px_um):
        import pandas as pd

        with np.errstate(invalid="ignore", divide="ignore"):
            y, x = self.sr / self.n_px, self.sc / self.n_px
        d = pd.DataFrame({f"{prefix}_n_px": self.n_px, f"{prefix}_area_um2": self.n_px * px_um ** 2,
                          f"{prefix}_x_px": x, f"{prefix}_y_px": y, f"{prefix}_x_um": x * px_um, f"{prefix}_y_um": y * px_um})
        return d.iloc[1:].reset_index(drop=True)

    def bbox(self):
        return np.column_stack([self.r0, self.r1, self.c0, self.c1])

    def save(self, path):
        write_arrays(path, **vars(self))

    @classmethod
    def load(cls, path):
        z = np.load(path)
        st = cls.__new__(cls)
        for k in z.files:
            setattr(st, k, z[k])
        return st


def label_stats(z, n, tile=4096, workers=None):
    """``LabelStats`` of a whole mask."""
    st = LabelStats(n)

    def do(job):
        r0, c0 = job
        return LabelStats.tile(np.asarray(z[r0:r0 + tile, c0:c0 + tile]), r0, c0)

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for part in ex.map(do, tiles(z.shape, tile)):
            st.add(part)
    return st


def owner_jobs(bbox, n_px, shape, tile, halo):
    """Each label belongs to the tile holding its box's top-left corner; the tile is read with ``halo`` extra rows / cols
    so every owned label lies inside it. Labels larger than ``halo`` are returned separately (read one by one)."""
    ids = np.nonzero(n_px > 0)[0]
    b = bbox[ids]
    big = ((b[:, 1] - b[:, 0]) > halo) | ((b[:, 3] - b[:, 2]) > halo)
    key = (b[:, 0] // tile) * 1_000_000 + b[:, 2] // tile
    jobs = []
    for k in np.unique(key[~big]):
        r0, c0 = int(k // 1_000_000) * tile, int(k % 1_000_000) * tile
        jobs.append(((r0, min(r0 + tile + halo, shape[0]), c0, min(c0 + tile + halo, shape[1])), ids[~big][key[~big] == k]))
    for i in ids[big]:
        jobs.append((tuple(int(v) for v in bbox[i]), np.array([i])))
    return jobs
