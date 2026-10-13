"""A reduced-resolution pyramid for huge single-level RGB images (e.g. H&E scans without a pyramid).

Registration works at ~1-2 um/px, so a 100 000 x 50 000 px level 0 has to be reduced once. This
streams the image in row blocks (reading only the strips it needs), mean-pools it and stores the
levels as uint8 ``.npy`` files plus a ``cache.json``; later runs memory-map them. Mean pooling means
the pixel grid is exactly centred (no grid shift to calibrate) and level pixel sizes are exactly
``factor * px0``.
"""
from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

DEFAULT_FACTORS = (4, 8, 16, 32)          # 1, 2, 4, 8 um/px for a 0.25 um/px scan
_BLOCK_ROWS = 4096                        # rows per streamed block (a multiple of 32 and of 128)
_SUB_ROWS = 512


def _pool_sum(a, f):
    """Sum over f x f blocks of an (H, W, C) uint8 array, edge-padded to multiples of f."""
    H, W, C = a.shape
    ph, pw = (-H) % f, (-W) % f
    if ph or pw:
        a = np.pad(a, ((0, ph), (0, pw), (0, 0)), mode="edge")
    H, W = a.shape[:2]
    return a.reshape(H // f, f, W // f, f, C).sum(axis=(1, 3), dtype=np.uint32)


def _paths(cache_dir, stem, f):
    return Path(cache_dir) / f"{stem}_f{f}.npy"


def _signature(src, px0_um, factors):
    st = Path(src).stat()
    return dict(source=str(src), size=st.st_size, mtime=int(st.st_mtime), px0_um=px0_um,
                factors=list(factors))


def ensure_cache(src, px0_um, cache_dir, factors=DEFAULT_FACTORS, workers=None, rows=None):
    """Build (or reuse) the pyramid cache of ``src``. Returns {factor: path to .npy}.

    ``rows``: number of image rows (default: all); only for tests.
    """
    import tifffile
    import zarr

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    stem = Path(src).stem
    meta_path = cache_dir / f"{stem}_cache.json"
    sig = _signature(src, px0_um, factors)
    out = {f: _paths(cache_dir, stem, f) for f in factors}
    if meta_path.exists():
        m = json.loads(meta_path.read_text())
        if m.get("signature") == sig and m.get("complete") and all(p.exists() for p in out.values()):
            log.info("using cached H&E pyramid in %s", cache_dir)
            return out
    log.info("building H&E pyramid cache (one pass over %s) ...", src)
    f0 = min(factors)
    tf = tifffile.TiffFile(str(src))
    z = zarr.open(tf.series[0].aszarr(), mode="r")
    H, W, C = z.shape if rows is None else (rows, z.shape[1], z.shape[2])
    ny, nx = -(-H // f0), -(-W // f0)
    base = np.lib.format.open_memmap(out[f0], mode="w+", dtype=np.uint8, shape=(ny, nx, C))
    n_workers = resolve_workers(workers)

    def do_chunk(job):
        r0, r1 = job
        blk = np.asarray(z[r0:r1])
        px = _pool_sum(blk, f0)
        base[r0 // f0:r0 // f0 + px.shape[0], :, :] = (px // (f0 * f0)).astype(np.uint8)

    jobs = []
    for r in range(0, H, _BLOCK_ROWS):
        r1 = min(r + _BLOCK_ROWS, H)
        jobs += [(a, min(a + _SUB_ROWS, r1)) for a in range(r, r1, _SUB_ROWS)]
    with ThreadPoolExecutor(n_workers) as ex:
        for i, _ in enumerate(ex.map(do_chunk, jobs)):
            if i % 40 == 0:
                log.info("H&E pyramid: %d/%d chunks", i + 1, len(jobs))
    base.flush()
    del base
    base = np.load(out[f0], mmap_mode="r")
    for f in factors:
        if f == f0:
            continue
        k = f // f0
        ky, kx = -(-base.shape[0] // k), -(-base.shape[1] // k)
        arr = np.lib.format.open_memmap(out[f], mode="w+", dtype=np.uint8, shape=(ky, kx, C))
        step = 256 * k
        for r in range(0, base.shape[0], step):
            px = _pool_sum(np.asarray(base[r:r + step]), k)
            arr[r // k:r // k + px.shape[0]] = (px // (k * k)).astype(np.uint8)
        arr.flush()
        del arr
    meta_path.write_text(json.dumps(dict(signature=sig, complete=True, shape0=[H, W, C],
                                         factors=list(factors)), indent=1))
    return out
