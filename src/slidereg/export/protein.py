"""Per-cell protein intensities of a fluorescence image."""
from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..core.channels import resolve_channel_index
from ..core.labels import owner_jobs
from ..core.parallel import resolve_workers
from ..core.record import write_arrays, write_table

log = logging.getLogger("slidereg")

COMPARTMENTS, STATS = ("nucleus", "cell", "cytoplasm"), ("n_px", "mean", "sum", "median")


def aggregate_protein(cell_z, nuc_z, image, bbox, n_px, n_cells, tile=4096, halo=512, workers=None, channels=None):
    """Per label and compartment (nucleus = nucleus mask, cell = cell mask, cytoplasm = cell minus its own nucleus):
    pixel count and, for every channel of ``image`` (``channels``: only these indices), mean, sum and median over the
    compartment's pixels. Masks and image share one pixel grid; pixels of a mask that the image does not show are not counted
    (a cell without any has no values: NaN). Returns {compartment: dict(n_px=(n,), mean=(n, C), sum=(n, C), median=(n, C))}
    (row = label_id - 1)."""
    channels = list(range(len(image.channel_names))) if channels is None else list(channels)
    C = len(channels)
    shape = tuple(min(a, b) for a, b in zip(cell_z.shape, image.data.shape[1:]))
    out = {k: dict(n_px=np.zeros(n_cells), mean=np.full((n_cells, C), np.nan, np.float32),
                   sum=np.zeros((n_cells, C)), median=np.full((n_cells, C), np.nan, np.float32)) for k in COMPARTMENTS}

    def read(rows, cols):
        """The pixels of all channels, and which of them the image shows (None = all)."""
        if hasattr(image.data, "window"):                                       # an image seen on another grid (io.grid)
            return image.data.window(channels, rows, cols)
        return np.stack([np.asarray(image.data[ci, rows, cols]) for ci in channels]), None

    def do(job):
        (r0, r1, c0, c1), owned = job
        r1, c1 = min(r1, shape[0]), min(c1, shape[1])
        if r1 <= r0 or c1 <= c0:
            return {}
        cell = np.asarray(cell_z[r0:r1, c0:c1])
        nuc = np.asarray(nuc_z[r0:r1, c0:c1])
        flag = np.zeros(n_cells + 1, bool)
        flag[owned] = True
        data, shown = read(slice(r0, r1), slice(c0, c1))
        res = {}
        for comp, L in (("nucleus", nuc), ("cell", cell), ("cytoplasm", np.where(nuc == cell, 0, cell))):
            m = flag[L] & (L > 0)
            if shown is not None:
                m &= shown
            lk = L[m].astype(np.uint64)
            if len(lk) == 0:
                continue
            o = np.argsort(lk, kind="stable")
            ls = lk[o]
            starts = np.r_[0, np.flatnonzero(np.diff(ls)) + 1]
            cnt = np.diff(np.r_[starts, len(ls)])
            ids = ls[starts].astype(np.int64)
            S, M = np.zeros((len(ids), C)), np.zeros((len(ids), C), np.float32)
            for j in range(C):
                v = data[j][m]
                S[:, j] = np.add.reduceat(v[o].astype(np.float64), starts)
                srt = _sorted_within(v, lk)
                M[:, j] = (srt[starts + (cnt - 1) // 2].astype(np.float64) + srt[starts + cnt // 2]) / 2
            res[comp] = (ids, cnt, S, M)
        return res

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, res in enumerate(ex.map(do, owner_jobs(bbox, n_px, cell_z.shape, tile, halo))):
            for comp, (ids, cnt, S, M) in res.items():
                o = out[comp]
                o["n_px"][ids - 1], o["sum"][ids - 1], o["median"][ids - 1] = cnt, S, M
                o["mean"][ids - 1] = S / cnt[:, None]
            if (k + 1) % 20 == 0:
                log.info("protein aggregation job %d", k + 1)
    return out


def _sorted_within(values, labels):
    """The values ordered by label (uint64) and, within a label, by size."""
    if values.dtype.kind == "u" and values.dtype.itemsize <= 2:                 # label and value fit into one number: faster
        return np.sort((labels << np.uint64(16)) | values.astype(np.uint64)) & np.uint64(0xFFFF)
    return values[np.lexsort((values, labels))]


def save_protein(path, protein, channels):
    write_arrays(path, channels=np.array(channels, dtype=str), **{f"{comp}__{k}": v for comp, d in protein.items() for k, v in d.items()})


def load_protein(path):
    """(aggregates, channel names) of ``save_protein``; no names in a file of slidereg 0.3."""
    z = np.load(path)
    return {comp: {k: z[f"{comp}__{k}"] for k in STATS} for comp in COMPARTMENTS}, z["channels"].tolist() if "channels" in z else None


def protein_anndata(protein, channels, cell_ids):
    """The aggregates as AnnData: X = whole-cell mean; layers ``<compartment>_<stat>``; obs = pixel counts."""
    import anndata as ad
    import pandas as pd

    obs = pd.DataFrame(dict(cell_id=np.asarray(cell_ids), label_id=np.arange(1, len(cell_ids) + 1, dtype=np.uint32)))
    for comp, d in protein.items():
        obs[f"{comp}_n_px"] = d["n_px"]
    obs.index = obs.cell_id.astype(str).values
    a = ad.AnnData(X=protein["cell"]["mean"].astype(np.float32), obs=obs, var=pd.DataFrame(index=list(channels)))
    for comp, d in protein.items():
        for stat in ("mean", "sum", "median"):
            a.layers[f"{comp}_{stat}"] = np.asarray(d[stat], np.float32 if stat != "sum" else np.float64)
    return a


def write_protein_table(path, protein, channels, cell_ids):
    """The aggregates as a wide table, one row per cell (``qc/<name>_protein_<masks>.parquet``)."""
    table = protein_frame(protein, channels)
    table.insert(0, "cell_id", cell_ids)
    table.insert(1, "label_id", np.arange(1, len(table) + 1, dtype=np.uint32))
    write_table(path, table)


def protein_frame(protein, channels, prefix=""):
    """Wide table (one row per label, row = label_id - 1) of the protein aggregates."""
    import pandas as pd

    cols = {}
    for comp, d in protein.items():
        cols[f"{prefix}{comp}_n_px"] = d["n_px"]
        for stat in ("mean", "sum", "median"):
            for j, ch in enumerate(channels):
                cols[f"{prefix}{comp}_{stat}_{ch}"] = d[stat][:, j]
    return pd.DataFrame(cols)


def nuclear_enrichment(protein, channels, marker="DAPI"):
    """median over cells of log2((nucleus mean + 1) / (cytoplasm mean + 1)) for one marker (rises when the nucleus mask
    sits on the nuclei)."""
    j = resolve_channel_index(marker, channels)
    e = np.log2((protein["nucleus"]["mean"][:, j] + 1) / (protein["cytoplasm"]["mean"][:, j] + 1))
    e = e[np.isfinite(e)]
    return dict(marker=marker, median=float(np.median(e)), mean=float(np.mean(e)), n=int(len(e)))
