"""A small made-up slide to try slidereg on, and to test it: one tissue seen by a Xenium run, an H&E and a CODEX scan.

The nuclei are drawn from the same outlines in every image, moved by a known transform (turn, scale, shift and a smooth warp of a
few um), so a registration can be compared with the truth and not only with itself. ``slidereg example-data`` writes one."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter

from .core.extras import need

STAINS = ("ATP1A1/CD45/E-Cadherin", "18S")
CONFIG = """\
# slidereg register --config images.yaml      (paths count from this file)
images:
  xenium: xenium
  he: {path: he.tif, px_um: 0.25}       # this TIFF does not state its pixel size
  codex: codex.ome.tif
fixed: he                               # the image that stays; every other one is moved onto it
out: registered
"""


class Truth:
    """Xenium um -> image um: turn by ``quarter`` x 90 degrees, scale, shift, smooth warp of ``warp_um``."""

    def __init__(self, size_um, quarter=0, scale=1.0, shift=(0.0, 0.0), warp_um=0.0, wave_um=700.0):
        self.size, self.quarter, self.scale, self.shift, self.warp, self.wave = size_um, quarter, scale, shift, warp_um, wave_um

    def __call__(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        k = 2 * np.pi / self.wave
        u = x + self.warp * np.sin(k * y) * np.cos(.6 * k * x) - self.size / 2
        v = y + self.warp * np.cos(k * x + 1) - self.size / 2
        for _ in range(self.quarter):
            u, v = -v, u
        return u * self.scale + self.size / 2 + self.shift[0], v * self.scale + self.size / 2 + self.shift[1]

    def result(self, fixed_px_um, moving_px_um, spacing_um=10.0):
        """The truth as a ``RegistrationResult`` (Xenium -> this image; both images are ``size`` um wide and high)."""
        from .core.compose import _to_oriented_um
        from .core.field import DisplacementField
        from .core.orient import OPS
        from .core.result import RegistrationResult

        extent, nodes = (self.size, self.size), np.arange(0, self.size + 2 * spacing_um, spacing_um)
        X, Y = np.meshgrid(nodes, nodes)
        p, t = np.column_stack([X.ravel(), Y.ravel()]), np.column_stack([a.ravel() for a in self(X, Y)])
        op = min(OPS, key=lambda o: np.var(_to_oriented_um(t, o, extent) - p, axis=0).sum())
        d = _to_oriented_um(t, op, extent) - p
        return RegistrationResult(op=op, field=DisplacementField(d[:, 0].reshape(X.shape), d[:, 1].reshape(X.shape), spacing_um, (0.0, 0.0)),
                                  fixed_extent_um=extent, moving_extent_um=extent, moving_px0_um=moving_px_um, fixed_px0_um=fixed_px_um)


def tissue(size_um=700.0, margin_um=60.0, spacing_um=13.0, seed=0):
    """Centres of the nuclei (a jittered grid inside a blob of tissue) and their outlines, um."""
    rng = np.random.default_rng(seed)
    g = np.arange(margin_um, size_um - margin_um, spacing_um)
    c = np.stack(np.meshgrid(g, g), -1).reshape(-1, 2) + rng.uniform(-.3, .3, (len(g) ** 2, 2)) * spacing_um
    d = c - size_um / 2
    angle = np.arctan2(d[:, 1], d[:, 0])
    edge = (size_um / 2 - margin_um) * (.82 + .12 * np.cos(3 * angle + .5) + .06 * np.sin(5 * angle))       # no symmetry
    c = c[(np.hypot(*d.T) < edge) & (rng.random(len(c)) > .15)]
    a, b, turn = rng.uniform(3.2, 5.2, len(c)), rng.uniform(2.3, 3.6, len(c)), rng.uniform(0, np.pi, len(c))
    t = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    e = np.stack([a[:, None] * np.cos(t), b[:, None] * np.sin(t)], -1)
    turned = np.stack([e[..., 0] * np.cos(turn)[:, None] - e[..., 1] * np.sin(turn)[:, None],
                       e[..., 0] * np.sin(turn)[:, None] + e[..., 1] * np.cos(turn)[:, None]], -1)
    return c, c[:, None] + turned, rng.uniform(.5, 1, len(c))


def paint(shape, px_um, outlines, values, blur_um=.35):
    """Filled outlines (um) as a float32 image, later ones on top."""
    from skimage.draw import polygon

    img = np.zeros(shape, np.float32)
    for o, v in zip(outlines, values):
        r, c = polygon(o[:, 1] / px_um - .5, o[:, 0] / px_um - .5, shape)
        img[r, c] = v
    return gaussian_filter(img, blur_um / px_um)


def grown(centres, outlines, by_um):
    """The outlines moved outwards by ``by_um``: cells around the nuclei."""
    d = outlines - centres[:, None]
    return centres[:, None] + d * (1 + by_um / np.hypot(d[..., 0], d[..., 1]))[..., None]


def write_ome(path, planes, names, px_um):
    """A (C, Y, X) uint16 OME-TIFF with one half-size level."""
    with tifffile.TiffWriter(path, ome=True) as tw:
        tw.write(planes, subifds=1, photometric="minisblack", tile=(256, 256),
                 metadata={"axes": "CYX", "PhysicalSizeX": px_um, "PhysicalSizeY": px_um, "Channel": {"Name": list(names)}})
        tw.write(planes[:, ::2, ::2], subfiletype=1, photometric="minisblack", tile=(256, 256))


def write_10x(path, barcodes, genes, proteins=()):
    """A minimal cell_feature_matrix.h5: cell i has i % 7 + 1 counts of every gene and i % 5 + 1 of every protein."""
    import h5py

    n, names = len(barcodes), [*genes, *proteins]
    counts = np.concatenate([np.repeat((np.arange(n) % 7 + 1)[:, None], len(genes), 1), np.repeat((np.arange(n) % 5 + 1)[:, None], len(proteins), 1)], 1)
    with h5py.File(path, "w") as f:
        m = f.create_group("matrix")
        m["barcodes"], m["data"] = np.array(barcodes, dtype="S"), counts.ravel().astype(np.int32)
        m["indices"] = np.tile(np.arange(len(names)), n).astype(np.int64)
        m["indptr"] = (np.arange(n + 1) * len(names)).astype(np.int64)
        m["shape"] = np.array([len(names), n], dtype=np.int32)
        ft = m.create_group("features")
        ft["id"], ft["name"] = np.array([f"F{i}" for i in range(len(names))], dtype="S"), np.array(names, dtype="S")
        ft["feature_type"] = np.array(["Gene Expression"] * len(genes) + ["Protein Expression"] * len(proteins), dtype="S")
        ft["genome"] = np.array(["Unknown"] * len(names), dtype="S")


def write_xenium(folder, size_um, centres, nuclei, bright, stains=STAINS, proteins=(), px_um=0.2125, seed=0):
    """A Xenium output folder: DAPI and stains, cell and nucleus outlines, transcripts, counts."""
    rng, n = np.random.default_rng(seed), len(centres)
    (folder / "morphology_focus").mkdir(parents=True)
    (folder / "experiment.xenium").write_text(json.dumps(dict(pixel_size=px_um, region_name="synthetic")))
    shape, cells = (int(size_um / px_um),) * 2, grown(centres, nuclei, 2.0)
    planes = [paint(shape, px_um, nuclei, bright * 3000)]
    if "ATP1A1/CD45/E-Cadherin" in stains:                                      # a ring at the cell border
        planes.append(paint(shape, px_um, [o for pair in zip(cells, grown(centres, nuclei, .8)) for o in pair], np.tile([2000., 0.], n)))
    if "18S" in stains:                                                          # the cell body; every third cell is negative
        planes.append(paint(shape, px_um, cells, np.where(np.arange(n) % 3 == 0, 100., 1500.)))
    planes = np.stack([p + rng.normal(60, 6, shape).astype(np.float32) for p in planes]).clip(0, 65535).astype(np.uint16)
    write_ome(folder / "morphology_focus" / "ch0000_dapi.ome.tif", planes, ["DAPI", *stains], px_um)
    ids = [f"{''.join(chr(97 + (i // 16 ** k) % 16) for k in range(7, -1, -1))}-1" for i in range(n)]       # Xenium's own id style
    for name, outlines in (("cell", cells), ("nucleus", nuclei)):
        pd.DataFrame(dict(cell_id=np.repeat(ids, 24), vertex_x=outlines[..., 0].ravel(), vertex_y=outlines[..., 1].ravel(),
                          label_id=np.repeat(np.arange(1, n + 1), 24))).to_parquet(folder / f"{name}_boundaries.parquet")
    pd.DataFrame(dict(cell_id=ids, x_centroid=centres[:, 0], y_centroid=centres[:, 1], cell_area=60.0)).to_parquet(folder / "cells.parquet")
    who = rng.integers(0, n, 6 * n)
    at = centres[who] + rng.normal(0, 1.5, (len(who), 2))
    pd.DataFrame(dict(transcript_id=np.arange(len(who), dtype=np.uint64), cell_id=np.array(ids)[who], feature_name=rng.choice(["G1", "G2", "G3"], len(who)),
                      x_location=at[:, 0], y_location=at[:, 1], qv=30.0)).to_parquet(folder / "transcripts.parquet")
    write_10x(folder / "cell_feature_matrix.h5", ids, ["G1", "G2", "G3"], proteins)
    return folder


def write_slides(folder, size_um=700.0, spacing_um=13.0, he=None, codex=None, stains=STAINS, proteins=(), he_px=0.25, codex_px=0.5, seed=0):
    """``xenium/``, ``he.tif`` and ``codex.ome.tif`` in ``folder``. Returns dict(xenium, he, codex, truth = {he, codex: ``Truth``}, centres)."""
    centres, nuclei, bright = tissue(size_um, spacing_um=spacing_um, seed=seed)
    truth = dict(he=he or Truth(size_um, quarter=1, scale=1.004, shift=(6., -9.), warp_um=2.5),
                 codex=codex or Truth(size_um, quarter=2, scale=.997, shift=(-8., 5.), warp_um=2.0, wave_um=900.))
    move = lambda name, o: np.stack(truth[name](o[..., 0], o[..., 1]), -1)
    rng = np.random.default_rng(seed + 1)

    n = int(size_um / he_px)                                                     # H&E: purple nuclei on pink tissue on white
    nuc = paint((n, n), he_px, move("he", nuclei), bright)[..., None]
    body = paint((n, n), he_px, move("he", grown(centres, nuclei, 6.)), np.ones(len(centres)), 1.5)[..., None]
    rgb = 242 - body * [22., 70., 38.] - nuc * [110., 95., 55.] + rng.normal(0, 3, (n, n, 1))
    tifffile.imwrite(folder / "he.tif", rgb.clip(0, 255).astype(np.uint8), photometric="rgb", tile=(256, 256))

    n = int(size_um / codex_px)                                                  # CODEX: DAPI, a marker of every fourth cell
    cells, positive = move("codex", grown(centres, nuclei, 2.)), np.arange(len(centres)) % 4 == 0
    planes = [paint((n, n), codex_px, move("codex", nuclei), bright * 9000), paint((n, n), codex_px, cells[positive], np.full(positive.sum(), 5000.))]
    planes = np.stack([p + rng.normal(300, 20, (n, n)) for p in planes]).clip(0, 65535).astype(np.uint16)
    write_ome(folder / "codex.ome.tif", planes, ["DAPI", "CD3"], codex_px)

    write_xenium(folder / "xenium", size_um, centres, nuclei, bright, stains, proteins, seed=seed)
    return dict(xenium=folder / "xenium", he=folder / "he.tif", codex=folder / "codex.ome.tif", truth=truth, centres=centres, nuclei=nuclei)


def write_example(folder, size_um=700.0, seed=0):
    """The slide of ``slidereg example-data``: ``write_slides`` plus two sample polygons (``samples.geojson``, in Xenium pixels) and
    a settings file for ``slidereg register`` (``images.yaml``). Returns the folder."""
    need("final", "h5py")
    folder = Path(folder)
    if folder.exists() and any(folder.iterdir()):
        raise ValueError(f"{folder} holds the example already: go on with slidereg register --config {folder / 'images.yaml'}"
                         if (folder / "images.yaml").exists() else f"{folder} is not empty; give a new folder")
    folder.mkdir(parents=True, exist_ok=True)
    write_slides(folder, size_um, seed=seed)
    n = int(size_um / 0.2125)
    halves = {"left": (0, 0, n // 2, n), "right": (n // 2, 0, n, n)}
    features = [dict(type="Feature", properties=dict(name=name), geometry=dict(type="Polygon", coordinates=[
        [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]])) for name, (x0, y0, x1, y1) in halves.items()]
    (folder / "samples.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=features)))
    (folder / "images.yaml").write_text(CONFIG)
    return folder
