"""What slidereg reads from a Xenium output folder besides the images: cells, cell and nucleus outlines, the count matrix and
the names of the stains."""
from __future__ import annotations

from pathlib import Path

import numpy as np


def load_xenium_cells(xenium_dir, columns=("cell_id", "x_centroid", "y_centroid")):
    """Xenium ``cells.parquet`` (centroids in um) as a DataFrame."""
    import pyarrow.parquet as pq

    return pq.read_table(Path(xenium_dir) / "cells.parquet", columns=list(columns)).to_pandas()


def load_xenium_polygons(xenium_dir, boundaries="cell", per_nucleus=False):
    """Xenium cell (or nucleus) boundaries as a GeoDataFrame in Xenium um, with a ``cell_id`` column
    (the same ids also label the index, so ``gdf.loc[cell_id]`` works).

    Reads ``cell_boundaries.parquet`` directly (vertices of a cell are consecutive rows). One or two cells in a hundred have
    several nuclei. By default there is one row per cell, and the vertices of its nuclei follow each other in one ring: right
    for a position per cell. ``per_nucleus=True`` gives one row per nucleus: right for drawing.
    """
    import geopandas as gpd
    import pyarrow.parquet as pq
    import shapely

    file = pq.ParquetFile(Path(xenium_dir) / f"{dict(cell='cell_boundaries', nucleus='nucleus_boundaries')[boundaries]}.parquet")
    split = ["label_id"] if per_nucleus and "label_id" in file.schema_arrow.names else []
    t = file.read(columns=["cell_id", "vertex_x", "vertex_y", *split])
    ids = t.column("cell_id").to_pandas()
    codes, uniq = ids.factorize()
    if split:
        codes, _ = t.column("label_id").to_pandas().factorize()
        uniq = ids.values[np.unique(codes, return_index=True)[1]]
    if np.any(np.diff(codes) < 0):                      # vertices of a cell must be contiguous
        order = np.argsort(codes, kind="stable")
        codes = codes[order]
    else:
        order = slice(None)
    xy = np.column_stack([t.column("vertex_x").to_numpy()[order],
                          t.column("vertex_y").to_numpy()[order]])
    rings = shapely.linearrings(xy, indices=codes)
    gdf = gpd.GeoDataFrame({"cell_id": uniq}, geometry=shapely.polygons(rings))
    gdf.index = np.asarray(uniq)
    return gdf


def check_files(folder, *names):
    """Raise a FileNotFoundError that names the files missing in a Xenium output folder (or one of ``segment-nuclei``)."""
    if missing := [n for n in names if not (Path(folder) / n).exists()]:
        raise FileNotFoundError(f"{folder}: no {', no '.join(missing)}")


def is_xenium(path):
    """True for a Xenium output folder."""
    return (Path(path) / "experiment.xenium").exists()


def has_nuclei(folder):
    """True if ``folder`` holds nucleus outlines in the Xenium layout."""
    return (Path(folder) / "nucleus_boundaries.parquet").exists()


def stain_names(xenium_dir):
    """The morphology channels other than DAPI, as named in the image: the cell segmentation stains (boundary, interior RNA,
    interior protein) and, for a gene and protein run, the protein markers."""
    from .images import open_pyramid

    return [str(c) for c in open_pyramid(xenium_dir, "xenium")[0].channel_names if str(c).upper() != "DAPI"]


def read_counts(xenium_dir):
    """(genes, proteins) of ``cell_feature_matrix.h5`` as AnnData; proteins is None for a run without protein features."""
    import scanpy as sc

    a = sc.read_10x_h5(Path(xenium_dir) / "cell_feature_matrix.h5", gex_only=False)
    kind = a.var["feature_types"].astype(str).values
    genes, proteins = (a[:, kind == k].copy() for k in ("Gene Expression", "Protein Expression"))
    for x in (genes, proteins):
        x.var_names_make_unique()
    return genes, proteins if proteins.n_vars else None
