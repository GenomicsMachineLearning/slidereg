"""Xenium Explorer folder from an ``export-final`` archive (``slidereg export-explorer``).

Everything in a final archive is already on the target pixel grid (images, cell polygons, transcripts), so the Explorer
folder needs no alignment file:

* ``morphology.ome.tif`` (uint16, one channel per stain): the Xenium DAPI resampled onto the target (``xenium_dapi_stage2``),
  the channels of a fluorescence target, the Xenium stains (``xenium_stains``) and further fluorescence images, as far as the
  archive has them;
* ``he_image.ome.tif`` (RGB target only): the H&E, pixel-identical to the archive's ``target``, as a tiled pyramidal RGB
  OME-TIFF on the same grid; a further RGB image becomes ``<name>.ome.tif``. In the Explorer: Images > Add image > Import
  image > "Yes, skip alignment";
* ``cells.zarr.zip`` (final or stage-2 cell polygons), ``cell_feature_matrix.zarr.zip`` (Xenium counts),
  ``transcripts.zarr.zip`` (genes only, at their final or stage-2 position), ``analysis.zarr.zip`` (cell groupings);
* ``experiment.xenium`` with the target pixel size (open this file).

Cell ids are the Xenium ``cell_id`` strings, so ``cell_id,group`` CSVs made from the original Xenium run load directly.
The Explorer files are written with sopa (``sopa.io.explorer``).
"""
from __future__ import annotations

import itertools
import json
import logging
from pathlib import Path
from unittest.mock import patch

import numpy as np

from ..core.extras import need
from ..core.record import read_json, write_json
from ..io.archive import open_zarr_targz
from ..io.ome_tiff import halving_levels, write_ome_tiff
from .sdata import META_FILE, STAINS

log = logging.getLogger("slidereg")

DEFAULT_GROUPINGS = ("sample_id", "qc_contrast_status")      # cell-table columns shown as groupings when they vary
NOT_ANNOTATED = "Not annotated"
SUMMARY = "explorer_export.json"
FILES = ("experiment.xenium", "morphology.ome.tif", "cells.zarr.zip", "cell_feature_matrix.zarr.zip", "transcripts.zarr.zip", "analysis.zarr.zip")
MANY_TRANSCRIPTS = 5e7
BYTES_PER_TRANSCRIPT = 270                  # most memory of the whole export, measured with 526 million transcripts


def _is_rgb(image):
    return image.dtype == np.uint8 and [str(c) for c in image.c.values] == ["R", "G", "B"]


def _on_grid_of(element, target):
    """Pixels of an image element on the full-resolution grid of ``target`` (nearest neighbour), as (C, Y, X) dask array."""
    import dask.array as da
    from spatialdata.transformations import get_transformation

    data, out = element["scale0"].image.data, target["scale0"].image.data.shape[1:]
    a, b = (get_transformation(x, "global").to_affine_matrix(("x", "y"), ("x", "y")) for x in (element, target))
    if np.allclose(a, b) and data.shape[1:] == out:
        return data
    for axis, k, n in ((1, 1, out[0]), (2, 0, out[1])):                         # y, then x
        at = (b[k, k] * (np.arange(n) + .5) + b[k, 2] - a[k, 2]) / a[k, k]
        data = da.take(data, np.clip(np.floor(at).astype(int), 0, data.shape[axis] - 1), axis=axis)
    return data


def _as_uint16(plane, name):
    """The channel as uint16, which the Explorer needs. Other numbers that do not fit are scaled: the largest becomes 65535."""
    if plane.dtype in (np.uint8, np.uint16):
        return plane.astype(np.uint16)
    low, high = float(plane.min().compute()), float(plane.max().compute())
    if plane.dtype.kind in "iu" and low >= 0 and high <= 65535 or high <= 0:
        return plane.clip(0, 65535).astype(np.uint16)
    log.info("%s (%s, up to %g) is multiplied by %g for the Explorer", name, plane.dtype, high, 65535 / high)
    return (plane.clip(0, None) * (65535 / high)).round().astype(np.uint16)


def _collect_images(sdata, meta):
    """The channels of the morphology image as {name: 2D dask array}, and the RGB images as {file name: list of levels}. A channel
    whose name is taken already gets the name of its image in front, and a number if that is taken, too."""
    target = sdata.images["target"]
    channels, colour = {"DAPI": sdata.images["xenium_dapi_stage2"]["scale0"].image.data[0]}, {}

    def add(names, data, prefix):
        for name, plane in zip(names, data):
            tries = itertools.chain([name, f"{prefix} {name}"], (f"{prefix} {name} {i}" for i in itertools.count(2)))
            free = next(k for k in tries if k not in channels)
            channels[free] = _as_uint16(plane, free)

    names = [str(c) for c in target["scale0"].image.c.values]
    target_name = meta.get("target_name", "codex")
    if _is_rgb(target["scale0"].image):
        colour["he_image.ome.tif"] = halving_levels(target)
    else:
        add([c for c in names if target_name != "xenium" or c != "DAPI"],
            [p for c, p in zip(names, target["scale0"].image.data) if target_name != "xenium" or c != "DAPI"], target_name.upper())
    for key in sorted(set(sdata.images) - {"target", "xenium_dapi_stage2"}, key=lambda k: (k != STAINS, k)):
        image, data = sdata.images[key]["scale0"].image, _on_grid_of(sdata.images[key], target)
        if _is_rgb(image):
            colour[f"{key}.ome.tif"] = [data]
        else:
            add([str(c) for c in image.c.values], data, "Xenium" if key == STAINS else key.upper())
    return channels, colour


def _rows_of_tiles(writer, image):
    """``MultiscaleImageWriter._get_tiles`` of sopa, but a whole row of tiles is asked from dask at once. Tile by tile, dask goes
    through the plan of the complete image each time, which takes hours for a slide with many channels."""
    size = writer.tile_width
    for c in range(image.shape[0]):
        for y in range(0, image.shape[1], size):
            row = writer._scale(image[c, y:y + size].values)
            for x in range(0, image.shape[2], size):
                yield row[:, x:x + size].copy()


def _archive(source):
    """The archive to read: ``source`` itself, or the whole-slide archive in the output folder of ``export-final``."""
    source = Path(source)
    if not source.exists():
        raise FileNotFoundError(f"{source} does not exist")
    if source.is_dir() and not (source / "zarr.json").exists() and not (source / ".zgroup").exists():
        found = [f for f in source.iterdir() if f.name.endswith((".zarr", ".zarr.tar.gz"))]
        if len(found) != 1:
            raise ValueError(f"{source}: give one archive of export-final, <slide>.zarr.tar.gz or samples/<slide>__<sample>.zarr.tar.gz")
        return found[0]
    return source


def _read_annotation(path):
    """The groupings of a CSV, one row per cell_id, None without a file."""
    import pandas as pd

    if path is None:
        return None
    labels = pd.read_csv(path, dtype=str)
    if "cell_id" not in labels or labels.shape[1] < 2:
        raise ValueError(f"{path}: expected a column cell_id and at least one more; there are {', '.join(labels.columns)}")
    if labels.cell_id.duplicated().any():
        raise ValueError(f"{path}: {labels.cell_id.duplicated().sum()} cell ids stand in more than one row, for example {labels.cell_id[labels.cell_id.duplicated()].iloc[0]}")
    return labels.set_index("cell_id")


def _gene_transcripts(sdata, cells, genes):
    """The transcripts of genes (no control codewords) with their positions, None without any."""
    import pandas as pd

    points = None
    if "transcripts" in sdata.points:
        points = sdata.points["transcripts"]
        points = points[["feature_name", f"x_{cells}_px", f"y_{cells}_px"]].rename(columns={f"x_{cells}_px": "x", f"y_{cells}_px": "y"})
        points["feature_name"] = points["feature_name"].astype(pd.CategoricalDtype(list(genes)))
        points = points.dropna(subset=["feature_name"])
        points.attrs.clear()                                   # the parser sets the transformations again
    if points is None or not len(points.head(1, npartitions=-1)):
        log.warning("the archive has no transcripts of genes: the folder is written without transcripts")
        return None
    return points


def _former_export(out):
    """The files of an earlier export in ``out``. They go before new ones are written: an export with fewer files must not show
    the old ones beside its own."""
    old = read_json(out / SUMMARY)
    if old is None and (out / "experiment.xenium").exists():
        raise ValueError(f"{out} holds a Xenium folder that export-explorer did not write; use a new output folder")
    return [*FILES, *old.get("colour_images", ["he_image.ome.tif"]), SUMMARY] if old else []


def export_explorer(source, out, cells="final", annotation=None, groupings=DEFAULT_GROUPINGS, run_name=None,
                    transcripts=True, workers=None):
    """Write a Xenium Explorer folder ``out`` from a final archive (``.zarr.tar.gz``) or an unpacked ``.zarr``. An Explorer folder
    that was written there before is replaced.

    ``cells``: "final" (after cell refinement) or "stage2" (as registered) polygons and transcript positions.
    ``annotation``: CSV with a ``cell_id`` column; every other column becomes a cell grouping (missing cells:
    "Not annotated"). ``groupings``: cell-table columns added as groupings when they have more than one value. An archive without
    transcripts of genes gives a folder without transcripts.
    Returns a summary dict (also written to ``out/explorer_export.json``).
    """
    need("explorer")
    import anndata as ad
    import dask.array as da
    import geopandas as gpd
    import pandas as pd
    import spatialdata as sd
    from sopa.io import explorer as sopa_explorer
    from sopa.io.explorer.images import MultiscaleImageWriter
    from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import get_transformation

    if cells not in ("final", "stage2"):
        raise ValueError(f"cells must be 'final' or 'stage2', got {cells!r}")
    source, out, labels = _archive(source), Path(out), _read_annotation(annotation)
    former = _former_export(out)
    zarr_path = open_zarr_targz(source, workers=workers).path if source.name.endswith(".tar.gz") else source
    sdata = sd.read_zarr(str(zarr_path))
    meta_file = Path(zarr_path) / META_FILE
    meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
    polygons_key = f"cell_{cells}_polygons"
    px_um = float(get_transformation(sdata.shapes[polygons_key], "um").scale[0])      # target um per pixel

    # ---- images: every fluorescence channel in the morphology image, RGB images as files of their own ----
    grid = get_transformation(sdata.images["target"], get_all=True)                    # crop offset of a sample archive
    channels, colour = _collect_images(sdata, meta)
    morphology = da.stack(list(channels.values()))

    # ---- cells: polygons and counts keyed by the Xenium cell_id ----
    table = sdata.tables["table"]
    polygons = sdata.shapes[polygons_key]
    polygons = gpd.GeoDataFrame(geometry=polygons.geometry.values, index=polygons["cell_id"].astype(str).values)
    cell_ids = table.obs["cell_id"].astype(str).to_numpy()
    if tuple(groupings) != tuple(DEFAULT_GROUPINGS) and (missing := [k for k in groupings if k not in table.obs]):
        raise ValueError(f"no column {', '.join(missing)} in the cell table; there are {', '.join(table.obs.columns)}")
    if labels is not None and not labels.index.isin(cell_ids).any():
        raise ValueError(f"{annotation}: none of its cell ids is in the archive. It has, for example, {labels.index[0]!r}, the archive {cell_ids[0]!r}")
    out.mkdir(parents=True, exist_ok=True)
    for name in former:
        (out / name).unlink(missing_ok=True)
    write_json(out / SUMMARY, dict(source=str(source), colour_images=list(colour)))    # from here on the folder is ours
    has_polygon = pd.Index(cell_ids).isin(polygons.index)                      # np.isin compares each text with each other one
    if not has_polygon.all():
        log.warning("%d cells have no %s polygon (empty mask) and are left out", int((~has_polygon).sum()), cells)
    counts = ad.AnnData(X=table.layers["counts"][has_polygon], var=table.var.copy(),
                        obs=pd.DataFrame(dict(cell_id=cell_ids[has_polygon], region="cells"), index=cell_ids[has_polygon]))
    counts.obs["region"] = counts.obs["region"].astype("category")
    polygons = polygons.loc[counts.obs_names]

    elements = dict(
        images=dict(morphology=Image2DModel.parse(morphology, dims=("c", "y", "x"), c_coords=list(channels), transformations=grid)),
        shapes=dict(cells=ShapesModel.parse(polygons, transformations=get_transformation(sdata.shapes[polygons_key], get_all=True))),
        tables=dict(table=TableModel.parse(counts, region="cells", region_key="region", instance_key="cell_id")))
    if transcripts:
        points = _gene_transcripts(sdata, cells, counts.var_names)
        transcripts = points is not None
    if transcripts:
        if (n := len(sdata.points["transcripts"])) > MANY_TRANSCRIPTS:
            log.warning("%.0f million transcripts: sopa keeps all of them in memory, which takes about %.0f GB; without them: --no-transcripts",
                        n / 1e6, n * BYTES_PER_TRANSCRIPT / 1e9)
        elements["points"] = dict(transcripts=PointsModel.parse(points, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                                transformations=get_transformation(sdata.points["transcripts"], get_all=True), sort=True))
    export = sd.SpatialData(**elements)

    # sopa rescales images to MultiscaleImageWriter.dtype (uint8 by default, by the dtype maximum), which leaves a dim
    # uint16 DAPI almost black: write the morphology as uint16. Cell groupings and experiment.xenium are written below
    # ("-om"): sopa's write() passes pixel_size positionally into write_metadata's is_dir argument.
    with patch.multiple(MultiscaleImageWriter, create=True, dtype=np.uint16, _get_tiles=_rows_of_tiles):
        sopa_explorer.write(str(out), export, table_key="table", image_key="morphology", shapes_key="cells",
                            points_key="transcripts" if transcripts else None, gene_column="feature_name",
                            pixel_size=px_um, mode="-om" + ("" if transcripts else "t"))

    # ---- cell groupings ----
    groups = pd.DataFrame(index=counts.obs_names)
    obs = table.obs.set_index(table.obs["cell_id"].astype(str))
    for column in groupings:
        if column in obs and obs[column].nunique() > 1:
            groups[column] = obs.loc[groups.index, column].astype(str)
    if labels is not None:
        matched = groups.index.isin(labels.index).sum()
        log.info("annotation: %d of %d cells matched by cell_id", matched, len(groups))
        for column in labels.columns:
            groups[column] = labels[column].reindex(groups.index).fillna(NOT_ANNOTATED)
    if groups.shape[1]:
        sopa_explorer.write_cell_categories(str(out), ad.AnnData(obs=groups.astype("category")))

    run = run_name or "__".join(str(meta[k]) for k in ("slide", "sample_id") if meta.get(k)) or Path(zarr_path).stem
    sopa_explorer.write_metadata(str(out), run_name=run, region_name=run, n_obs=counts.n_obs, pixel_size=px_um)

    for name, levels in colour.items():
        write_ome_tiff(out / name, levels, px_um, rgb=True, workers=workers)

    summary = dict(source=str(source), cells=cells, pixel_size_um=px_um, n_cells=int(counts.n_obs),
                   n_cells_without_polygon=int((~has_polygon).sum()), morphology_channels=list(channels),
                   he_image="he_image.ome.tif" if "he_image.ome.tif" in colour else None, colour_images=list(colour),
                   groupings=list(groups.columns), run_name=run, transcripts=transcripts,
                   image_shape_yx=list(map(int, morphology.shape[1:])))
    write_json(out / SUMMARY, summary)
    log.info("Xenium Explorer folder written to %s; open %s", out, out / "experiment.xenium")
    return summary
