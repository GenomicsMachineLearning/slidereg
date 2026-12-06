"""Xenium Explorer folder from an ``export-final`` archive (``slidereg export-explorer``).

Everything in a final archive is already on the target pixel grid (images, cell polygons, transcripts), so the Explorer
folder needs no alignment file:

* ``morphology.ome.tif``: the Xenium DAPI resampled onto the target (``xenium_dapi_stage2``, uint16); for a fluorescence
  (CODEX) target its channels follow as extra channels of the same image;
* ``he_image.ome.tif`` (RGB target only): the H&E, pixel-identical to the archive's ``target``, as a tiled pyramidal RGB
  OME-TIFF on the same grid. In the Explorer: Images > Add image > Import image > "Yes, skip alignment";
* ``cells.zarr.zip`` (final or stage-2 cell polygons), ``cell_feature_matrix.zarr.zip`` (Xenium counts),
  ``transcripts.zarr.zip`` (genes only, at their final or stage-2 position), ``analysis.zarr.zip`` (cell groupings);
* ``experiment.xenium`` with the target pixel size (open this file).

Cell ids are the Xenium ``cell_id`` strings, so ``cell_id,group`` CSVs made from the original Xenium run load directly.
The Explorer files are written with sopa (``sopa.io.explorer``).
"""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

DEFAULT_GROUPINGS = ("sample_id", "qc_contrast_status")      # cell-table columns shown as groupings when they vary
NOT_ANNOTATED = "Not annotated"


def export_explorer(source, out, cells="final", annotation=None, groupings=DEFAULT_GROUPINGS, run_name=None,
                    transcripts=True, workers=None):
    """Write a Xenium Explorer folder ``out`` from a final archive (``.zarr.tar.gz``) or an unpacked ``.zarr``.

    ``cells``: "final" (after cell refinement) or "stage2" (as registered) polygons and transcript positions.
    ``annotation``: CSV with a ``cell_id`` column; every other column becomes a cell grouping (missing cells:
    "Not annotated"). ``groupings``: cell-table columns added as groupings when they have more than one value.
    Returns a summary dict (also written to ``out/explorer_export.json``).
    """
    import anndata as ad
    import geopandas as gpd
    import pandas as pd
    import spatialdata as sd
    import xarray as xr
    from sopa.io import explorer as sopa_explorer
    from sopa.io.explorer.images import MultiscaleImageWriter
    from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import get_transformation

    from .archive import open_zarr_targz

    if cells not in ("final", "stage2"):
        raise ValueError(f"cells must be 'final' or 'stage2', got {cells!r}")
    source, out = Path(source), Path(out)
    zarr_path = open_zarr_targz(source, workers=workers).path if source.name.endswith(".tar.gz") else source
    sdata = sd.read_zarr(str(zarr_path))
    meta_file = Path(zarr_path) / "slidereg_final_export.json"
    meta = json.loads(meta_file.read_text()) if meta_file.exists() else {}
    polygons_key = f"cell_{cells}_polygons"
    px_um = float(get_transformation(sdata.shapes[polygons_key], "um").scale[0])      # target um per pixel
    out.mkdir(parents=True, exist_ok=True)

    # ---- images: Xenium DAPI (+ fluorescence target channels) as the morphology; an RGB target as a separate H&E ----
    target = sdata.images["target"]["scale0"].image
    dapi = sdata.images["xenium_dapi_stage2"]["scale0"].image
    grid = get_transformation(sdata.images["target"], get_all=True)                    # crop offset of a sample archive
    is_rgb = target.dtype == np.uint8 and list(target.c.values) == ["R", "G", "B"]
    morphology = dapi.assign_coords(c=["DAPI"])
    if not is_rgb:
        names = [f"CODEX {c}" if c == "DAPI" else str(c) for c in target.c.values]
        morphology = xr.concat([morphology, target.astype(np.uint16).assign_coords(c=names)], dim="c")

    # ---- cells: polygons and counts keyed by the Xenium cell_id ----
    table = sdata.tables["table"]
    polygons = sdata.shapes[polygons_key]
    polygons = gpd.GeoDataFrame(geometry=polygons.geometry.values, index=polygons["cell_id"].astype(str).values)
    cell_ids = table.obs["cell_id"].astype(str).to_numpy()
    has_polygon = np.isin(cell_ids, polygons.index)
    if not has_polygon.all():
        log.warning("%d cells have no %s polygon (empty mask) and are left out", (~has_polygon).sum(), cells)
    counts = ad.AnnData(X=table.layers["counts"][has_polygon], var=table.var.copy(),
                        obs=pd.DataFrame(dict(cell_id=cell_ids[has_polygon], region="cells"), index=cell_ids[has_polygon]))
    counts.obs["region"] = counts.obs["region"].astype("category")
    polygons = polygons.loc[counts.obs_names]

    elements = dict(
        images=dict(morphology=Image2DModel.parse(morphology.data, dims=("c", "y", "x"), c_coords=list(morphology.c.values),
                                                  transformations=grid)),
        shapes=dict(cells=ShapesModel.parse(polygons, transformations=get_transformation(sdata.shapes[polygons_key], get_all=True))),
        tables=dict(table=TableModel.parse(counts, region="cells", region_key="region", instance_key="cell_id")))
    if transcripts:
        points = sdata.points["transcripts"]
        genes = list(counts.var_names)
        keep = points[["feature_name", f"x_{cells}_px", f"y_{cells}_px"]].rename(columns={f"x_{cells}_px": "x", f"y_{cells}_px": "y"})
        keep = keep[keep["feature_name"].astype(str).isin(genes)]                       # genes only, no control codewords
        keep["feature_name"] = keep["feature_name"].astype(str).astype(pd.CategoricalDtype(genes))
        keep.attrs.clear()                                     # transformations are set again by the parser below
        elements["points"] = dict(transcripts=PointsModel.parse(keep, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                                transformations=get_transformation(points, get_all=True)))
    export = sd.SpatialData(**elements)

    # sopa rescales images to MultiscaleImageWriter.dtype (uint8 by default, by the dtype maximum), which leaves a dim
    # uint16 DAPI almost black: write the morphology as uint16. Cell groupings and experiment.xenium are written below
    # ("-om"): sopa's write() passes pixel_size positionally into write_metadata's is_dir argument.
    default_dtype = MultiscaleImageWriter.dtype
    MultiscaleImageWriter.dtype = np.uint16
    try:
        sopa_explorer.write(str(out), export, table_key="table", image_key="morphology", shapes_key="cells",
                            points_key="transcripts" if transcripts else None, gene_column="feature_name",
                            pixel_size=px_um, mode="-om" + ("" if transcripts else "t"))
    finally:
        MultiscaleImageWriter.dtype = default_dtype

    # ---- cell groupings ----
    groups = pd.DataFrame(index=counts.obs_names)
    obs = table.obs.set_index(table.obs["cell_id"].astype(str))
    for column in groupings:
        if column in obs and obs[column].nunique() > 1:
            groups[column] = obs.loc[groups.index, column].astype(str)
    if annotation is not None:
        labels = pd.read_csv(annotation, dtype=str).set_index("cell_id")
        matched = groups.index.isin(labels.index).sum()
        log.info("annotation: %d of %d cells matched by cell_id", matched, len(groups))
        for column in labels.columns:
            groups[column] = labels[column].reindex(groups.index).fillna(NOT_ANNOTATED)
    if groups.shape[1]:
        sopa_explorer.write_cell_categories(str(out), ad.AnnData(obs=groups.astype("category")))

    run = run_name or "__".join(str(meta[k]) for k in ("slide", "sample_id") if meta.get(k)) or Path(zarr_path).stem
    sopa_explorer.write_metadata(str(out), run_name=run, region_name=run, n_obs=counts.n_obs, pixel_size=px_um)

    if is_rgb:
        write_rgb_ome_tiff(out / "he_image.ome.tif", sdata.images["target"], px_um, workers=workers)

    summary = dict(source=str(source), cells=cells, pixel_size_um=px_um, n_cells=int(counts.n_obs),
                   n_cells_without_polygon=int((~has_polygon).sum()), morphology_channels=list(map(str, morphology.c.values)),
                   he_image="he_image.ome.tif" if is_rgb else None, groupings=list(groups.columns), run_name=run,
                   transcripts=transcripts, image_shape_yx=list(map(int, dapi.shape[1:])))
    (out / "explorer_export.json").write_text(json.dumps(summary, indent=1))
    log.info("Xenium Explorer folder written to %s; open %s", out, out / "experiment.xenium")
    return summary


def write_rgb_ome_tiff(path, multiscale, px_um, tile=1024, workers=None):
    """A (3, Y, X) uint8 SpatialData multiscale image -> pyramidal, tiled, interleaved-RGB OME-TIFF (zlib, lossless).

    Uses the stored pyramid levels while each halves the previous one, then halves (2 x 2 mean) until the level fits in
    one tile, as the Explorer expects. Read and written in row bands of one tile height, so a whole slide never sits
    in memory.
    """
    import dask.array as da
    import tifffile

    from .parallel import resolve_workers

    levels = [multiscale["scale0"].image.data]
    for name in list(multiscale.keys())[1:]:
        level = multiscale[name].image.data
        if all(abs(2 * new - old) <= 1 for new, old in zip(level.shape[1:], levels[-1].shape[1:])):
            levels.append(level)
        else:
            break
    while max(levels[-1].shape[1:]) > tile:
        levels.append(da.coarsen(np.mean, levels[-1], {1: 2, 2: 2}, trim_excess=True).round().astype(np.uint8))

    def tiles(level):
        for r in range(0, level.shape[1], tile):
            band = np.moveaxis(np.asarray(level[:, r:r + tile]), 0, -1)              # (rows, X, 3)
            for c in range(0, level.shape[2], tile):
                block = np.zeros((tile, tile, 3), np.uint8)
                part = band[:, c:c + tile]
                block[:part.shape[0], :part.shape[1]] = part
                yield block

    options = dict(photometric="rgb", tile=(tile, tile), compression="zlib", resolutionunit="CENTIMETER",
                   maxworkers=resolve_workers(workers))
    with tifffile.TiffWriter(path, bigtiff=True) as tif:
        for i, level in enumerate(levels):
            shape = (level.shape[1], level.shape[2], 3)
            resolution = (1e4 / (px_um * 2**i),) * 2
            if i == 0:
                tif.write(tiles(level), shape=shape, dtype=np.uint8, subifds=len(levels) - 1, resolution=resolution,
                          metadata=dict(axes="YXS", PhysicalSizeX=px_um, PhysicalSizeXUnit="µm", PhysicalSizeY=px_um,
                                        PhysicalSizeYUnit="µm"), **options)
            else:
                tif.write(tiles(level), shape=shape, dtype=np.uint8, subfiletype=1, resolution=resolution, **options)
