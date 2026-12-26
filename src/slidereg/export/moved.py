"""What an export brings onto the target grid besides the target itself: the Xenium stains and further registered images, each
with its intensities per cell."""
from __future__ import annotations

import logging

from ..core.compose import transform_between
from ..core.labels import label_stats
from ..io.grid import image_on_grid
from ..io.xenium import stain_names
from .protein import aggregate_protein, load_protein, protein_anndata, save_protein, write_protein_table
from .sdata import STAINS, MovedImage
from .warp import coarser, grid_factor, load_inverse_map, write_image

log = logging.getLogger("slidereg")


def moved_images(s, folder, cdir, images, stats):
    """The Xenium stains and all further images of the export. ``images``: {name: (source, transform Xenium um -> its um)} of
    those that were named in this run; the others are in ``work/`` from an earlier one. Returns ({element: ``MovedImage``},
    {table name: AnnData}, what is known about the stains, {name: what is known about an image})."""
    import zarr

    moved, tables, stain_info, info, ids = {}, {}, None, {}, s.cells.cell_id.values
    if stains := [k for k in stain_names(s.xenium_dir) if k in folder.now["xenium_stains"]]:
        moved[STAINS] = MovedImage(_move_stains(s, stains), stains)
        tables["xenium_protein"] = protein_anndata(_measure_stains(s, cdir, stains), stains, ids)
        stain_info = dict(channels=stains, image=STAINS, table="xenium_protein")
    for name in folder.now["images"]:
        f, raw = folder.image_file(name), folder.table_file(name)
        if name in images:
            _move_image(s, name, *images[name], stats, f, raw)
        if not f.exists():                                                      # in the archives, which are finished
            info[name] = folder.qc["images"][name]
            continue
        a = dict(zarr.open(str(f), mode="r").attrs)
        moved[name] = MovedImage(f, a["channels"], a["factor"])
        info[name] = dict(path=a["source"], channels=a["channels"], pixel_size_um=a["pixel_size_um"], table=None)
        if raw.exists():
            protein, channels = load_protein(raw)
            tables[f"{name}_protein"] = protein_anndata(protein, channels, ids)
            outside = int(((stats.n_px[1:] > 0) & (protein["cell"]["n_px"] == 0)).sum())
            info[name].update(table=f"{name}_protein", cells_outside=outside)
            if outside:
                log.warning("%s does not show %d cells: they have no value (NaN) in %s_protein", name, outside, name)
    return moved, tables, stain_info, info


def _move_stains(s, stains):
    import zarr

    f = s.work / f"{STAINS}.zarr"
    if not f.exists() or list(zarr.open(str(f), mode="r").attrs["channels"]) != stains:
        view = image_on_grid(s.pair.fixed, load_inverse_map(s.work / "inverse_map.npz"), s.shape, s.px_um, stains)
        write_image(view, f, s.p["tile_px"], s.workers, note="Xenium stains (morphology_focus) through the stage-2 transform, bilinear")
    return f


def _measure_stains(s, cdir, stains):
    """Per cell on the original pixels, with Xenium's own masks: no resampling, no registration error."""
    import zarr

    raw = s.work / "xenium_protein.npz"
    if not raw.exists() or load_protein(raw)[1] != stains:
        image = s.pair.fixed.full()
        cell, nucleus = (zarr.open(str(cdir / f"canonical_{k}_labels.zarr"), mode="r") for k in ("cell", "nucleus"))
        st = label_stats(cell, s.n, s.p["tile_px"], s.workers)
        pr = aggregate_protein(cell, nucleus, image, st.bbox(), st.n_px, s.n, s.p["tile_px"], workers=s.workers,
                               channels=[image.channel_names.index(k) for k in stains])
        write_protein_table(s.qc / "xenium_protein_native.parquet", pr, stains, s.cells.cell_id.values)
        save_protein(raw, pr, stains)
    return load_protein(raw)[0]


def _move_image(s, name, source, res, stats, f, raw):
    """``f``: the image on the target grid; ``raw``: for a fluorescence image, its intensity per cell. The per-cell shifts were
    measured against the target, so the cells are taken where the registration of this image puts them (stage 2)."""
    full, k = source.full(), grid_factor(source, s.px_um)
    if f.exists() and (full.rgb or raw.exists()):
        return
    to_image = (res if s.is_run else transform_between(s.res, res)).to_moving_um
    if not f.exists():
        write_image(image_on_grid(source, to_image, coarser(s.shape, k), k * s.px_um), f, s.p["tile_px"], s.workers, source=source.path,
                    factor=k, note="on the target grid, bilinear")
    if not full.rgb:
        pr = aggregate_protein(*s.masks("stage2"), image_on_grid(source, to_image, s.shape, s.px_um), stats.bbox(), stats.n_px, s.n,
                               s.p["tile_px"], workers=s.workers)
        write_protein_table(s.qc / f"{name}_protein_stage2.parquet", pr, full.channel_names, s.cells.cell_id.values)
        save_protein(raw, pr, full.channel_names)
