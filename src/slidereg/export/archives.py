"""The archives of an export: the whole-slide SpatialData, and one per sample cut from it."""
from __future__ import annotations

import logging
import math
import shutil

from ..core.record import write_json
from ..io.archive import build_zarr_targz, open_zarr_targz
from ..io.xenium import read_counts
from .samples import cut_samples, sample_boxes, sample_rows
from .sdata import digest, write_spatialdata

log = logging.getLogger("slidereg")


def write_archives(s, folder, qc, t, shapes, moved, tables, outlines, archive=True, stage2_transform=None):
    """``OUT/<slide>.zarr.tar.gz`` (without ``archive``: the folder ``OUT/<slide>.zarr``) and one archive per sample in ``outlines``.
    The slide is written in $TMPDIR and compared with the target image; only the packed file is copied to the output. An archive
    that is finished and has everything is kept. ``t``: the cell table; ``moved``, ``tables``: images and per-cell tables by element name."""
    packed, loose = folder.slide_file(), folder.slide_file(archive=False)
    unit = math.lcm(*(m.factor for m in moved.values()), 1) * math.prod(s.p["scale_factors"])
    boxes = sample_boxes(outlines, s.res, s.px_um, s.p["margin_um"], unit)
    if boxes:
        qc["samples"] = sample_rows(t, boxes, folder)
    todo = {r["sample_id"]: boxes[r["sample_id"]] for r in qc.get("samples", []) if r["file"] and not folder.holds_all(folder.sample_file(r["sample_id"]))}

    def cut(zdir):
        if todo:
            cut_samples(zdir, folder, todo, t, s.px_um, s.work / "transcripts.parquet", qc["transcripts"]["features"], s.workers)

    def whole(zdir):
        if folder.holds_all(loose):
            shutil.copytree(loose, zdir)
        else:
            _write_slide(s, zdir, qc, t, shapes, moved, tables, bool(boxes), stage2_transform, folder.now["slide"])
        cut(zdir)

    if folder.holds_all(packed if archive else loose):
        if todo and archive:
            with open_zarr_targz(packed, clean=True, workers=s.workers) as arc:
                cut(arc.path)
        else:
            cut(loose)
    elif archive:
        build_zarr_targz(whole, packed, workers=s.workers)
        folder.note(packed)
        shutil.rmtree(loose, ignore_errors=True)                                # of an earlier run with archive=False
    else:
        part = loose.with_name(f"part_{loose.name}")                            # its name shows that it is not finished
        shutil.rmtree(part, ignore_errors=True)
        whole(part)
        shutil.rmtree(loose, ignore_errors=True)
        part.rename(loose)
        folder.note(loose)
    write_json(s.qc / "refinement_qc.json", qc)


def _write_slide(s, zdir, qc, t, shapes, moved, tables, has_samples, stage2_transform, slide):
    """The whole slide as SpatialData in the folder ``zdir``, its target image compared with the source."""
    import spatialdata as sd

    genes, proteins = _count_tables(s, t)
    if proteins is not None:                                                    # a gene + protein run: Xenium's own protein values
        tables = dict(tables, xenium_protein_counts=proteins)
    meta = dict(slide=slide, xenium_dir=str(s.xenium_dir), target=str(s.pair.moving.path), target_name=s.target_name,
                decision=qc["decision"], params=s.p, stage2_transform=stage2_transform, cell_anchor=qc["decision"]["anchor_dir"],
                coordinate_systems=dict(global_="target pixels (edge based; pixel (0, 0) spans [0, 1))", um="target um"),
                labels="value = Xenium label_id = row + 1 of cells.parquet; tables carry label_id and cell_id",
                transcripts="cell assignment = Xenium's (cell_id / label_id), never re-derived from the masks",
                xenium_stains=qc.get("xenium_stains"), images=qc.get("images"),
                adjacent_files=dict(cells="tables/cells.parquet", shifted_cells="tables/shifted_cells.parquet",
                                    qc="qc/refinement_qc.json", changed_pixels="qc/changed_pixels.parquet",
                                    protein_stage2_qc=None if s.image.rgb else f"qc/{s.target_name}_protein_stage2.parquet",
                                    samples="samples/" if has_samples else None, figures="figures/"))
    write_spatialdata(zdir, s.image.dask(), s.image.channel_names, s.work, genes, shapes, s.work / "transcripts.parquet",
                      qc["transcripts"]["features"], s.px_um, s.p["scale_factors"], meta, moved, tables)
    written = sd.read_zarr(str(zdir), selection=("images",)).images["target"]["scale0"]["image"].data
    source, copy = digest(s.image.dask()), digest(written)
    qc["target_checksum"] = dict(source_sha256=source, zarr_sha256=copy, identical=source == copy)
    write_json(s.qc / "refinement_qc.json", qc)
    log.info("SpatialData written; target image %s the source", "identical to" if source == copy else "DIFFERS FROM")


def _count_tables(s, t):
    """The Xenium count matrix as AnnData, genes (cell table in ``obs``) and, for a gene + protein run, proteins (else None)."""
    out = []
    for name, x in zip(("genes", "proteins"), read_counts(s.xenium_dir)):
        if x is not None:
            x = x[x.obs_names.isin(s.cells.cell_id)].copy()
            obs = t.set_index("cell_id").loc[x.obs_names]
            x.obs = (obs if name == "genes" else obs[["label_id"]]).reset_index().set_index(obs.index.astype(str))
            x.obs["cell_id"] = x.obs.index.values
            x.layers["counts"] = x.X.copy()                                     # raw Xenium counts
        out.append(x)
    return out
