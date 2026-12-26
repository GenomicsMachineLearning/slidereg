"""The final registered export of one slide: ``export_final``. One SpatialData zarr on the target's own pixel grid, plus tables,
figures and a report.

The tissue transform T (Xenium um -> target um) is stored and is not estimated again. On top of it every Xenium cell may get
its own residual translation t (target um) from the cell-anchor matcher (``refine.cell_anchor``, frozen gates). Shifts are
applied only if the slide passes the null control (real proposals pass the contrast gate at least ``null_ratio_min`` times
as often as the same proposals rotated by a random angle); otherwise final = stage 2.

Masks (all on the TARGET pixel grid, values = Xenium ``label_id`` = row index + 1 of ``cells.parquet``, never renumbered):

* ``stage2``: target pixel q takes the canonical Xenium label at T^-1(q) (nearest neighbour).
* ``final``: a shifted cell c claims the pixels q with canonical label c at T^-1(q - t_c) (one resampling from the original
  mask, so t = 0 gives stage 2 exactly); unshifted cells claim their stage-2 pixels. ``refine.relax`` settles overlaps, fills
  small gaps and undoes shifts that would break a cell.

Also on the target grid, when asked for: the Xenium stains (``xenium_stains``) and further images that were registered to the
same Xenium run (``images``). Every step is a function; a step is skipped when its output exists, so an interrupted export
goes on where it stopped. What the folder was made from, and what it holds, is kept by ``export.folder``.
"""
from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..core.compose import identity
from ..core.extras import need
from ..core.labels import LabelStats
from ..core.names import check_image_names
from ..core.parallel import resolve_workers
from ..core.polygons import outline_ids, read_polygons
from ..core.record import INPUTS, content_id, read_json, write_json, write_table
from ..core.result import RegistrationResult, final_transform, load_result
from ..io.images import Image
from ..io.source import ImageSource, Pair
from ..io.xenium import check_files, stain_names
from ..refine.cell_anchor import evaluate_independent, run_cell_anchor
from ..refine.clusters import build_clusters, load_shifts, no_shifts, refine_all, write_final
from .archives import write_archives
from .figures import draw_all_images, draw_overview, draw_rois, select_rois, window_qc
from .folder import ExportFolder
from .masks import build_canonical_masks
from .moved import moved_images
from .polygons import polygons_from_labels
from .protein import aggregate_protein, load_protein, nuclear_enrichment, protein_anndata, save_protein, write_protein_table
from .report import write_report
from .samples import assign_samples
from .tables import cell_table, refinement_qc
from .transcripts import transform_transcripts
from .warp import warp_stage2

log = logging.getLogger("slidereg")

FINAL = dict(r_gap_um=1.0, r_allow_um=1.0, max_iter=10, null_ratio_min=2.0, area_flag=0.2, top_frac=0.005,
             contrast_fail_quantile=0.05, roi_um=40.0, seed=0, tile_px=4096, step_px=16,
             qc_windows=800, qc_win_um=60.0, qc_roi_um=120.0, qc_outline_panels=6,
             scale_factors=(2, 2, 2, 2), in_px_um=0.2125, margin_um=100.0)
XENIUM_FILES = ("cells.parquet", "cell_boundaries.parquet", "nucleus_boundaries.parquet", "transcripts.parquet", "cell_feature_matrix.h5")


@dataclass
class _Slide:
    """What every step needs."""

    pair: Pair                          # the Xenium run (its DAPI) and the target (its nuclear channel)
    is_run: bool                        # the target is that Xenium run itself
    res: RegistrationResult             # Xenium um -> target um
    image: Image                        # the target at full resolution
    target_name: str
    cells: object                       # cells.parquet; label_id = row + 1
    out: Path
    p: dict
    workers: int

    xenium_dir = property(lambda s: Path(s.pair.fixed.path))
    work = property(lambda s: s.out / "work")
    qc = property(lambda s: s.out / "qc")
    figures = property(lambda s: s.out / "figures")
    tables = property(lambda s: s.out / "tables")
    n = property(lambda s: len(s.cells))
    shape = property(lambda s: s.image.shape)
    px_um = property(lambda s: s.image.px_um)

    def masks(self, state):
        """(cell, nucleus) label masks of a state ('stage2' or 'final') on the target grid."""
        import zarr

        return tuple(zarr.open(str(self.work / f"{state}_{k}.zarr"), mode="r") for k in ("cell", "nucleus"))


class _Clock(dict):
    """Seconds spent per step."""

    def __init__(self):
        super().__init__()
        self.start = time.time()

    def lap(self, step):
        self[step + "_s"] = round(time.time() - self.start, 1)
        log.info("step %s done in %.0f s", step, self[step + "_s"])
        self.start = time.time()


def export_final(xenium_dir, target, stage2_dir, out_dir, anchor_dir=None, slide="slide", target_kind=None, target_px_um=None,
                 canonical_dir=None, workers=None, samples_geojson=None, archive=True, mapping=None, allow_unverified=False,
                 target_channel=None, target_name=None, xenium_stains=None, images=None, refine_cells=True, registration_check=None,
                 **params):
    """Cells, transcripts, protein and images of one slide on the pixel grid of ``target``: one SpatialData archive per slide
    and per sample, with tables, QC, figures and a report.

    ``target``: the image whose pixel grid everything is written on, kept as it is: an H&E, a CODEX / IF image, or the Xenium
    run itself. ``stage2_dir``: the stored tissue transform (Xenium um -> target um; None when the target is the Xenium run).
    ``target_channel``: its nuclear channel (default: hematoxylin, or the channel named like a nuclear stain).
    ``target_name``: names the table with the target's protein intensities, ``<target_name>_protein`` (default: codex).

    ``refine_cells``: per-cell shifts. ``anchor_dir``: a cell-anchor run on that transform (with ``independent.json``); if None it
    is run here into ``out_dir/cell_anchor``. ``canonical_dir``: Xenium masks of an earlier export of the same run.

    ``xenium_stains``: also move the staining images of the Xenium run onto the target: 'all', or a list of channel names.
    They become the image ``xenium_stains``; the table ``xenium_protein`` holds their intensity per cell, measured on the
    original pixels with Xenium's own masks. ``images``: {name: (path or ``ImageSource``, transform)}, further images that
    were registered to the same Xenium run (transform: Xenium um -> image um); a fluorescence image also gets a table
    ``<name>_protein``, measured on the stage-2 masks (NaN for a cell outside that image).

    ``samples_geojson``: sample polygons (``in_px_um`` um per unit, Xenium frame; 0.2125 = Xenium pixels): every cell gets the
    sample of the first polygon containing its centroid, and (with two or more samples) one
    ``samples/<slide>__<sample>.zarr.tar.gz`` is cut per sample (its box + ``margin_um`` on the target grid; the tables keep the
    sample's cells). ``mapping``: CSV that gives the polygons their sample ids (``tissue.mapping``); polygons with the same
    sample id are one sample. The polygons are kept in ``out_dir/samples.geojson``.

    ``archive``: pack the whole-slide zarr as ``<slide>.zarr.tar.gz`` (the directory is removed). ``registration_check``: the
    verdict of ``slidereg register`` by image name, for the report. ``params`` override ``FINAL``.

    Run again with the same ``out_dir``, it goes on after an interruption and adds samples, stains or images that are new;
    what an export holds stays in it. A folder that was made from another slide, transform or setting is refused
    (``export.folder``). Returns the QC report."""
    import pandas as pd

    need("final")
    if unknown := sorted(set(params) - set(FINAL)):
        raise TypeError(f"export_final has no setting {', '.join(unknown)}; there are {', '.join(FINAL)}")
    p, out = dict(FINAL, **params), Path(out_dir)
    pair = Pair.of(xenium_dir, target, None, target_channel, moving_kind=target_kind, moving_pixel_size_um=target_px_um).with_nuclear_channels()
    full = pair.moving.full()
    is_run = full.kind == "xenium" and Path(pair.moving.path).resolve() == Path(pair.fixed.path).resolve()
    check_files(pair.fixed.path, *XENIUM_FILES)
    if is_run:
        if xenium_stains:
            log.info("the target is the Xenium run itself, whose image shows its stains already: no xenium_stains")
        refine_cells, xenium_stains, res = False, None, identity(full.extent_um, full.px_um)            # nothing to correct either
    elif stage2_dir is None:
        raise ValueError("stage2_dir: the transform is needed, except when the target is the Xenium run itself")
    else:
        res = load_result(final_transform(stage2_dir))
        pair.check_transform(res, stage2_dir)
    own_anchor = refine_cells and anchor_dir and Path(anchor_dir).resolve() != (out / "cell_anchor").resolve()
    if own_anchor:
        check_files(anchor_dir, "cell_anchor.parquet", "independent.json")
    name = target_name or ("xenium" if is_run else "he" if full.rgb else "xenium2" if full.kind == "xenium" else "codex")
    images = {k: (v if isinstance(v, ImageSource) else ImageSource(str(v)), load_result(t)) for k, (v, t) in (images or {}).items()}
    check_image_names([name, *images], xenium=name if is_run else None)
    stains = _check_stains(pair.fixed.path, xenium_stains)
    cells = pd.read_parquet(Path(pair.fixed.path) / "cells.parquet")
    cells["cell_id"] = cells.cell_id.astype(str)
    polygons, p["in_px_um"] = _sample_polygons(out, samples_geojson, mapping, allow_unverified, p["in_px_um"])
    samples, outlines = assign_samples(cells, polygons, p["in_px_um"]) if polygons else (None, {})

    folder = ExportFolder(out, dict(
        slide=slide, pair=pair.identity(), grid=dict(shape=full.shape, pixel_size_um=full.px_um), transform=None if is_run else res.fingerprint(),
        target_name=name, cell_refinement=refine_cells, cell_anchor=content_id(Path(anchor_dir) / "cell_anchor.parquet") if own_anchor else None,
        params=p, samples=outline_ids(outlines) or None, xenium_stains=stains,
        images={k: dict(source=v.identity(), transform=t.fingerprint(), colour=v.full().rgb) for k, (v, t) in images.items()}),
        None if samples is None else samples.sample_id, np.column_stack(res.to_moving_um(cells.x_centroid.values, cells.y_centroid.values)))
    if folder.is_complete(archive):
        if not (out / "work" / "stage2_stats_cell.npz").exists():
            log.info("%s is complete, nothing to do", out)
            return folder.qc
    elif lost := [k for k in folder.now["images"] if k not in images and not folder.has_image(k)]:
        raise ValueError(f"{out} also holds {', '.join(lost)}, and its archives have to be made again, but work/ is gone: name "
                         f"{', '.join(lost)} again, too")
    folder.begin()
    if polygons:
        write_json(out / "samples.geojson", dict(type="FeatureCollection", features=polygons))

    nw = resolve_workers(workers)
    image = pair.moving.levels(cache_dir=out / "work" / "pyramid_cache", workers=nw)[0]             # cache: 1-level H&E
    s = _Slide(pair, is_run, res, image, name, cells, out, p, nw)
    clock = _Clock()
    cdir, canon = _canonical_masks(s, canonical_dir)
    clock.lap("canonical")
    stats, inverse = _stage2_masks(s, cdir)
    clock.lap("stage2_warp")
    shifts, decision = _cell_shifts(s, stage2_dir, anchor_dir, refine_cells)
    clock.lap("shifts")
    changed, per, clusters = _relaxation(s, cdir, stats["stage2"], shifts, decision)
    clock.lap("relaxation")
    stats["final"] = _final_masks(s, changed)
    clock.lap("final_masks")
    shapes, parts = _polygons(s, stats)
    clock.lap("polygons")
    tx_counts, tx = _transcripts(s, shifts, per)
    clock.lap("transcripts")
    target_table, protein = _target_protein(s, stats)
    clock.lap("protein")
    moved, tables, stain_info, image_info = moved_images(s, folder, cdir, images, stats["stage2"][0])
    if moved:
        clock.lap("moved_images")

    t = cell_table(cells, *stats["stage2"], *stats["final"], shifts, per, changed, tx_counts, parts, s.px_um, p, samples)
    _write_tables(s, t, changed)
    qc = refinement_qc(t, changed, decision, s.px_um, p)
    tx["by_group"] = _transcripts_by_group(t)
    qc.update({k: folder.qc[k] for k in ("target_checksum", "window_qc") if k in folder.qc and not (k == "window_qc" and folder.samples_changed)})
    qc.update(params=p, clusters=clusters, canonical=canon, inverse_map=inverse, transcripts=tx, protein=protein,
              grid=dict(shape=list(s.shape), pixel_size_um=s.px_um, target=str(target), target_name=name,
                        nuclear_channel=pair.moving.channel), canonical_segmentation_unchanged=True)
    qc.update({k: v for k, v in dict(xenium_stains=stain_info, images=image_info, registration_check=registration_check).items() if v})
    write_json(s.qc / "refinement_qc.json", qc)
    clock.lap("tables_qc")

    write_archives(s, folder, qc, t, shapes, moved, dict(target_table, **tables), outlines if len(outlines) > 1 else {}, archive,
                   stage2_transform=None if is_run else str(stage2_dir))
    clock.lap("archives")

    rois = _figures(s, t, changed, moved, shapes)
    clock.lap("figures")
    if not is_run and ("window_qc" not in qc or not (s.figures / "qc_nuclei_by_sample.png").exists()):
        qc["window_qc"] = window_qc(res, pair, out, out / "samples.geojson" if polygons else None, p, nw)
        _warn_if_misplaced(qc["window_qc"], s.figures)
    clock.lap("window_qc")
    qc["timings"] = dict(clock)
    write_json(s.qc / "refinement_qc.json", qc)
    write_report(out / "REPORT.html", slide, qc, rois, t)
    return qc


# ------------------------------------------------------------------------------------------------------------- checks first
def _warn_if_misplaced(w, figures):
    """Say so in the log when the windows of ``window_qc`` do not show the same nuclei in both images."""
    good = w.get("with_signal") or dict(n=0, median_um=None)
    if w["n"] >= 20 and (good["n"] < w["n"] / 4 or good["median_um"] > 2):
        median = "" if good["median_um"] is None else f", with a median shift of {good['median_um']:.1f} um"
        w["warning"] = (f"Only {good['n']} of {w['n']} windows show the same nuclei in the target{median}: the registration does not seem "
                        "to fit this image.")
        log.warning("%s Look at %s", w["warning"], figures / "qc_nuclei_by_sample.png")


def _sample_polygons(out, geojson, mapping, allow_unverified, in_px_um):
    """(features of the sample polygons, um per unit): those given now, named by ``mapping`` if there is one, else those that the
    export in ``out`` was made with, else (None, ...)."""
    from ..tissue.mapping import apply_mapping

    if mapping and not geojson:
        raise ValueError("mapping needs the GeoJSON with the tissue pieces")
    if geojson:
        return read_polygons(apply_mapping(geojson, mapping, allow_unverified=allow_unverified) if mapping else geojson), in_px_um
    old = read_json(out / INPUTS) or read_json(out / "qc" / "refinement_qc.json")
    if old and (out / "samples.geojson").exists():
        return read_polygons(out / "samples.geojson"), old["params"]["in_px_um"]
    return None, in_px_um


def _check_stains(xenium_dir, stains):
    """The stain channels to move ('all' or names -> names)."""
    if not stains:
        return []
    have = stain_names(xenium_dir)
    if not have:
        raise ValueError(f"{xenium_dir}: the morphology image has no channel besides DAPI, so there is no staining to move")
    if stains == "all":
        return have
    stains = [stains] if isinstance(stains, str) else list(stains)
    if missing := [k for k in stains if k not in have]:
        raise ValueError(f"no Xenium stain named {missing}; this run has {have}")
    return stains


# --------------------------------------------------------------------------------------------------------------------- masks
def _canonical_masks(s, canonical_dir):
    """The Xenium segmentation as label masks in the Xenium frame (label = row + 1 of cells.parquet)."""
    cdir = Path(canonical_dir) if canonical_dir else s.work / "canonical"
    if not (cdir / "canonical.json").exists():
        build_canonical_masks(s.xenium_dir, cdir, workers=s.workers)
    return cdir, read_json(cdir / "canonical.json")


def _stage2_masks(s, cdir):
    """Stage-2 masks and the Xenium DAPI on the target grid. Returns ({'stage2': (cell, nucleus) stats}, inverse-map info)."""
    files = [s.work / f"stage2_stats_{k}.npz" for k in ("cell", "nucleus")]
    if not files[0].exists():
        *st, inv = warp_stage2(s.res, cdir, s.pair.fixed.full(), s.shape, s.px_um, s.work, s.n, s.workers, s.p["tile_px"], s.p["step_px"])
        write_json(s.work / "inverse_map.json", inv)
        for f, x in reversed(list(zip(files, st))):                             # the cell file last: it marks the step as done
            x.save(f)
    return dict(stage2=tuple(LabelStats.load(f) for f in files)), read_json(s.work / "inverse_map.json")


def _cell_shifts(s, stage2_dir, anchor_dir, refine_cells):
    """The proposals per cell (rows of cells.parquet) and the decision whether the slide uses them."""
    import pandas as pd

    ids = s.cells.cell_id.values
    if not refine_cells:
        f = s.work / "contrast_stage2.parquet"
        if f.exists():
            return pd.read_parquet(f), dict(anchor_dir=None, cell_refinement=False, apply_shifts=False)
        shifts, decision = no_shifts(s.res, s.pair, s.image, ids, s.workers)
        write_table(f, shifts)
        return shifts, decision
    if anchor_dir is None:
        anchor_dir = s.out / "cell_anchor"
        if not (anchor_dir / "cell_anchor.parquet").exists():
            run_cell_anchor(s.pair, stage2_dir, anchor_dir, workers=s.workers)
        if not (anchor_dir / "independent.json").exists():
            evaluate_independent(s.pair, stage2_dir, anchor_dir, workers=s.workers)
    shifts, decision = load_shifts(anchor_dir, s.res, ids, s.px_um, s.p["null_ratio_min"])
    log.info("slide decision: %s", decision)
    return shifts, dict(decision, cell_refinement=True)


def _relaxation(s, cdir, stats, shifts, decision):
    """Apply the accepted shifts window by window. Returns (changed pixels, one row per touched label, cluster info)."""
    import pandas as pd
    import zarr

    work, p, (sc, sn) = s.work, s.p, stats
    if not (work / "changed.parquet").exists():
        app = shifts.cell_anchor_accepted.values & decision["apply_shifts"] & (sc.n_px[1:] > 0)
        lab = np.nonzero(app)[0] + 1
        shift_px = {int(k): (float(shifts.anchor_dy_px.values[k - 1]), float(shifts.anchor_dx_px.values[k - 1])) for k in lab}
        s2c, s2n = s.masks("stage2")
        clusters = build_clusters(shift_px, sc.bbox(), s2c, s.shape, int(np.ceil(p["r_allow_um"] / s.px_um)) + 2, s.workers)
        sizes = np.array([len(c["shifted"]) for c in clusters]) if clusters else np.zeros(1)
        win = np.array([(c["window"][1] - c["window"][0]) * (c["window"][3] - c["window"][2]) for c in clusters]) if clusters else np.zeros(1)
        info = dict(n_clusters=len(clusters), shifted_per_cluster_max=int(sizes.max()), window_px_max=int(win.max()),
                    window_px_median=float(np.median(win)))
        log.info("clusters: %s", info)
        imap = np.load(work / "inverse_map.npz")
        nuc_rc = np.column_stack([sn.sr / np.maximum(sn.n_px, 1) - .5, sn.sc / np.maximum(sn.n_px, 1) - .5])
        nuc_rc[sn.n_px == 0] = np.nan
        canon_cell, canon_nuc = (zarr.open(str(cdir / f"canonical_{k}_labels.zarr"), mode="r") for k in ("cell", "nucleus"))
        ctx = dict(s2c=s2c, s2n=s2n, bbox=sc.bbox(), step_px=int(imap["step_px"]), xmap=imap["xmap"], ymap=imap["ymap"],
                   mpx=float(canon_cell.attrs["pixel_size_um"]), canon_cell=canon_cell, canon_nuc=canon_nuc, shift_px=shift_px,
                   nuc_rc=nuc_rc, r_px=min(p["r_gap_um"], p["r_allow_um"]) / s.px_um, max_iter=p["max_iter"])
        changed, per = refine_all(clusters, ctx, s.workers)
        write_table(work / "per_label.parquet", per)
        write_json(work / "clusters.json", info)
        write_table(work / "changed.parquet", changed)
    return pd.read_parquet(work / "changed.parquet"), pd.read_parquet(work / "per_label.parquet"), read_json(work / "clusters.json")


def _final_masks(s, changed):
    """final = stage 2 with the changed pixels. Returns the (cell, nucleus) statistics."""
    files = [s.work / f"final_stats_{k}.npz" for k in ("cell", "nucleus")]
    if not files[0].exists():
        cell, nucleus = write_final(s.work, changed, s.shape, s.n, s.p["tile_px"], s.workers)
        nucleus.save(files[1])
        cell.save(files[0])
    return tuple(LabelStats.load(f) for f in files)


def _polygons(s, stats):
    """Outlines of the four masks. Returns ({element name: GeoDataFrame}, {state: number of pieces per cell})."""
    import geopandas as gpd

    polygons = {}
    for state, st in stats.items():
        for kind, mask, x in zip(("cell", "nucleus"), s.masks(state), st):
            f = s.work / f"polygons_{kind}_{state}.parquet"
            if not f.exists():
                write_table(f, polygons_from_labels(mask, x.bbox(), x.n_px, s.cells.cell_id.values, state, s.p["tile_px"], workers=s.workers))
            polygons[f"{kind}_{state}_polygons"] = gpd.read_parquet(f)
    return polygons, {state: polygons[f"cell_{state}_polygons"].set_index("label_id").n_parts for state in stats}


# ---------------------------------------------------------------------------------------------------- transcripts and protein
def _transcripts(s, shifts, per):
    """``work/transcripts.parquet``: every transcript at its stage-2 and its final position. Returns (counts per cell, summary)."""
    import pandas as pd

    points, per_cell, summary = s.work / "transcripts.parquet", s.qc / "transcripts_per_cell.parquet", s.qc / "transcripts.json"
    if not (points.exists() and per_cell.exists()):
        app = (per.drop_duplicates("label_id").set_index("label_id").shift_applied.reindex(np.arange(1, s.n + 1))
               .fillna(False).astype(bool).values)
        shift_um = np.column_stack([np.where(app, shifts.anchor_dx_um, 0.0), np.where(app, shifts.anchor_dy_um, 0.0)])
        counts, info = transform_transcripts(s.xenium_dir, s.res, s.cells.cell_id.values, shift_um, s.px_um,
                                             *(s.masks(k)[0] for k in ("stage2", "final")), points)
        write_json(summary, info)
        write_table(per_cell, counts)
    return pd.read_parquet(per_cell), read_json(summary)


def _target_protein(s, stats):
    """Intensities of a fluorescence target per cell: on the final masks (table) and on the stage-2 masks (QC)."""
    if s.image.rgb:
        return {}, {}
    names, ids, qc = list(s.image.channel_names), s.cells.cell_id.values, {}
    for state, (cell, _) in stats.items():
        f, wide = s.work / f"protein_{state}.npz", s.qc / f"{s.target_name}_protein_{state}.parquet"
        if not (f.exists() and wide.exists()):
            pr = aggregate_protein(*s.masks(state), s.image, cell.bbox(), cell.n_px, s.n, s.p["tile_px"], workers=s.workers)
            write_protein_table(wide, pr, names, ids)
            save_protein(f, pr, names)
        pr, _ = load_protein(f)
        qc[state] = nuclear_enrichment(pr, names, s.pair.moving.channel)
    return {f"{s.target_name}_protein": protein_anndata(pr, names, ids)}, dict(qc, channels_aggregated=names, channels_not_aggregated=[])


# -------------------------------------------------------------------------------------------------------------------- tables
def _write_tables(s, t, changed):
    t.to_parquet(s.tables / "cells.parquet")
    t[t.shift_applied & (t.anchor_shift_um > 0)].to_parquet(s.tables / "shifted_cells.parquet")
    t[t.flag_large_area_change].to_parquet(s.qc / "large_area_change_cells.parquet")
    top = t[t.boundary_relaxed | t.cell_shifted].assign(abs_change=lambda d: d.cell_area_change.abs())
    top.nlargest(max(int(np.ceil(s.p["top_frac"] * len(t))), 1), "abs_change").to_parquet(s.qc / "top_area_change_cells.parquet")
    changed.to_parquet(s.qc / "changed_pixels.parquet")


def _transcripts_by_group(t):
    """Share of the assigned transcripts outside the mask of their cell, for cells that moved, were relaxed, or neither."""
    groups = dict(shifted=t.cell_shifted, relaxed_not_shifted=t.boundary_relaxed & ~t.cell_shifted,
                  untouched=~t.boundary_relaxed & ~t.cell_shifted)
    return {k: dict(cells=int(m.sum()),
                    outside_stage2=float(t.n_tx_outside_stage2_mask[m].sum() / max(t.n_transcripts[m].sum(), 1)),
                    outside_final=float(t.n_tx_outside_final_mask[m].sum() / max(t.n_transcripts[m].sum(), 1)))
            for k, m in groups.items()}


# ------------------------------------------------------------------------------------------------------------------- figures
def _figures(s, t, changed, moved, polygons):
    f = s.figures / "rois.json"
    rois = read_json(f) if f.exists() else select_rois(t, changed, s.shape, s.px_um, s.p)
    write_json(f, rois)
    if rois:
        draw_rois(rois, s.image, s.pair.moving.channel, s.work, t, changed, s.px_um, s.figures / "roi_panels.png")
    draw_overview(rois, s.image, t, s.px_um, s.figures / "overview.png")
    if moved:
        draw_all_images(s.image, s.pair.moving.channel, moved, s.work, t, polygons["cell_final_polygons"], s.px_um, s.p["seed"],
                        s.figures / "all_images.png")
    return rois
