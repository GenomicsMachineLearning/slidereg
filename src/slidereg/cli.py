"""slidereg command line.

One workflow, for H&E and CODEX targets:

    register-nuclei   affine -> coarse B-spline -> fine B-spline (fitted to nuclei, checked on held-out nuclei)
    export-final      cell refinement, masks, transcripts, (CODEX) protein, QC, one SpatialData .zarr.tar.gz per slide

    export-explorer   an export-final archive as a Xenium Explorer folder (H&E on the same grid, no alignment file)

Tools: segment-tissues (tissue pieces of a morphology TIFF as GeoJSON, for --geojson) | edit-tissues (cut or merge
those pieces) | map-tissues (their sample ids, for --mapping) | qc-images (cell-level QC pictures) | unpack (extract a .zarr.tar.gz) | presets
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path


def _chan(v):
    """Channel arg: an integer index, else a name/RGB spec."""
    if v is None:
        return None
    return int(v) if v.lstrip("-").isdigit() else v


def _add_image_args(p, which, required=True):
    p.add_argument(f"--{which}", required=required, help=f"{which} image: Xenium output dir, "
                   ".qptiff, or any TIFF/OME-TIFF/SVS")
    p.add_argument(f"--{which}-kind", choices=["xenium", "qptiff", "tiff"],
                   help="override the kind inferred from the path")
    p.add_argument(f"--{which}-channel", help="channel name/index, or hematoxylin|gray_inv|gray "
                   "for RGB (default: the preset's)")
    p.add_argument(f"--{which}-px-um", type=float, help="pixel size (um/px) when the file has "
                   "none (most H&E TIFFs)")


def _add_mapping_args(p, geojson):
    p.add_argument("--mapping", help=f"CSV with the columns piece and sample_id: names the polygons of {geojson} by sample "
                   "(docs/mapping.md)")
    p.add_argument("--allow-unverified", action="store_true", help="accept a --mapping with rows marked 'check' that nobody "
                   "has verified")


def _workers_parent():
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("--workers", type=int, default=None, metavar="N",
                   help="threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all "
                        "visible cores). Sets elastix's thread count and the thread pools.")
    return p


def build_parser():
    W = [_workers_parent()]
    ap = argparse.ArgumentParser(prog="slidereg", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-v", "--verbose", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)

    rn = sub.add_parser("register-nuclei", help="registration of a target (H&E or CODEX) to Xenium: affine (with "
                        "orientation search) -> B-spline -> fine B-spline, both fitted to nuclei and checked on held-out "
                        "nuclei; OUT/stage2 is the input of export-final (docs/registration.md)", parents=W)
    _add_image_args(rn, "fixed")
    _add_image_args(rn, "moving")
    rn.add_argument("--out", required=True, help="output dir (usable as --transform by every command)")
    rn.add_argument("--geojson", help="sample polygons: affine per sample, then stitched (optional)")
    _add_mapping_args(rn, "--geojson")
    rn.add_argument("--no-crop", action="store_true", help="ignore --geojson: the whole slide is one sample")
    rn.add_argument("--modality", choices=["he", "codex"], help="default: H&E for a colour target, CODEX (DAPI vs DAPI) "
                    "for a fluorescence target")
    rn.add_argument("--affine-dir", help="reuse the output dir of an earlier affine stage")
    rn.add_argument("--cache-dir")
    rn.add_argument("--anchor-um", type=float, default=20.0, help="one cell-centred patch per square of this size")
    rn.add_argument("--patch-um", type=float, default=40.0)
    rn.add_argument("--ncc-floor", type=float, default=0.5, help="reliability: NCC after the measured shift")
    rn.add_argument("--holdout-frac", type=float, default=0.1, help="fraction of 120 um blocks never used for fitting")
    rn.add_argument("--k-folds", type=int, default=4)
    rn.add_argument("--refit-all", action="store_true", help="deliver a fit that also uses the permanent holdout")
    rn.add_argument("--qc-max-nuclei", type=int, default=100000)
    rn.add_argument("--no-matcher-diagnostic", action="store_true")
    rn.add_argument("--no-stage2", action="store_true", help="skip the frozen 20 um B-spline refinement fitted to the "
                    "per-nucleus residual vectors (default: run it; OUT/stage2/transform is the transform for export-final)")

    ef = sub.add_parser("export-final", help="final registered export of one slide: stage-2 and final (per-cell shift + "
                        "topology-constrained relaxation) label masks, mask-derived polygons, transcripts, cell table, "
                        "CODEX protein, QC, ROI figures, as one SpatialData zarr", parents=W)
    ef.add_argument("--xenium", required=True, help="Xenium output dir")
    ef.add_argument("--target", required=True, help="the target image (H&E or CODEX qptiff), stored unchanged")
    ef.add_argument("--target-kind", choices=["xenium", "qptiff", "tiff"])
    ef.add_argument("--target-px-um", type=float, help="target pixel size when the file has none (H&E)")
    ef.add_argument("--stage2", required=True, help="dir of the stored tissue transform (base -> stage 1 -> stage 2)")
    ef.add_argument("--anchor", help="cell_anchor output made on that transform (default: run it into OUT/cell_anchor)")
    ef.add_argument("--canonical", help="existing canonical Xenium masks dir (default: built into OUT/work/canonical)")
    ef.add_argument("--out", required=True)
    ef.add_argument("--slide", default="slide", help="name of the zarr: OUT/<slide>.zarr")
    ef.add_argument("--r-gap-um", type=float, default=1.0)
    ef.add_argument("--r-allow-um", type=float, default=1.0)
    ef.add_argument("--null-ratio-min", type=float, default=2.0)
    ef.add_argument("--area-flag", type=float, default=0.2, help="flag |final / stage-2 area - 1| above this")
    ef.add_argument("--contrast-fail-quantile", type=float, default=0.05,
                    help="cells whose final nucleus-outline contrast is in this lowest fraction of all cells fail QC")
    ef.add_argument("--samples-geojson", help="sample polygons: one <slide>__<sample>.zarr.tar.gz per polygon")
    _add_mapping_args(ef, "--samples-geojson")
    ef.add_argument("--in-px-um", type=float, default=0.2125, help="um per unit of the polygon coordinates (Xenium px)")
    ef.add_argument("--margin-um", type=float, default=100.0, help="margin around each sample polygon (target um)")
    ef.add_argument("--no-archive", action="store_true", help="keep the whole-slide zarr as a directory")

    xe = sub.add_parser("export-explorer", help="Xenium Explorer folder from an export-final archive: Xenium DAPI (+ CODEX "
                        "channels) as the morphology image, the H&E on the same grid (no alignment file), cell polygons, "
                        "counts, transcripts and cell groupings (docs/explorer.md)", parents=W)
    xe.add_argument("source", help="<slide>.zarr.tar.gz or a sample archive from export-final (or an unpacked .zarr)")
    xe.add_argument("--out", required=True, help="Explorer folder to write (open OUT/experiment.xenium)")
    xe.add_argument("--cells", choices=["final", "stage2"], default="final",
                    help="cell polygons and transcript positions after cell refinement (final) or as registered (stage2)")
    xe.add_argument("--annotation", help="CSV with a cell_id column; every other column becomes a cell grouping")
    xe.add_argument("--groupings", nargs="*", default=["sample_id", "qc_contrast_status"],
                    help="cell-table columns shown as groupings when they have more than one value")
    xe.add_argument("--run-name", help="name shown in the Explorer (default: slide__sample)")
    xe.add_argument("--no-transcripts", action="store_true", help="skip transcripts.zarr.zip (faster, smaller)")

    ts = sub.add_parser("segment-tissues", help="outline and number the tissue pieces of one Xenium morphology TIFF as "
                        "GeoJSON polygons, for review in Xenium Explorer (docs/tissues.md)", parents=W)
    ts.add_argument("tiff", help="morphology TIFF or OME-TIFF (2D or z-stack); only this file is read")
    ts.add_argument("--out", default="tissues.geojson")
    ts.add_argument("--margin-um", type=float, default=20.0)
    ts.add_argument("--min-area-um2", type=float, default=250000.0, help="smaller fragments join the piece "
                    "within 20 um of them, or are ignored")
    ts.add_argument("--max-hole-um2", type=float, default=250000.0, help="fill internal gaps up to this size")
    ts.add_argument("--threshold", type=float, help="tissue threshold in image counts (default: from the background)")
    ts.add_argument("--figure", help="also write a PNG of the slide with the numbered outlines")

    et = sub.add_parser("edit-tissues", help="correct a tissues.geojson: cut a polygon that holds N tissues, merge "
                        "polygons (docs/tissues.md)", parents=W)
    et.add_argument("geojson")
    et.add_argument("--tiff", help="the morphology TIFF (needed for --split)")
    et.add_argument("--split", nargs="+", default=[], metavar="ID=N", help="piece and number of tissues in it: 003=2")
    et.add_argument("--merge", nargs="+", default=[], metavar="ID,ID", help="pieces to merge, one group each: 010,011")
    et.add_argument("--out", help="default: <input>_edited.geojson")
    et.add_argument("--min-area-um2", type=float, default=250000.0, help="smallest part a cut may leave")
    et.add_argument("--figure", help="also write a PNG of the slide with the numbered outlines (needs --tiff)")
    et.add_argument("--keep-ids", action="store_true", help="do not number all pieces again (parts: 003-1, 003-2)")

    mt = sub.add_parser("map-tissues", help="sample ids for the tissue pieces: AI readers compare the numbered pieces with a "
                        "hand drawing and write mapping.csv and a review figure for a person to correct; without --drawing "
                        "an empty mapping.csv to fill in (docs/mapping.md)", parents=W)
    mt.add_argument("geojson", help="the corrected tissues.geojson")
    mt.add_argument("--tiff", required=True, help="the morphology TIFF")
    mt.add_argument("--drawing", help="photo or scan of the hand drawing (png, jpg, tiff)")
    mt.add_argument("--out", required=True, help="folder for mapping.csv, mapping_review.png and the input of the readers")
    mt.add_argument("--sample-ids", help="text file with the sample ids expected on the slide, one per line")
    mt.add_argument("--readers", type=int, default=3, help="independent AI readings (Claude Code CLI; the images are sent "
                    "to that service)")
    mt.add_argument("--model", help="model of the readers (default: that of the Claude Code CLI)")
    mt.add_argument("--no-run", action="store_true", help="start no reader: write the images and PROMPT.md, and use the "
                    "answers saved in OUT/readings/*.json")

    qi = sub.add_parser("qc-images", help="cell-level QC pictures: nuclei overlay per case, and "
                        "Xenium cell outlines on H&E and DAPI", parents=W)
    _add_image_args(qi, "fixed")
    _add_image_args(qi, "moving")
    qi.add_argument("--transform", required=True)
    qi.add_argument("--geojson", required=True, help="sample polygons (one overlay per polygon)")
    _add_mapping_args(qi, "--geojson")
    qi.add_argument("--out-dir", required=True)
    qi.add_argument("--size-um", type=float, default=120.0)
    qi.add_argument("--n-outline-panels", type=int, default=6)
    qi.add_argument("--n-qc", type=int, default=1000,
                    help="windows for the per-case medians used in titles/ranking (default 1000)")
    qi.add_argument("--cases", nargs="*", help="cases for the outline panels (default: random)")
    qi.add_argument("--in-px-um", type=float, default=0.2125)
    qi.add_argument("--seed", type=int, default=0)

    up = sub.add_parser("unpack", help="extract a .zarr.tar.gz into $TMPDIR (or reuse it) and "
                        "print the path", parents=W)
    up.add_argument("archive")
    up.add_argument("--tmpdir")
    up.add_argument("--clear", action="store_true", help="remove all extracted copies instead")

    pr = sub.add_parser("presets", help="list presets, or show one")
    pr.add_argument("name", nargs="?")
    return ap


def _cmd_register_nuclei(a):
    from .nucleusreg import register_nuclei

    _, tab, rep = register_nuclei(
        a.fixed, a.moving, a.out, a.geojson, a.no_crop, a.fixed_kind, a.moving_kind, _chan(a.fixed_channel),
        _chan(a.moving_channel), a.fixed_px_um, a.moving_px_um, a.cache_dir, a.workers, a.affine_dir, a.refit_all,
        a.qc_max_nuclei, not a.no_matcher_diagnostic, True, stage2=not a.no_stage2, modality=a.modality,
        mapping=a.mapping, allow_unverified=a.allow_unverified, anchor_um=a.anchor_um, patch_um=a.patch_um,
        ncc_floor=a.ncc_floor, holdout_frac=a.holdout_frac, k_folds=a.k_folds)
    if rep.get("modality") == "codex":
        print(json.dumps({k: {kk: v.get(kk) for kk in ("spacing_um", "all", "verdict")} for k, v in rep["stages"].items()},
                         indent=1, default=float))
    else:
        print(json.dumps(dict(chosen=rep["chosen"], qc=rep["qc"], timings=rep["timings"]), indent=1))


def _cmd_export_final(a):
    from .finalexport import export_final

    qc = export_final(a.xenium, a.target, a.stage2, a.out, a.anchor, a.slide, a.target_kind, a.target_px_um, a.canonical,
                      a.workers, samples_geojson=a.samples_geojson, archive=not a.no_archive, r_gap_um=a.r_gap_um,
                      r_allow_um=a.r_allow_um, null_ratio_min=a.null_ratio_min, area_flag=a.area_flag,
                      contrast_fail_quantile=a.contrast_fail_quantile, in_px_um=a.in_px_um, margin_um=a.margin_um,
                      mapping=a.mapping, allow_unverified=a.allow_unverified)
    print(json.dumps({k: qc[k] for k in ("decision", "accepted", "applied", "pixels", "flags")}, indent=1, default=float))


def _cmd_export_explorer(a):
    from .explorer import export_explorer

    summary = export_explorer(a.source, a.out, cells=a.cells, annotation=a.annotation, groupings=a.groupings,
                              run_name=a.run_name, transcripts=not a.no_transcripts, workers=a.workers)
    print(json.dumps(summary, indent=1))


def _cmd_segment_tissues(a):
    from .tissues import segment_tissues

    fc = segment_tissues(a.tiff, a.out, a.margin_um, a.min_area_um2, a.max_hole_um2, a.threshold, a.workers)
    if a.figure:
        from .mapping import tissue_figure

        tissue_figure(a.out, a.tiff, a.figure, a.workers)
    pieces = {f["properties"]["name"]: f["properties"]["review"] for f in fc["features"]}
    print(json.dumps(dict(out=a.out, pieces=len(pieces), review=[n for n, r in pieces.items() if r]), indent=1))


def _cmd_edit_tissues(a):
    from .tissues import edit_tissues

    if bad := [s for s in a.split if not s.partition("=")[2].isdigit()]:
        sys.exit(f"--split takes ID=N, got {' '.join(bad)}")
    if a.figure and not a.tiff:
        sys.exit("--figure needs --tiff")
    out = a.out or str(Path(a.geojson).with_name(Path(a.geojson).stem + "_edited.geojson"))
    fc = edit_tissues(a.geojson, a.tiff, dict(s.split("=") for s in a.split), [g.split(",") for g in a.merge], out,
                      a.min_area_um2, not a.keep_ids, a.workers)
    if a.figure:
        from .mapping import tissue_figure

        tissue_figure(out, a.tiff, a.figure, a.workers)
    pieces = {f["properties"]["name"]: f["properties"].get("review") for f in fc["features"]}
    print(json.dumps(dict(out=out, pieces=len(pieces), review=[n for n, r in pieces.items() if r]), indent=1))


def _cmd_map_tissues(a):
    from .mapping import map_tissues

    print(json.dumps(map_tissues(a.geojson, a.tiff, a.out, a.drawing, a.sample_ids, a.readers, not a.no_run, a.model,
                                 a.workers), indent=1))


def _cmd_qc_images(a):
    from . import load_result
    from .figure import make_case_overlay_grid, make_cell_outline_panels
    from .presets import get_preset

    res = load_result(a.transform)
    pre = get_preset(res.preset.split("+")[0])
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    out = Path(a.out_dir)
    if a.mapping:
        from .mapping import apply_mapping

        out.mkdir(parents=True, exist_ok=True)
        apply_mapping(a.geojson, a.mapping, out / "samples.geojson", a.allow_unverified)
        a.geojson = out / "samples.geojson"
    # per-case medians from a fine QC (a single window can be unrepresentative, e.g. at a tissue
    # edge), used to title the panels and to choose the cases for the outline pictures
    from .qc import qc_by_case, run_fine_qc

    df = run_fine_qc(res, a.fixed, a.moving, fc, mc, a.fixed_kind, a.moving_kind, a.fixed_px_um,
                     a.moving_px_um, n=a.n_qc, workers=a.workers)
    by = qc_by_case(df, a.geojson, a.in_px_um)
    by.to_csv(out / "qc_by_case.csv", index=False)
    med = dict(zip(by.case, by.median_um))
    wins = make_case_overlay_grid(res, a.fixed, a.moving, a.geojson, out / "qc_nuclei_by_case.png",
                                  fc, mc, a.fixed_kind, a.moving_kind, a.fixed_px_um,
                                  a.moving_px_um, a.in_px_um, a.size_um, seed=a.seed,
                                  case_medians=med)
    ranked = [n for n in by.case if n in med and n != "unassigned" and
              by.set_index("case").n[n] >= 20]              # worst first, enough windows
    k = a.n_outline_panels // 2
    cases = a.cases or (ranked[:k] + ranked[-(a.n_outline_panels - k):])
    make_cell_outline_panels(res, a.fixed, a.moving, a.geojson, out / "qc_cell_outlines_on_HE.png",
                             cases=cases, fixed_channel=fc, fixed_kind=a.fixed_kind,
                             moving_kind=a.moving_kind, moving_pixel_size_um=a.moving_px_um,
                             in_px_um=a.in_px_um, size_um=a.size_um, seed=a.seed, moving_channel=mc)
    print("per-case median (um):", {n: round(m, 2) for n, m in med.items()})
    print("outline panels:", cases)
    print("window centres (case, shift um, x_um, y_um):",
          [(n, round(s, 1), round(x), round(y)) for n, s, x, y in wins])


def _cmd_unpack(a):
    from . import clear_zarr_cache, open_zarr_targz

    if a.clear:
        clear_zarr_cache(a.tmpdir)
        return
    print(open_zarr_targz(a.archive, a.tmpdir, workers=a.workers).path)


def _cmd_presets(a):
    from .presets import get_preset, list_presets

    if a.name:
        p = get_preset(a.name)
        print(f"{p.name}\n  {p.description}")
        print(f"  target_um={p.target_um}  orientation={p.orientation}  "
              f"fixed_channel={p.fixed_channel}  moving_channel={p.moving_channel}")
        for i, s in enumerate(p.stages):
            print(f"  stage {i}: {s.to_dict()}")
        if p.notes:
            print(f"  notes: {p.notes}")
        return
    for n, p in list_presets().items():
        print(f"{n:16}{p.description}")


def main(argv=None):
    a = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO, format="%(asctime)s %(message)s")
    if hasattr(a, "workers"):
        from .parallel import set_workers

        n = set_workers(a.workers)          # also sets elastix's thread count
        logging.info("using %d threads (%s)", n, "--workers" if a.workers else "scheduler allocation or all visible cores")
    {"register-nuclei": _cmd_register_nuclei, "export-final": _cmd_export_final,
     "export-explorer": _cmd_export_explorer, "qc-images": _cmd_qc_images, "segment-tissues": _cmd_segment_tissues,
     "edit-tissues": _cmd_edit_tissues, "map-tissues": _cmd_map_tissues,
     "unpack": _cmd_unpack, "presets": _cmd_presets}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
