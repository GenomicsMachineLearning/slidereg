"""slidereg command line.

Workflow (H&E and CODEX): register-nuclei (affine -> B-spline -> fine B-spline) -> export-final (cell refinement,
masks, transcripts, protein, QC, archives)
Tools: apply {points,polygons,image,labels,tiff,geojson} | overlay | qc | qc-images | refine | stage2-figure | export |
unpack | presets
Deprecated (still run, with a warning): refine-local | register-samples | autotune | export-samples | find-tissue |
split-tissue | match-nuclei | cases | figure
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

# deprecated command -> what to use instead (docs/deprecated/)
DEPRECATED = {
    "refine-local": "register-nuclei (stage 1 + stage 2)",
    "register-samples": "register-nuclei --geojson",
    "autotune": "register-nuclei",
    "export-samples": "export-final --samples-geojson",
    "find-tissue": "hand-drawn sample polygons (export-final --samples-geojson)",
    "split-tissue": "hand-drawn sample polygons (export-final --samples-geojson)",
    "match-nuclei": "export-final (per-cell shifts with the null control)",
    "cases": "the sample_id column of the export-final cell table",
    "figure": "the export-final ROI figures",
}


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

    r = sub.add_parser("register", help="estimate a transform fixed -> moving", parents=W)
    _add_image_args(r, "fixed")
    _add_image_args(r, "moving")
    r.add_argument("--out", required=True, help="output dir (transform bundle in OUT/transform)")
    r.add_argument("--preset", default="xenium_codex", help="see `slidereg presets`")
    r.add_argument("--config", help="YAML file: {preset:, stages: [{kind:, ...}], orientation:}")
    r.add_argument("--set", dest="overrides", action="append", default=[], metavar="STAGE.KEY=VAL",
                   help="override a stage parameter, e.g. bspline.grid_um=60 (repeatable)")
    r.add_argument("--orientation", help="'auto', 'none' or 'transpose,k' (default: the preset's)")
    r.add_argument("--target-um", type=float, help="registration pixel size (default: preset's)")
    r.add_argument("--prealign", dest="prealign", action="store_true", default=None,
                   help="force the silhouette pre-alignment (orientation + translation) on")
    r.add_argument("--no-prealign", dest="prealign", action="store_false",
                   help="skip it (default: the preset's; on for the H&E presets)")
    r.add_argument("--local-refine", dest="local_refine", action="store_true", default=None,
                   help="force the local image-feedback correction on")
    r.add_argument("--no-local-refine", dest="local_refine", action="store_false",
                   help="skip it (default: the preset's; on for he_dapi)")
    r.add_argument("--cache-dir", help="where to build the reduced pyramid of a huge single-level "
                   "H&E image (default: OUT/cache)")
    r.add_argument("--no-qc", action="store_true", help="skip the coarse QC at the end")
    r.add_argument("--refine", dest="refine", action="store_true", default=None,
                   help="force the full-resolution global shift refinement on")
    r.add_argument("--no-refine", dest="refine", action="store_false",
                   help="skip the refinement (default: the preset's)")

    a = sub.add_parser("apply", help="use a transform")
    asub = a.add_subparsers(dest="what", required=True)
    pt = asub.add_parser("points", help="CSV with x_um,y_um columns (fixed frame)", parents=W)
    pt.add_argument("--input", required=True)
    pt.add_argument("--output", required=True)
    pt.add_argument("--to", choices=["um", "px"], default="px")
    pg = asub.add_parser("polygons", help="polygons fixed -> moving (GeoParquet/GeoJSON/Xenium)",
                         parents=W)
    pg.add_argument("--input", required=True,
                    help="Xenium output dir (cell boundaries) or a geopandas-readable file")
    pg.add_argument("--output", required=True, help=".parquet (GeoParquet) or .geojson/.gpkg")
    pg.add_argument("--to", choices=["um", "px"], default="px")
    pg.add_argument("--cell-shifts", help="parquet from `match-nuclei --cell-shifts-out` (cell_id, dx_um, dy_um): "
                    "move each cell by its own shift (experimental, see docs/nucleus-matching.md)")
    for name, hlp in (("image", "resample a moving image into the fixed frame"),
                      ("labels", "same, nearest-neighbour (label masks)")):
        im = asub.add_parser(name, help=hlp, parents=W)
        _add_image_args(im, "moving")
        im.add_argument("--output", required=True, help="output zarr")
        im.add_argument("--out-px-um", type=float, help="output pixel size (default: input's)")
        im.add_argument("--channels", nargs="*", help="subset of channels")
        im.add_argument("--level", type=int, default=0, help="input pyramid level (default 0)")
        im.add_argument("--no-tar", action="store_true",
                        help="write a plain .zarr folder instead of a .zarr.tar.gz")
        im.add_argument("--tmpdir", help="where the zarr is built and packed (default $TMPDIR)")
    tf = asub.add_parser("tiff", help="write the moving image in the fixed frame as an OME-TIFF "
                         "(e.g. H&E in Xenium coordinates)", parents=W)
    _add_image_args(tf, "moving")
    tf.add_argument("--output", required=True, help="output .ome.tif")
    tf.add_argument("--out-px-um", type=float, help="output pixel size (default: the fixed "
                    "image's, 0.2125 for Xenium)")
    tf.add_argument("--channels", nargs="*", help="subset of channels")
    tf.add_argument("--level", type=int, default=0, help="input pyramid level (default 0)")
    tf.add_argument("--lossless", action="store_true", help="lossless (zlib) instead of JPEG for RGB")
    tf.add_argument("--quality", type=int, default=90, help="JPEG quality for RGB (default 90)")
    tf.add_argument("--no-pyramid", action="store_true", help="single resolution only")
    tf.add_argument("--tile", type=int, default=512)
    tf.add_argument("--tmpdir", help="temporary files (default $TMPDIR)")
    gj = asub.add_parser("geojson", help="move GeoJSON annotations fixed -> moving (e.g. sample "
                         "polygons from Xenium to H&E)", parents=W)
    gj.add_argument("--input", required=True)
    gj.add_argument("--output", required=True)
    gj.add_argument("--xenium", help="Xenium output dir: report the fraction of cells inside the "
                    "polygons (catches a wrong unit)")
    gj.add_argument("--in-unit", choices=["px", "um"], default="px",
                    help="input coordinates: pixels of the fixed image (default) or um")
    gj.add_argument("--in-px-um", type=float, default=0.2125,
                    help="um per input pixel when --in-unit px (Xenium: 0.2125)")
    gj.add_argument("--to", choices=["um", "px"], default="px")
    gj.add_argument("--px-um", type=float, help="output pixel size when --to px (default: scale0)")
    gj.add_argument("--max-edge-um", type=float, default=50.0,
                    help="subdivide edges longer than this before transforming (0 = off)")
    for p in (pt, pg, asub.choices["image"], asub.choices["labels"], tf, gj):
        p.add_argument("--transform", required=True, help="the --out dir of `register`")

    e = sub.add_parser("export", help="write ITK .h5 and/or NIfTI displacement files")
    e.add_argument("--transform", required=True)
    e.add_argument("--out", required=True)
    e.add_argument("--format", nargs="+", choices=["h5", "nifti"], default=["h5", "nifti"])
    e.add_argument("--frame", choices=["original", "oriented"], default="original")

    q = sub.add_parser("qc", help="cell-level QC in random full-resolution windows", parents=W)
    _add_image_args(q, "fixed")
    _add_image_args(q, "moving")
    q.add_argument("--transform", required=True)
    q.add_argument("--n", type=int, default=800)
    q.add_argument("--win-um", type=float, default=60.0)
    q.add_argument("--out", help="CSV for the per-window table (default TRANSFORM/fine_qc.csv)")
    q.add_argument("--nuclear-contrast", type=int, metavar="N", default=0,
                   help="also run the independent nucleus-outline contrast check on N nuclei "
                        "(--fixed must be a Xenium output dir with nucleus_boundaries.parquet)")
    q.add_argument("--mask", nargs="?", const="auto", help="a quality mask (.npz) to report inside / outside of; "
                   "without a value, TRANSFORM/masks/quality_mask.npz if it exists (see docs/masking.md)")
    q.add_argument("--cases", help="GeoJSON of sample polygons: also write a per-case summary "
                   "(qc_by_case.csv next to the table)")
    q.add_argument("--cases-px-um", type=float, default=0.2125,
                   help="um per unit of the --cases coordinates (Xenium pixels: 0.2125)")

    ov = sub.add_parser("overlay", help="write a green/magenta crop to see whether nuclei coincide")
    _add_image_args(ov, "fixed")
    _add_image_args(ov, "moving")
    ov.add_argument("--transform", required=True)
    ov.add_argument("--out", required=True, help="PNG file")
    ov.add_argument("--x-um", type=float, help="centre x in the fixed image (default: random tissue)")
    ov.add_argument("--y-um", type=float, help="centre y in the fixed image")
    ov.add_argument("--size-um", type=float, default=100.0)
    ov.add_argument("--seed", type=int, default=0, help="which random tissue position")

    rf = sub.add_parser("refine", help="remove the global sub-pixel offset of a saved transform",
                        parents=W)
    _add_image_args(rf, "fixed")
    _add_image_args(rf, "moving")
    rf.add_argument("--transform", required=True)
    rf.add_argument("--out", required=True, help="output dir (may equal --transform to overwrite)")
    rf.add_argument("--n", type=int, default=300)

    rl = sub.add_parser("refine-local", help="[DEPRECATED] correct the remaining LOCAL misalignment of a saved "
                        "transform, measured on nuclei at full resolution", parents=W)
    _add_image_args(rl, "fixed")
    _add_image_args(rl, "moving")
    rl.add_argument("--transform", required=True)
    rl.add_argument("--out", required=True, help="output dir (may equal --transform to overwrite)")
    rl.add_argument("--iterations", type=int, default=2)
    rl.add_argument("--win-um", type=float, default=60.0)
    rl.add_argument("--spacing-um", type=float, default=80.0)
    rl.add_argument("--sigmas-um", type=float, nargs="+", default=[40.0, 60.0, 80.0, 120.0, 200.0, 300.0],
                    help="candidate smoothing scales; the best is chosen by cross-validation")
    rl.add_argument("--finer", action="store_true", help="a finer correction: stages of 60 um windows on an 80 um grid, "
                    "then 40 um on 40 um, then 30 um on 30 um, each with its own cross-validation "
                    "(see docs/finer-local-correction.md); the transform nodes are refined to 15 um")
    rl.add_argument("--cell-mask", help="a cell mask (.npy, OUT/registration/masks/cell_mask_cell.npy of a "
                    "register-samples --cell-mask run): measure on the cell-structure images")
    rl.add_argument("--cell-mask-dapi-only", action="store_true", help="mask the DAPI only, not the hematoxylin")

    rs = sub.add_parser("register-samples", help="[DEPRECATED] register each sample polygon separately "
                        "(global affine -> crop -> affine + B-spline per sample, in parallel) and "
                        "stitch", parents=W)
    _add_image_args(rs, "fixed")
    _add_image_args(rs, "moving")
    rs.add_argument("--geojson", required=True, help="sample polygons (e.g. SampleCoordinates.geojson)")
    rs.add_argument("--out", required=True, help="output dir (usable as --transform by every command)")
    rs.add_argument("--preset", default="he_dapi")
    rs.add_argument("--in-px-um", type=float, default=0.2125,
                    help="um per unit of the polygon coordinates (Xenium pixels: 0.2125)")
    rs.add_argument("--global-target-um", type=float, default=1.7,
                    help="pixel size of the whole-slide affine step")
    rs.add_argument("--target-um", type=float, help="pixel size of the per-sample step (default: preset's)")
    rs.add_argument("--margin-um", type=float, default=300.0, help="crop margin around each polygon")
    rs.add_argument("--feather-um", type=float, default=150.0,
                    help="width over which a sample's field is blended into the global one outside its polygon")
    rs.add_argument("--parallel", type=int, help="samples registered at once (default: workers // 3)")
    rs.add_argument("--only", nargs="*", help="only these sample names (testing)")
    rs.add_argument("--local-refine", dest="local_refine", action="store_true", default=None)
    rs.add_argument("--no-local-refine", dest="local_refine", action="store_false")
    rs.add_argument("--cache-dir")
    rs.add_argument("--mask", action="store_true", help="register only where BOTH images are in focus and on "
                    "tissue (quality mask, see docs/masking.md); the mask is saved in OUT/masks/")
    rs.add_argument("--mask-path", help="use a saved quality mask (OUT/masks/quality_mask.npz of another run)")
    rs.add_argument("--he-detector", choices=["tenengrad", "laplacian", "histoblur"], default="tenengrad",
                    help="H&E blur detector for --mask (histoblur needs torch and --histoblur-model)")
    rs.add_argument("--histoblur-model", help="HistoBlur checkpoint (HE_10X.pth) for --he-detector histoblur")
    rs.add_argument("--blur-frac", type=float, help="a tile is blurry below this fraction of the median "
                    "sharpness of the tissue tiles (default 0.7)")
    rs.add_argument("--finer-local", action="store_true", help="use the finer local correction (stages 60/80, 40/40, "
                    "30/30 um; docs/finer-local-correction.md); measured on the cell-structure images with --cell-mask")
    rs.add_argument("--cell-mask", action="store_true", help="register cell-structure images: the DAPI and the "
                    "hematoxylin multiplied by a mask made of the dilated Xenium cell polygons (see docs/cell-mask.md)")
    rs.add_argument("--cell-mask-boundaries", choices=["cell", "nucleus"], default="cell")
    rs.add_argument("--cell-mask-dilate-um", type=float, default=2.0)
    rs.add_argument("--cell-mask-soft-um", type=float, default=1.0, help="soft edge of the mask (um)")
    rs.add_argument("--cell-mask-dapi-only", action="store_true", help="mask the DAPI only, not the hematoxylin")
    rs.add_argument("--min-good-frac", type=float, default=0.2,
                    help="a sample with less of its area inside the mask keeps the whole-slide transform")

    rn = sub.add_parser("register-nuclei", help="registration of a target (H&E or CODEX) to Xenium: affine (with "
                        "orientation search) -> B-spline -> fine B-spline, both fitted to nuclei and checked on held-out "
                        "nuclei; OUT/stage2 is the input of export-final (docs/registration.md)", parents=W)
    _add_image_args(rn, "fixed")
    _add_image_args(rn, "moving")
    rn.add_argument("--out", required=True, help="output dir (usable as --transform by every command)")
    rn.add_argument("--geojson", help="sample polygons: affine per sample, then stitched (optional)")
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
    rn.add_argument("--stage2", action="store_true", help=argparse.SUPPRESS)          # the default now; kept for old scripts

    cr = sub.add_parser("codex-residual", help="low level: the two nucleus B-splines of the CODEX path (100 um, then "
                        "30 um, fitted to per-nucleus vectors, held-out QC) on top of an existing DAPI-vs-DAPI transform; "
                        "register-nuclei runs this for CODEX (docs/registration.md)",
                        parents=W)
    cr.add_argument("--xenium", required=True, help="Xenium output dir")
    cr.add_argument("--codex", required=True, help="CODEX image (.qptiff)")
    cr.add_argument("--codex-kind", choices=["xenium", "qptiff", "tiff"])
    cr.add_argument("--codex-px-um", type=float)
    cr.add_argument("--base", required=True, help="output dir of an existing transform (e.g. `slidereg register`)")
    cr.add_argument("--out", required=True)

    sf = sub.add_parser("stage2-figure", help="ROI figure of a `register-nuclei` output (stage 2): bad tiles rescued, good "
                        "tiles left alone")
    sf.add_argument("--dir", required=True, help="the register-nuclei output dir (with stage2/)")
    sf.add_argument("--fixed", required=True, help="Xenium output dir")
    sf.add_argument("--moving", required=True)
    sf.add_argument("--moving-kind", choices=["xenium", "qptiff", "tiff"])
    sf.add_argument("--moving-px-um", type=float)
    sf.add_argument("--out", required=True, help="output PNG")
    sf.add_argument("--n-bad", type=int, default=4)
    sf.add_argument("--n-good", type=int, default=2)
    sf.add_argument("--size-um", type=float, default=60.0)

    at = sub.add_parser("autotune", help="[DEPRECATED] choose registration settings from the data (scored on "
                        "nuclei), then correct the local misalignment", parents=W)
    _add_image_args(at, "fixed")
    _add_image_args(at, "moving")
    at.add_argument("--out", required=True, help="output dir: best/ (transform), trials, summary")
    at.add_argument("--preset", default="he_dapi")
    at.add_argument("--targets-um", type=float, nargs="+", default=[1.7, 0.85],
                    help="candidate registration pixel sizes")
    at.add_argument("--grids-um", type=float, nargs="+", default=[250.0, 125.0],
                    help="candidate final B-spline grid spacings")
    at.add_argument("--n-windows", type=int, default=500)
    at.add_argument("--no-local", action="store_true", help="skip the local correction")
    at.add_argument("--cache-dir")

    es = sub.add_parser("export-samples", help="[DEPRECATED] one SpatialData .zarr.tar.gz per sample, in H&E pixel "
                        "coordinates: H&E, Xenium morphology moved onto it, cell shapes, expression table",
                        parents=W)
    es.add_argument("--transform", required=True, help="output dir of register / register-samples")
    _add_image_args(es, "fixed")
    _add_image_args(es, "moving")
    es.add_argument("--geojson", required=True, help="hand-drawn sample polygons; the feature name is the sample id")
    es.add_argument("--out-dir", required=True)
    es.add_argument("--slide", default="slide", help="prefix of the file names: <slide>__<sample id>.zarr.tar.gz")
    es.add_argument("--in-px-um", type=float, default=0.2125, help="um per unit of the polygon coordinates")
    es.add_argument("--margin-um", type=float, default=100.0, help="exported region around each polygon (um)")
    es.add_argument("--morphology-px-um", type=float,
                    help="pixel size of the moved Xenium image on the H&E grid (default: the H&E pixel size)")
    es.add_argument("--parallel", type=int, help="samples written at once (default: workers // 4)")
    es.add_argument("--only", nargs="*", help="only these sample ids")
    es.add_argument("--overwrite", action="store_true")
    es.add_argument("--tmpdir", help="where the zarr is built before it is packed (default $TMPDIR)")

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
    ef.add_argument("--in-px-um", type=float, default=0.2125, help="um per unit of the polygon coordinates (Xenium px)")
    ef.add_argument("--margin-um", type=float, default=100.0, help="margin around each sample polygon (target um)")
    ef.add_argument("--no-archive", action="store_true", help="keep the whole-slide zarr as a directory")

    ft = sub.add_parser("find-tissue", help="[DEPRECATED] find the tissue samples on a slide automatically (one "
                        "polygon each) from the DAPI image; writes a GeoJSON for register-samples")
    ft.add_argument("--image", required=True, help="Xenium output dir (or an image file with a DAPI channel)")
    ft.add_argument("--kind", choices=["xenium", "qptiff", "tiff"])
    ft.add_argument("--channel", default="0", help="DAPI channel: index or name (default 0)")
    ft.add_argument("--px-um", type=float, help="override the pixel size of the image (um)")
    ft.add_argument("--out", required=True, help="output GeoJSON")
    ft.add_argument("--out-px-um", type=float, default=0.2125,
                    help="um per unit of the output coordinates (Xenium pixels: 0.2125, "
                    "which is what register-samples --in-px-um expects)")
    ft.add_argument("--plot", help="PNG: intensity histogram with the threshold and the polygons")
    ft.add_argument("--expect", type=int, help="expected number of samples (only a warning if different)")
    ft.add_argument("--valley", choices=["tissue", "first"], default="tissue",
                    help="which histogram valley is the threshold: 'tissue' = between the first two peaks "
                    "(default), 'first' = right after the dark mass at the start")
    ft.add_argument("--threshold", type=float, help="background/tissue threshold (default: from the histogram)")
    from .tissue import DEFAULTS

    for k, v in DEFAULTS.items():
        if v is not None:
            ft.add_argument("--" + k.replace("_", "-"), type=float, default=None,
                            help=f"default {v:g}; see docs/find-tissue.md")
    ft.add_argument("--min-sample-um2", type=float, default=None,
                    help="smallest sample; smaller pieces are merged into a neighbour or dropped "
                    "(default: adaptive, max(--min-sample-floor-um2, --min-sample-frac x the median sample))")
    sp = sub.add_parser("split-tissue", help="[DEPRECATED] revise a find-tissue result: split chosen samples "
                        "into a given number of samples")
    sp.add_argument("--image", required=True, help="the Xenium output dir (or image file) it was found on")
    sp.add_argument("--kind", choices=["xenium", "qptiff", "tiff"])
    sp.add_argument("--channel", default="0")
    sp.add_argument("--px-um", type=float, help="override the pixel size of the image (um)")
    sp.add_argument("--geojson", required=True, help="the find-tissue result to revise")
    sp.add_argument("--in-px-um", type=float, default=0.2125, help="um per unit of the --geojson coordinates")
    sp.add_argument("--split", nargs="+", required=True, metavar="NAME=N",
                    help="e.g. tissue_5=2 tissue_9=3: split sample tissue_5 into 2 and tissue_9 into 3 "
                    "(names as in the GeoJSON, or the 1-based position in the file); the splits are applied in order, "
                    "each to the result of the previous one")
    sp.add_argument("--out", required=True, help="output GeoJSON (new pieces are named <name>_1, <name>_2 ...)")
    sp.add_argument("--out-px-um", type=float, default=0.2125)
    sp.add_argument("--plot", help="PNG of the revised samples")
    sp.add_argument("--min-piece-frac", type=float, default=0.2,
                    help="a piece must be at least this fraction of the expected size (area / N)")
    for k in ("bridge_um", "seam_ratio", "core_frac", "threshold"):
        sp.add_argument("--" + k.replace("_", "-"), type=float, default=None,
                        help="starting value for the search, as in find-tissue")

    mn = sub.add_parser("match-nuclei", help="[DEPRECATED] match every Xenium nucleus to the H&E (shift of each "
                        "nucleus) and write per-cell shifts for `apply polygons --cell-shifts`", parents=W)
    _add_image_args(mn, "fixed")
    _add_image_args(mn, "moving")
    mn.add_argument("--transform", required=True)
    mn.add_argument("--out", required=True, help="parquet: one row per nucleus (own shift, score, NCC)")
    mn.add_argument("--cell-shifts-out", help="parquet: the smoothed shift of every nucleus, for apply polygons --cell-shifts")
    mn.add_argument("--sigma-um", type=float, default=10.0, help="smoothing of the cell shifts (um)")
    mn.add_argument("--region-um", type=float, nargs=4, metavar=("X0", "Y0", "X1", "Y1"), help="only this Xenium region")

    cs = sub.add_parser("cases", help="[DEPRECATED] write cell_id -> sample/case for every Xenium cell")
    cs.add_argument("--xenium", required=True)
    cs.add_argument("--geojson", required=True, help="sample polygons (e.g. SampleCoordinates.geojson)")
    cs.add_argument("--output", required=True, help=".parquet with columns cell_id, case")
    cs.add_argument("--in-px-um", type=float, default=0.2125)

    fg = sub.add_parser("figure", help="[DEPRECATED] overview PNG: sample polygons and cells on both thumbnails",
                        parents=W)
    _add_image_args(fg, "fixed")
    _add_image_args(fg, "moving")
    fg.add_argument("--transform", required=True)
    fg.add_argument("--geojson", required=True)
    fg.add_argument("--out", required=True, help="PNG file")
    fg.add_argument("--in-px-um", type=float, default=0.2125)
    fg.add_argument("--cache-dir", help="the H&E pyramid cache (default: TRANSFORM/cache)")
    fg.add_argument("--max-cells", type=int, default=120000, help="cells to draw (random subset)")

    qi = sub.add_parser("qc-images", help="cell-level QC pictures: nuclei overlay per case, and "
                        "Xenium cell outlines on H&E and DAPI", parents=W)
    _add_image_args(qi, "fixed")
    _add_image_args(qi, "moving")
    qi.add_argument("--transform", required=True)
    qi.add_argument("--geojson", required=True, help="sample polygons (one overlay per polygon)")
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


def _cmd_register(a):
    import yaml

    from . import register_paths
    from .presets import get_preset
    from .stages import stages_from_dicts

    cfg = yaml.safe_load(Path(a.config).read_text()) if a.config else {}
    preset = cfg.get("preset", a.preset)
    kw = dict(overrides=a.overrides, qc=not a.no_qc)
    if a.prealign is not None:
        kw["prealign"] = a.prealign
    if "stages" in cfg:
        kw["stages"] = stages_from_dicts(cfg["stages"])
    orientation = a.orientation or cfg.get("orientation")
    if orientation is not None:
        kw["orientation"] = orientation
    pre = get_preset(preset)
    if pre.experimental:
        logging.warning("preset %r is EXPERIMENTAL: %s", pre.name, pre.notes)
    res = register_paths(
        a.fixed, a.moving, preset, a.out, a.fixed_kind, a.moving_kind, _chan(a.fixed_channel),
        _chan(a.moving_channel), a.target_um, a.fixed_px_um, a.moving_px_um, refine=a.refine,
        workers=a.workers, cache_dir=a.cache_dir, local_refine=a.local_refine, **kw)
    print(json.dumps(dict(op=res.op, timings=res.timings, coarse_qc=res.qc), indent=1))


def _cmd_apply(a):
    import numpy as np

    from . import (load_result, load_xenium_polygons, open_pyramid, transform_points,
                   transform_polygons, warp_image, warp_labels)

    res = load_result(a.transform)
    if a.what == "points":
        import pandas as pd

        df = pd.read_csv(a.input)
        xy = transform_points(df[["x_um", "y_um"]].to_numpy(), res, a.to, workers=a.workers)
        df[f"x_moving_{a.to}"], df[f"y_moving_{a.to}"] = xy[:, 0], xy[:, 1]
        df.to_csv(a.output, index=False)
    elif a.what == "polygons":
        import geopandas as gpd

        p = Path(a.input)
        gdf = load_xenium_polygons(p) if p.is_dir() else (
            gpd.read_parquet(p) if p.suffix == ".parquet" else gpd.read_file(p))
        import pandas as pd

        shifts = pd.read_parquet(a.cell_shifts) if a.cell_shifts else None
        out = transform_polygons(gdf, res, a.to, workers=a.workers, cell_shifts=shifts)
        if a.output.endswith(".parquet"):
            out.to_parquet(a.output, index=False)             # cell_id is a column
        else:
            out.to_file(a.output)
    elif a.what == "geojson":
        from . import transfer_geojson

        rep = transfer_geojson(a.input, a.output, res, a.in_unit, a.in_px_um, a.to, a.px_um,
                               a.max_edge_um or None, xenium_dir=a.xenium)
        print(json.dumps(rep, indent=1))
    elif a.what == "tiff":
        from . import write_tiff_in_fixed_frame

        levels = open_pyramid(a.moving, a.moving_kind, a.moving_px_um)
        write_tiff_in_fixed_frame(
            levels[a.level], res, a.output, a.out_px_um, a.channels,
            compression="zlib" if a.lossless else None, quality=a.quality, tile=a.tile,
            pyramid=not a.no_pyramid, workers=a.workers, tmpdir=a.tmpdir)
    else:
        levels = open_pyramid(a.moving, a.moving_kind, a.moving_px_um)
        fn = warp_image if a.what == "image" else warp_labels
        out = a.output
        if not a.no_tar and out.endswith(".zarr"):
            out += ".tar.gz"                    # default: build in $TMPDIR, ship one archive
        fn(levels[a.level], res, out, out_px_um=a.out_px_um, channels=a.channels,
           workers=a.workers, tmpdir=a.tmpdir)
        print(out)


def _cmd_export(a):
    from . import export_transform, load_result

    for p in export_transform(load_result(a.transform), a.out, a.format, a.frame):
        print(p)


def _cmd_qc(a):
    from . import load_result
    from .presets import get_preset
    from .qc import fine_summary, run_fine_qc

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    qm = None
    mpath = a.mask if a.mask not in (None, "auto") else str(Path(a.transform) / "masks" / "quality_mask.npz")
    if a.mask is not None or Path(mpath).exists():
        if Path(mpath).exists():
            from .masking import QualityMask

            qm = QualityMask.load(mpath)
        elif a.mask not in (None, "auto"):
            raise FileNotFoundError(mpath)
    df = run_fine_qc(res, a.fixed, a.moving, fc, mc, a.fixed_kind, a.moving_kind, a.fixed_px_um,
                     a.moving_px_um, n=a.n, win_um=a.win_um, workers=a.workers, quality_mask=qm)
    out = a.out or str(Path(a.transform) / "fine_qc.csv")
    df.to_csv(out, index=False)
    print(json.dumps(fine_summary(df), indent=1))
    if a.nuclear_contrast:
        from . import open_pyramid
        from .qc import nuclear_contrast

        nc = nuclear_contrast(res, a.fixed, open_pyramid(a.moving, a.moving_kind, a.moving_px_um)[0],
                              mc, n=a.nuclear_contrast, workers=a.workers)
        print(json.dumps(dict(nuclear_contrast_n=len(nc), median=float(nc.contrast.median()),
                              frac_gt_0_5=float((nc.contrast > 0.5).mean()),
                              frac_negative=float((nc.contrast < 0).mean())), indent=1))
        if qm is not None:
            nci = nuclear_contrast(res, a.fixed, open_pyramid(a.moving, a.moving_kind, a.moving_px_um)[0], mc,
                                   n=a.nuclear_contrast, workers=a.workers, quality_mask=qm)
            print("inside the quality mask:", json.dumps(dict(nuclear_contrast_n=len(nci),
                  median=float(nci.contrast.median()), frac_gt_0_5=float((nci.contrast > 0.5).mean()),
                  frac_negative=float((nci.contrast < 0).mean()))))
    if a.cases:
        from .qc import qc_by_case

        by = qc_by_case(df, a.cases, a.cases_px_um)
        p = Path(out).with_name("qc_by_case.csv")
        by.to_csv(p, index=False)
        print(by.round(2).to_string(index=False))
        print(f"wrote {p}")


def _cmd_overlay(a):
    import numpy as np
    from skimage.io import imsave

    from . import load_result, open_pyramid
    from .presets import get_preset
    from .qc import overlay_window, tissue_centres

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    f_levels = open_pyramid(a.fixed, a.fixed_kind, a.fixed_px_um)
    m_levels = open_pyramid(a.moving, a.moving_kind, a.moving_px_um)
    f_img = min(f_levels, key=lambda im: abs(np.log(im.px_um / 0.425)))   # sharp, but light to read
    m_img = m_levels[0]
    f_img.calibrate()
    if a.x_um is None or a.y_um is None:
        for x, y in tissue_centres(f_levels, fc, 20, a.seed):
            rgb = overlay_window(res, f_img, fc, m_img, mc, x, y, a.size_um)
            if rgb is not None:
                break
    else:
        x, y = a.x_um, a.y_um
        rgb = overlay_window(res, f_img, fc, m_img, mc, x, y, a.size_um)
    if rgb is None:
        raise SystemExit("that window falls outside one of the images")
    imsave(a.out, rgb)
    print(f"wrote {a.out}: window centred at x={x:.0f} um, y={y:.0f} um, {a.size_um:.0f} um wide. "
          "Green = fixed only, magenta = moving only, white = they agree.")


def _cmd_refine(a):
    from . import load_result
    from .presets import get_preset
    from .qc import refine_translation

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    out = refine_translation(res, a.fixed, a.moving, fc, mc, a.fixed_kind, a.moving_kind,
                             a.fixed_px_um, a.moving_px_um, n=a.n, workers=a.workers)
    out.save(a.out)
    print(json.dumps(out.refinement, indent=1))


def _cmd_refine_local(a):
    from . import load_result, refine_local
    from .presets import get_preset

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    kw = {}
    if a.finer:
        from .localrefine import multiscale_schedule

        kw["schedule"] = multiscale_schedule()
    if a.cell_mask:
        from .cellmask import CellMask

        kw.update(cell_mask=CellMask(a.cell_mask), cell_mask_he=not a.cell_mask_dapi_only)
    out = refine_local(res, a.fixed, a.moving, fc, mc, a.fixed_kind, a.moving_kind, a.fixed_px_um,
                       a.moving_px_um, win_um=a.win_um, spacing_um=a.spacing_um,
                       sigmas_um=tuple(a.sigmas_um), iterations=a.iterations, workers=a.workers, **kw)
    out.save(a.out)
    print(json.dumps(out.refinement.get("local", []), indent=1))


def _cmd_register_samples(a):
    from . import register_samples

    res = register_samples(
        a.fixed, a.moving, a.geojson, a.out, a.preset, a.fixed_kind, a.moving_kind,
        _chan(a.fixed_channel), _chan(a.moving_channel), a.fixed_px_um, a.moving_px_um, a.in_px_um,
        a.global_target_um, a.target_um, a.margin_um, feather_um=a.feather_um, parallel=a.parallel,
        workers=a.workers, local_refine=a.local_refine, cache_dir=a.cache_dir, only=a.only,
        finer_local=a.finer_local, cell_mask=a.cell_mask, cell_mask_kwargs=dict(boundaries=a.cell_mask_boundaries, dilate_um=a.cell_mask_dilate_um,
                                                      soft_um=a.cell_mask_soft_um, he=not a.cell_mask_dapi_only),
        quality_mask=(a.mask_path or a.mask) or None, min_good_frac=a.min_good_frac,
        mask_kwargs={k: v for k, v in dict(he_detector=a.he_detector, histoblur_model=a.histoblur_model,
                                           blur_frac=a.blur_frac).items() if v is not None})
    ps = res.samples["per_sample"]
    print(json.dumps(dict(timings=res.timings, accepted=res.samples["n_accepted"], of=len(ps),
                          fallbacks=[n for n, r in ps.items() if not r.get("accepted")]), indent=1))


def _cmd_register_nuclei(a):
    from .nucleusreg import register_nuclei

    _, tab, rep = register_nuclei(
        a.fixed, a.moving, a.out, a.geojson, a.no_crop, a.fixed_kind, a.moving_kind, _chan(a.fixed_channel),
        _chan(a.moving_channel), a.fixed_px_um, a.moving_px_um, a.cache_dir, a.workers, a.affine_dir, a.refit_all,
        a.qc_max_nuclei, not a.no_matcher_diagnostic, True, stage2=not a.no_stage2, modality=a.modality, anchor_um=a.anchor_um, patch_um=a.patch_um,
        ncc_floor=a.ncc_floor, holdout_frac=a.holdout_frac, k_folds=a.k_folds)
    if rep.get("modality") == "codex":
        print(json.dumps({k: {kk: v.get(kk) for kk in ("spacing_um", "all", "verdict")} for k, v in rep["stages"].items()},
                         indent=1, default=float))
    else:
        print(json.dumps(dict(chosen=rep["chosen"], qc=rep["qc"], timings=rep["timings"]), indent=1))


def _cmd_codex_residual(a):
    from .codexreg import register_codex_two_stage

    rep = register_codex_two_stage(a.xenium, a.codex, a.base, a.out, moving_kind=a.codex_kind,
                                   moving_pixel_size_um=a.codex_px_um, workers=a.workers, aggregate=False)
    print(json.dumps({k: {kk: v.get(kk) for kk in ("spacing_um", "all", "verdict")} for k, v in rep["stages"].items()},
                     indent=1, default=float))


def _cmd_stage2_figure(a):
    from .stage2_figure import make_stage2_roi_figure

    r = make_stage2_roi_figure(a.dir, a.fixed, a.moving, a.out, a.moving_kind, a.moving_px_um, a.size_um, a.n_bad, a.n_good)
    print(r[["kind", "ti", "tj", "n", "shift1", "shift2", "contrast1", "contrast2"]].round(2).to_string(index=False))


def _cmd_autotune(a):
    from . import autotune

    best, trials, summary = autotune(
        a.fixed, a.moving, a.preset, a.out, tuple(a.targets_um), tuple(a.grids_um), a.n_windows,
        not a.no_local, a.fixed_kind, a.moving_kind, _chan(a.fixed_channel),
        _chan(a.moving_channel), a.fixed_px_um, a.moving_px_um, a.cache_dir, a.workers)
    print(trials.round(3).to_string(index=False))
    print("best:", summary["best"])
    if "validation" in summary:
        v = summary["validation"]
        print("spatially held-out validation (conservative):")
        for h in v["spatial_holdout"]["stages"]:
            print("  ", {k: (round(x, 3) if isinstance(x, float) else x) for k, x in h.items()})
        print("random windows (optimistic): before", v["random_windows"]["before_local"],
              "\n                             after ", v["random_windows"]["after_local"])


def _cmd_export_samples(a):
    from . import export_samples_spatialdata

    res = export_samples_spatialdata(
        a.transform, a.fixed, a.moving, a.geojson, a.out_dir, a.slide, a.fixed_kind, a.moving_kind,
        a.fixed_px_um, a.moving_px_um, a.in_px_um, a.margin_um, a.morphology_px_um, a.only, a.parallel,
        a.workers, tmpdir=a.tmpdir, overwrite=a.overwrite)
    bad = [r for r in res if "error" in r]
    print(json.dumps(dict(written=len(res) - len(bad), failed=[r["name"] for r in bad]), indent=1))


def _cmd_export_final(a):
    from .finalexport import export_final

    qc = export_final(a.xenium, a.target, a.stage2, a.out, a.anchor, a.slide, a.target_kind, a.target_px_um, a.canonical,
                      a.workers, samples_geojson=a.samples_geojson, archive=not a.no_archive, r_gap_um=a.r_gap_um,
                      r_allow_um=a.r_allow_um, null_ratio_min=a.null_ratio_min, area_flag=a.area_flag,
                      contrast_fail_quantile=a.contrast_fail_quantile, in_px_um=a.in_px_um, margin_um=a.margin_um)
    print(json.dumps({k: qc[k] for k in ("decision", "accepted", "applied", "pixels", "flags")}, indent=1, default=float))


def _cmd_find_tissue(a):
    from .tissue import DEFAULTS, find_tissue, plot_tissue, polygons_to_geojson

    params = {k: getattr(a, k) for k in list(DEFAULTS) if getattr(a, k, None) is not None}
    params["valley"] = a.valley
    if a.threshold is not None:
        params["threshold"] = a.threshold
    if a.px_um:
        params["pixel_size_um"] = a.px_um
    polys, d = find_tissue(a.image, a.kind, _chan(a.channel), expect=a.expect, **params)
    polygons_to_geojson(polys, a.out, a.out_px_um)
    if a.plot:
        plot_tissue(polys, d, a.plot)
    print(json.dumps({k: d[k] for k in ("threshold", "threshold_method", "peaks", "n_samples", "n_merged",
                                        "n_dropped", "areas_mm2")}, indent=1))


def _cmd_split_tissue(a):
    from .geo import _shapes
    from .tissue import find_tissue, plot_segmentation, polygons_to_geojson, split_sample

    gj = json.loads(Path(a.geojson).read_text())
    names, polys = _shapes(gj, a.in_px_um)
    params = {k: getattr(a, k) for k in ("bridge_um", "seam_ratio", "core_frac", "threshold")
              if getattr(a, k) is not None}
    if a.px_um:
        params["pixel_size_um"] = a.px_um
    from .tissue import _load_smoothed, DEFAULTS
    p0 = dict(DEFAULTS, pixel_size_um=a.px_um)
    _, px, sm = _load_smoothed(a.image, a.kind, _chan(a.channel), p0)     # read the image once
    img = dict(_image=sm, pixel_size_um=px)
    for item in a.split:
        name, _, n = item.rpartition("=")
        which = int(name) if name.isdigit() else name
        polys, info = split_sample(polys, which, int(n), img, names=names, min_piece_frac=a.min_piece_frac,
                                   **params)
        print(f"{name} -> {n}: {info['method']}", {k: info[k] for k in ("bridge_um", "seam_ratio", "core_frac")
                                                   if k in info}, "areas mm2", [round(x, 2) for x in info["areas_mm2"]])
        names = info["names"]                                        # the new pieces are <name>_1, _2 ...
    polygons_to_geojson(polys, a.out, a.out_px_um, names=names)
    if a.plot:
        plot_segmentation(polys, sm, px, a.plot)


def _cmd_match_nuclei(a):
    from . import load_result
    from .nucleimatch import cell_shifts, match_nuclei
    from .presets import get_preset

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    df = match_nuclei(res, a.fixed, a.fixed, a.moving, fc, mc, a.fixed_kind, a.moving_kind, a.fixed_px_um,
                      a.moving_px_um, workers=a.workers, region_um=a.region_um)
    df.to_parquet(a.out)
    import numpy as np

    g = df[df.score >= 0.5]
    mag = np.hypot(g.dx_um, g.dy_um)
    print(json.dumps(dict(nuclei=len(df), median_shift_um=float(mag.median()), p90_um=float(mag.quantile(.9)),
                          frac_gt1um=float((mag > 1).mean()), frac_gt2um=float((mag > 2).mean()),
                          ncc_registered=float(g.ncc0.median()), ncc_own_best=float(g.score.median())), indent=1))
    if a.cell_shifts_out:
        cell_shifts(g, a.sigma_um).to_parquet(a.cell_shifts_out)


def _cmd_cases(a):
    from . import write_cell_case_table

    df = write_cell_case_table(a.xenium, a.geojson, a.output, a.in_px_um)
    print(df.case.value_counts(dropna=False).to_string())


def _cmd_figure(a):
    from . import load_result, make_overview_figure
    from .presets import get_preset

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    make_overview_figure(a.fixed, a.moving, res, a.geojson, a.out, a.fixed_kind, a.moving_kind, fc,
                         a.fixed_px_um, a.moving_px_um, a.cache_dir or Path(a.transform) / "cache",
                         a.in_px_um, max_cells=a.max_cells)


def _cmd_qc_images(a):
    from . import load_result
    from .figure import make_case_overlay_grid, make_cell_outline_panels
    from .presets import get_preset

    res = load_result(a.transform)
    pre = get_preset(res.preset) if res.preset else get_preset("affine_only")
    fc = _chan(a.fixed_channel) if a.fixed_channel is not None else pre.fixed_channel
    mc = _chan(a.moving_channel) if a.moving_channel is not None else pre.moving_channel
    out = Path(a.out_dir)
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
        tag = f"  [DEPRECATED: use {p.deprecated}]" if p.deprecated else "  [EXPERIMENTAL]" if p.experimental else ""
        print(f"{p.name}{tag}\n  {p.description}")
        print(f"  target_um={p.target_um}  orientation={p.orientation}  "
              f"fixed_channel={p.fixed_channel}  moving_channel={p.moving_channel}")
        for i, s in enumerate(p.stages):
            print(f"  stage {i}: {s.to_dict()}")
        if p.notes:
            print(f"  notes: {p.notes}")
        return
    for n, p in list_presets().items():
        tag = "[deprecated] " if p.deprecated else "[experimental] " if p.experimental else ""
        print(f"{n:16}{tag}{p.description}")


def main(argv=None):
    a = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO,
                        format="%(asctime)s %(message)s")
    if a.cmd in DEPRECATED:
        logging.warning("`slidereg %s` is deprecated; use %s (docs/deprecated/)", a.cmd, DEPRECATED[a.cmd])
    if hasattr(a, "workers"):
        from .parallel import resolve_workers, set_workers

        n = set_workers(a.workers)          # also sets elastix's thread count
        logging.info("using %d threads (%s)", n, "--workers" if a.workers else "scheduler "
                     "allocation or all visible cores")
    {"register": _cmd_register, "apply": _cmd_apply, "export": _cmd_export, "qc": _cmd_qc,
     "refine": _cmd_refine, "overlay": _cmd_overlay, "cases": _cmd_cases, "find-tissue": _cmd_find_tissue, "match-nuclei": _cmd_match_nuclei, "export-samples": _cmd_export_samples, "export-final": _cmd_export_final, "split-tissue": _cmd_split_tissue,
     "figure": _cmd_figure, "register-samples": _cmd_register_samples, "register-nuclei": _cmd_register_nuclei, "codex-residual": _cmd_codex_residual, "stage2-figure": _cmd_stage2_figure, "autotune": _cmd_autotune, "refine-local": _cmd_refine_local, "unpack": _cmd_unpack, "qc-images": _cmd_qc_images, "presets": _cmd_presets}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
