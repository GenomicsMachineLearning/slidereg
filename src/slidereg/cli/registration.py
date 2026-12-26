"""register, register-nuclei, segment-nuclei, qc-images."""
from __future__ import annotations

from .common import KINDS, add_command, add_image_args, add_mapping_args, channel, named_values, print_json


def add_commands(sub):
    rg = add_command(sub, "register", _register, "register any number of images of one tissue at once; you only choose which one is "
                     "fixed. OUT/transforms/<name> maps the fixed image onto each other image, OUT/registration.json lists "
                     "everything, OUT/qc holds the check of every image")
    rg.add_argument("--image", nargs="+", action="extend", default=[], metavar="NAME=PATH", help="the images, each with a short "
                    "name: xenium=/data/run1 he=/data/he.tif codex=/data/scan.qptiff")
    rg.add_argument("--fixed", metavar="NAME", help="the image that stays as it is; all others are moved onto it")
    rg.add_argument("--out", help="output folder; run again with a new --image, or another --fixed, to go on in it")
    rg.add_argument("--px-um", nargs="+", action="extend", default=[], metavar="NAME=UM", help="pixel size of an image whose file has "
                    "none: he=0.25")
    rg.add_argument("--channel", nargs="+", action="extend", default=[], metavar="NAME=CHANNEL", help="registration channel of an "
                    "image (default: its nuclear stain): codex=DAPI-01")
    rg.add_argument("--kind", nargs="+", action="extend", default=[], metavar="NAME=KIND", help="xenium, qptiff or tiff, when the "
                    "path does not tell")
    rg.add_argument("--config", help="YAML file with the same settings (images, fixed, out, samples, ...); options given here win")
    rg.add_argument("--samples", metavar="GEOJSON", help="sample polygons in pixels of the Xenium run (without one: of the fixed "
                    "image): one affine per sample, for slides whose pieces moved separately")
    add_mapping_args(rg, "--samples")
    rg.add_argument("--nuclei", help="nucleus outlines of the fixed image when there is no Xenium run: a folder from segment-nuclei, "
                    "a GeoJSON (QuPath) or a label TIFF (Cellpose, StarDist); default: they are segmented")
    rg.add_argument("--cache-dir", help="where the reduced pyramid of a huge single-level TIFF is kept (default: in OUT)")

    rn = add_command(sub, "register-nuclei", _register_nuclei, "register one moving image onto one fixed image, usually an H&E or "
                     "CODEX image onto a Xenium run: affine (with orientation search) -> B-spline -> fine B-spline, both fitted to "
                     "nuclei and checked on held-out nuclei; OUT/stage2 is the input of export-final")
    add_image_args(rn, "fixed")
    add_image_args(rn, "moving")
    rn.add_argument("--out", required=True, help="output folder; OUT/stage2 is the transform that export-final takes")
    rn.add_argument("--geojson", help="sample polygons in pixels of the fixed image: one affine per sample, then stitched (optional)")
    add_mapping_args(rn, "--geojson")
    rn.add_argument("--no-crop", action="store_true", help="ignore --geojson: the whole slide is one sample")
    rn.add_argument("--in-px-um", type=float, help="um per unit of the polygon coordinates (default: a pixel of the fixed image)")
    rn.add_argument("--nuclei", help="folder with the nucleus outlines of a fixed image that is no Xenium run (segment-nuclei)")
    rn.add_argument("--modality", choices=["he", "codex"], help="the recipe: he for hematoxylin against DAPI, codex for the same "
                    "kind of nuclear stain in both images (default: from the images)")
    rn.add_argument("--affine-dir", help="reuse the output folder of an earlier affine step")
    rn.add_argument("--cache-dir", help="where the reduced pyramid of a huge single-level TIFF is kept (default: in OUT)")
    rn.add_argument("--no-stage2", action="store_true", help="skip the fine B-spline (default: run it; export-final uses its result)")
    he = rn.add_argument_group("settings of the he recipe")
    he.add_argument("--anchor-um", type=float, help="one nucleus-centred patch per square of this size (default 20)")
    he.add_argument("--patch-um", type=float, help="size of these patches (default 40)")
    he.add_argument("--ncc-floor", type=float, help="reliability: NCC after the measured shift (default 0.5)")
    he.add_argument("--holdout-frac", type=float, help="fraction of 120 um blocks never used for fitting (default 0.1)")
    he.add_argument("--k-folds", type=int, help="folds of the cross-validation (default 4)")
    he.add_argument("--refit-all", action="store_true", help="deliver a fit that also uses the permanent holdout")
    he.add_argument("--qc-max-nuclei", type=int, default=100000, help="nuclei measured for the held-out QC (default 100000)")
    he.add_argument("--no-matcher-diagnostic", action="store_true", help="skip the second, template-matching check in the QC table")

    sn = add_command(sub, "segment-nuclei", _segment_nuclei, "nucleus outlines of an image, in the layout of a Xenium run, for a "
                     "registration without one; or convert the outlines of another program")
    sn.add_argument("image", help="any TIFF/OME-TIFF/SVS or .qptiff")
    sn.add_argument("--out", required=True, help="folder for nucleus_boundaries.parquet and cells.parquet")
    sn.add_argument("--channel", help="nuclear channel (default: hematoxylin, or the channel named like a nuclear stain)")
    sn.add_argument("--px-um", type=float, help="pixel size (um/px) when the file has none")
    sn.add_argument("--kind", choices=KINDS, help="override the kind inferred from the path")
    sn.add_argument("--outlines", help="take the nuclei from this file instead: a GeoJSON or a label TIFF, in full-resolution pixels "
                    "of the image")
    sn.add_argument("--diameter-um", type=float, default=5.0, help="typical nucleus diameter in the section (default 5): smaller "
                    "splits dense nuclei better, larger keeps big ones in one piece")
    sn.add_argument("--figure", help="also write a PNG with the outlines in a few windows")

    qi = add_command(sub, "qc-images", _qc_images, "pictures of a registration at the scale of single cells: a nuclei overlay per "
                     "sample, and Xenium cell outlines on both images; plus the remaining shift per sample")
    add_image_args(qi, "fixed")
    add_image_args(qi, "moving")
    qi.add_argument("--transform", required=True, help="output folder of a registration (e.g. OUT/stage2)")
    qi.add_argument("--nuclei", help="folder with the nucleus outlines of a fixed image that is no Xenium run (OUT/nuclei of register)")
    qi.add_argument("--geojson", required=True, help="sample polygons (one overlay per polygon)")
    add_mapping_args(qi, "--geojson")
    qi.add_argument("--out-dir", required=True, help="folder for the two pictures and qc_by_case.csv")
    qi.add_argument("--size-um", type=float, default=120.0, help="width of a window (um)")
    qi.add_argument("--n-outline-panels", type=int, default=6, help="number of windows with cell outlines")
    qi.add_argument("--n-qc", type=int, default=1000, help="windows for the per-sample medians used in titles and ranking")
    qi.add_argument("--cases", nargs="*", help="samples for the outline panels (default: the worst and the best)")
    qi.add_argument("--in-px-um", type=float, help="um per unit of the polygon coordinates (default: a pixel of the fixed image)")
    qi.add_argument("--seed", type=int, default=0, help="another number draws other random windows (default 0)")


def _register(a):
    from ..registration.multi import read_config, register_images

    c = read_config(a.config) if a.config else {}
    images = dict(c.pop("images", {}))
    for name, path in named_values(a.image, "--image").items():
        images[name] = dict(images.get(name, {}), path=path)
    for option, key, convert in (("--px-um", "px_um", float), ("--channel", "channel", channel), ("--kind", "kind", str)):
        for name, value in named_values(getattr(a, key), option).items():
            if name not in images:
                raise ValueError(f"{option} {name}=...: no image has that name")
            try:
                images[name][key] = convert(value)
            except ValueError:
                raise ValueError(f"{option} {name}={value}: this takes a number") from None
    given = dict(fixed=a.fixed, out_dir=a.out, samples=a.samples, mapping=a.mapping, nuclei=a.nuclei, cache_dir=a.cache_dir,
                 allow_unverified=a.allow_unverified or None)
    c.update({k: v for k, v in given.items() if v is not None})
    if missing := [o for o, k in (("--fixed", "fixed"), ("--out", "out_dir")) if not c.get(k)]:
        raise ValueError(f"{' and '.join(missing)} missing (on the command line or in --config)")
    reg = register_images(images, workers=a.workers, **c)
    print_json(dict(out=str(reg.folder), fixed=reg.fixed, hub=reg.hub, images=list(reg.images), qc=reg.qc))


def _register_nuclei(a):
    from ..registration.nuclei import register_nuclei
    from ..registration.same_stain import stage_qc_row

    recipe = {k: getattr(a, k) for k in ("anchor_um", "patch_um", "ncc_floor", "holdout_frac", "k_folds") if getattr(a, k) is not None}
    _, _, rep = register_nuclei(
        a.fixed, a.moving, a.out, a.geojson, a.no_crop, a.fixed_kind, a.moving_kind, channel(a.fixed_channel),
        channel(a.moving_channel), a.fixed_px_um, a.moving_px_um, a.cache_dir, a.workers, a.affine_dir, a.refit_all,
        a.qc_max_nuclei, not a.no_matcher_diagnostic, stage2=not a.no_stage2, modality=a.modality, mapping=a.mapping,
        allow_unverified=a.allow_unverified, nuclei=a.nuclei, in_px_um=a.in_px_um, **recipe)
    codex = rep.get("modality") == "codex"
    steps = rep["stages"] if codex else {"stage2": stage_qc_row(rep["stage2"], "stage2")} if rep.get("stage2") else {}
    steps = {k: {kk: v.get(kk) for kk in ("spacing_um", "all", "verdict")} for k, v in steps.items()}
    print_json(steps if codex else dict(chosen=rep["chosen"], qc=rep["qc"], timings=rep["timings"], **steps))


def _segment_nuclei(a):
    from ..io.source import ImageSource
    from ..registration.nucleus_masks import convert_nuclei, nuclei_figure, segment_nuclei

    source = ImageSource(a.image, channel(a.channel), a.px_um, a.kind)
    if a.outlines:
        info = convert_nuclei(a.outlines, source, a.out)
    else:
        info = segment_nuclei(source, a.out, diameter_um=a.diameter_um, workers=a.workers)
    if a.figure:
        nuclei_figure(source, a.out, a.figure)
    print_json(info)


def _qc_images(a):
    from pathlib import Path

    from ..core.result import final_transform, load_result
    from ..io.source import Pair
    from ..qc.figures import qc_images
    from ..tissue.mapping import named_polygons

    pair = Pair.of(a.fixed, a.moving, channel(a.fixed_channel), channel(a.moving_channel), a.fixed_kind, a.moving_kind, a.fixed_px_um,
                   a.moving_px_um, a.nuclei)
    geojson = named_polygons(a.geojson, a.mapping, Path(a.out_dir) / "samples.geojson", a.allow_unverified)
    print_json(qc_images(load_result(final_transform(a.transform)), pair, geojson, a.out_dir, a.n_qc, a.size_um, a.n_outline_panels, a.cases,
                         a.in_px_um or pair.fixed.full().px0_um, a.seed, a.workers))
