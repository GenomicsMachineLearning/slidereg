"""export-final, export-images, export-explorer."""
from __future__ import annotations

from .common import KINDS, add_command, add_mapping_args, channel, print_json


def add_commands(sub):
    ef = add_command(sub, "export-final", _export_final, "the registered export of one slide on the pixel grid of the target image: cell "
                     "and nucleus masks, polygons, transcripts, counts, protein, the images, QC, figures and a report, as one "
                     "SpatialData archive per slide and per sample")
    src = ef.add_argument_group("input: the output of `register`, or the files one by one")
    src.add_argument("--registration", metavar="DIR", help="output folder of `register`: Xenium run, target, transform, sample polygons "
                     "and further images are taken from it")
    src.add_argument("--target", help="with --registration: the name of the image to write everything on (default: the fixed "
                     "one). Else: the target image, kept unchanged")
    src.add_argument("--images", nargs="*", metavar="NAME", help="with --registration: further images to move onto the target (default: "
                     "all; none after the option: no further image)")
    src.add_argument("--xenium", help="Xenium output folder")
    src.add_argument("--stage2", help="folder of the transform (OUT/stage2 of register-nuclei)")
    src.add_argument("--target-kind", choices=KINDS, help="override the kind inferred from the path")
    src.add_argument("--target-px-um", type=float, help="target pixel size when the file has none (H&E)")
    src.add_argument("--target-channel", help="nuclear channel of the target (default: hematoxylin, or the channel named like a "
                     "nuclear stain)")
    src.add_argument("--target-name", help="names the table with the target's protein, <name>_protein (default: codex)")
    src.add_argument("--anchor", help="cell-anchor output made on that transform (default: run it into OUT/cell_anchor)")
    src.add_argument("--canonical", help="Xenium masks of an earlier export of the same run (default: built into OUT/work/canonical)")
    ef.add_argument("--out", required=True, help="output folder; an interrupted export continues in it")
    ef.add_argument("--slide", default="slide", help="name of the archive: OUT/<slide>.zarr.tar.gz")
    ef.add_argument("--xenium-stains", nargs="*", metavar="NAME", help="also move the staining images of the Xenium run (cell boundary, "
                    "RNA and protein stains) onto the target, and measure them per cell: all of them, or the channels named here")
    ef.add_argument("--no-cell-refinement", action="store_true", help="no per-cell shifts: cells stay where the registration puts them")
    ef.add_argument("--r-gap-um", type=float, default=1.0, help="fill gaps next to a moved cell up to this distance")
    ef.add_argument("--r-allow-um", type=float, default=1.0, help="largest distance at which a boundary may be repaired")
    ef.add_argument("--null-ratio-min", type=float, default=2.0, help="per-cell shifts are used only if they pass the contrast gate this "
                    "many times as often as randomly rotated ones")
    ef.add_argument("--area-flag", type=float, default=0.2, help="flag |final / stage-2 area - 1| above this")
    ef.add_argument("--contrast-fail-quantile", type=float, default=0.05, help="cells whose final nucleus-outline contrast is in this "
                    "lowest fraction of all cells fail QC")
    ef.add_argument("--samples-geojson", help="sample polygons: one <slide>__<sample>.zarr.tar.gz per sample")
    add_mapping_args(ef, "--samples-geojson")
    ef.add_argument("--in-px-um", type=float, help="um per unit of the polygon coordinates (default: what the registration used, "
                    "else 0.2125 = Xenium pixels)")
    ef.add_argument("--margin-um", type=float, default=100.0, help="margin around each sample polygon (target um)")
    ef.add_argument("--no-archive", action="store_true", help="keep the whole-slide zarr as a folder")

    ei = add_command(sub, "export-images", _export_images, "write every registered image on the pixel grid of the fixed one, as pyramidal "
                     "OME-TIFFs that overlay in QuPath, napari or the Xenium Explorer")
    ei.add_argument("registration", help="output folder of `register`")
    ei.add_argument("--out", required=True, help="folder for the files <name>_on_<fixed>.ome.tif")
    ei.add_argument("--images", nargs="+", metavar="NAME", help="which images (default: all but the fixed one)")
    ei.add_argument("--onto", metavar="NAME", help="use the grid of this image instead of the fixed one")
    ei.add_argument("--channels", nargs="+", metavar="CHANNEL", help="only these channels of the multichannel images")
    ei.add_argument("--downsample", type=int, default=1, help="write on a grid this many times coarser (default 1: the same pixels)")

    xe = add_command(sub, "export-explorer", _export_explorer, "Xenium Explorer folder from an export-final archive: every fluorescence "
                     "channel in the morphology image, the H&E on the same grid (no alignment file), cell polygons, counts, "
                     "transcripts and cell groupings")
    xe.add_argument("source", help="<slide>.zarr.tar.gz or a sample archive from export-final (or an unpacked .zarr)")
    xe.add_argument("--out", required=True, help="Explorer folder to write (open OUT/experiment.xenium)")
    xe.add_argument("--cells", choices=["final", "stage2"], default="final",
                    help="cell polygons and transcript positions after cell refinement (final) or as registered (stage2)")
    xe.add_argument("--annotation", help="CSV with a cell_id column; every other column becomes a cell grouping")
    xe.add_argument("--groupings", nargs="*", default=["sample_id", "qc_contrast_status"],
                    help="cell-table columns shown as groupings when they have more than one value")
    xe.add_argument("--run-name", help="name shown in the Explorer (default: slide__sample)")
    xe.add_argument("--no-transcripts", action="store_true", help="skip transcripts.zarr.zip (faster, smaller)")


def _export_final(a):
    from ..export.final import export_final

    options = dict(anchor_dir=a.anchor, slide=a.slide, canonical_dir=a.canonical, workers=a.workers, archive=not a.no_archive,
                   mapping=a.mapping, allow_unverified=a.allow_unverified, refine_cells=not a.no_cell_refinement,
                   xenium_stains=None if a.xenium_stains is None else a.xenium_stains or "all",
                   r_gap_um=a.r_gap_um, r_allow_um=a.r_allow_um, null_ratio_min=a.null_ratio_min, area_flag=a.area_flag,
                   contrast_fail_quantile=a.contrast_fail_quantile, margin_um=a.margin_um)
    if a.in_px_um is not None:
        options["in_px_um"] = a.in_px_um
    if a.registration:
        from ..export.registered import export_registered

        if clash := [o for o in ("xenium", "stage2", "target_kind", "target_px_um", "target_name") if getattr(a, o) is not None]:
            raise ValueError(f"--{clash[0].replace('_', '-')} does not go with --registration, which knows it already")
        if a.samples_geojson:
            options["samples_geojson"] = a.samples_geojson
        qc = export_registered(a.registration, a.out, target=a.target, images=a.images, target_channel=channel(a.target_channel), **options)
    else:
        if missing := [f"--{o}" for o in ("xenium", "target", "stage2") if getattr(a, o) is None]:
            raise ValueError(f"give --registration, or {', '.join(missing)}")
        if a.images is not None:
            raise ValueError("--images needs --registration")
        qc = export_final(a.xenium, a.target, a.stage2, a.out, target_kind=a.target_kind, target_px_um=a.target_px_um,
                          target_channel=channel(a.target_channel), target_name=a.target_name, samples_geojson=a.samples_geojson, **options)
    print_json({k: qc[k] for k in ("decision", "accepted", "applied", "pixels", "flags")})


def _export_images(a):
    from ..export.registered import export_images

    print_json(export_images(a.registration, a.out, a.images, a.onto, a.channels, a.downsample, a.workers))


def _export_explorer(a):
    from ..export.explorer import export_explorer

    print_json(export_explorer(a.source, a.out, cells=a.cells, annotation=a.annotation, groupings=a.groupings, run_name=a.run_name,
                               transcripts=not a.no_transcripts, workers=a.workers))
