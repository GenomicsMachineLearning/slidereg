"""segment-tissues, edit-tissues, map-tissues."""
from __future__ import annotations

from pathlib import Path

from .common import add_command, print_json


def add_commands(sub):
    ts = add_command(sub, "segment-tissues", _segment_tissues, "outline and number the tissue pieces of one Xenium morphology TIFF "
                     "as GeoJSON polygons, for review in Xenium Explorer")
    ts.add_argument("tiff", help="morphology TIFF or OME-TIFF (2D or z-stack); only this file is read")
    ts.add_argument("--out", default="tissues.geojson", help="GeoJSON to write")
    ts.add_argument("--margin-um", type=float, default=20.0, help="margin around the tissue")
    ts.add_argument("--min-area-um2", type=float, default=250000.0, help="smaller fragments join the piece within 20 um of them, "
                    "or are ignored")
    ts.add_argument("--max-hole-um2", type=float, default=250000.0, help="fill internal gaps up to this size")
    ts.add_argument("--threshold", type=float, help="tissue threshold in image counts (default: from the background)")
    ts.add_argument("--figure", help="also write a PNG of the slide with the numbered outlines")

    et = add_command(sub, "edit-tissues", _edit_tissues, "correct a tissues.geojson: cut a polygon that holds N tissues, merge polygons")
    et.add_argument("geojson", help="output of segment-tissues, or of an earlier edit-tissues")
    et.add_argument("--tiff", help="the morphology TIFF (needed for --split)")
    et.add_argument("--split", nargs="+", default=[], metavar="ID=N", help="piece and number of tissues in it: 003=2")
    et.add_argument("--merge", nargs="+", default=[], metavar="ID,ID", help="pieces to merge, one group each: 010,011")
    et.add_argument("--out", help="default: <input>_edited.geojson")
    et.add_argument("--min-area-um2", type=float, default=250000.0, help="smallest part a cut may leave")
    et.add_argument("--figure", help="also write a PNG of the slide with the numbered outlines (needs --tiff)")
    et.add_argument("--keep-ids", action="store_true", help="do not number all pieces again (parts: 003-1, 003-2)")

    mt = add_command(sub, "map-tissues", _map_tissues, "sample ids for the tissue pieces: AI readers compare the numbered pieces with "
                     "a hand drawing and write mapping.csv and a review figure for a person to correct; without --drawing an empty "
                     "mapping.csv to fill in")
    mt.add_argument("geojson", help="the corrected tissues.geojson")
    mt.add_argument("--tiff", required=True, help="the morphology TIFF")
    mt.add_argument("--drawing", help="photo or scan of the hand drawing (png, jpg, tiff)")
    mt.add_argument("--out", required=True, help="folder for mapping.csv, mapping_review.png and the input of the readers")
    mt.add_argument("--sample-ids", help="text file with the sample ids expected on the slide, one per line")
    mt.add_argument("--readers", type=int, default=3, help="independent AI readings (Claude Code CLI; the images are sent to that "
                    "service)")
    mt.add_argument("--model", help="model of the readers (default: that of the Claude Code CLI)")
    mt.add_argument("--no-run", action="store_true", help="start no reader: write the images and PROMPT.md, and use the answers "
                    "saved in OUT/readings/*.json")


def _summary(out, geojson):
    pieces = {f["properties"]["name"]: f["properties"].get("review") for f in geojson["features"]}
    print_json(dict(out=out, pieces=len(pieces), review=[n for n, r in pieces.items() if r]))


def _segment_tissues(a):
    from ..tissue.segment import segment_tissues

    fc = segment_tissues(a.tiff, a.out, a.margin_um, a.min_area_um2, a.max_hole_um2, a.threshold, a.workers)
    if a.figure:
        from ..tissue.figures import tissue_figure

        tissue_figure(a.out, a.tiff, a.figure, a.workers)
    _summary(a.out, fc)


def _edit_tissues(a):
    from ..tissue.edit import edit_tissues

    if bad := [s for s in a.split if not s.partition("=")[2].isdigit()]:
        raise ValueError(f"--split takes ID=N, got {' '.join(bad)}")
    if a.figure and not a.tiff:
        raise ValueError("--figure needs --tiff")
    out = a.out or str(Path(a.geojson).with_name(Path(a.geojson).stem + "_edited.geojson"))
    fc = edit_tissues(a.geojson, a.tiff, dict(s.split("=") for s in a.split), [g.split(",") for g in a.merge], out,
                      a.min_area_um2, not a.keep_ids, a.workers)
    if a.figure:
        from ..tissue.figures import tissue_figure

        tissue_figure(out, a.tiff, a.figure, a.workers)
    _summary(out, fc)


def _map_tissues(a):
    from ..tissue.propose import map_tissues

    print_json(map_tissues(a.geojson, a.tiff, a.out, a.drawing, a.sample_ids, a.readers, not a.no_run, a.model, a.workers))
