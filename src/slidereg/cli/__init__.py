"""Nucleus-level registration of Xenium, CODEX, H&E and other whole-slide images of one tissue, and the registered export.

registration
  register          any number of images at once: name them and say which one is fixed
  register-nuclei   one moving image onto one fixed image (what `register` runs for each image)
  segment-nuclei    nucleus outlines of an image, for a registration without a Xenium run
  qc-images         pictures and numbers of a registration at the scale of single cells

export
  export-final      cells, transcripts, protein and images on the target's pixel grid: one SpatialData archive per slide
  export-images     every registered image on the grid of the fixed one, as OME-TIFF
  export-explorer   an export-final archive as a Xenium Explorer folder

tissue pieces (slides with many samples)
  segment-tissues   outline and number the tissue pieces of a Xenium slide as GeoJSON
  edit-tissues      cut or merge those pieces
  map-tissues       give them their sample ids

utilities
  example-data      a small made-up slide to try all of this on
  unpack            extract a .zarr.tar.gz into $TMPDIR
  presets           list the recipes of the affine step
"""
from __future__ import annotations

import argparse
import logging
import sys

from .._version import __version__
from . import export, registration, tissue, tools


def build_parser():
    ap = argparse.ArgumentParser(prog="slidereg", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-v", "--verbose", action="store_true", help="debug logging, and the full traceback of an error")
    ap.add_argument("--version", action="version", version=f"slidereg {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="command", help="slidereg <command> -h shows its options")
    for group in (registration, export, tissue, tools):
        group.add_commands(sub)
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO, format="%(asctime)s %(message)s")
    if not a.verbose:
        logging.getLogger("numexpr").setLevel(logging.WARNING)                  # both report every array they open
        logging.getLogger("ome_zarr").setLevel(logging.ERROR)
    try:
        if hasattr(a, "workers"):
            from ..core.parallel import set_workers

            n = set_workers(a.workers)      # also sets elastix's thread count
            logging.info("using %d threads (%s)", n, "--workers" if a.workers else "scheduler allocation or all visible cores")
        a.run(a)
    except (ValueError, OSError, ImportError, RuntimeError) as e:               # what the user can put right; a bug keeps its traceback
        if argv is not None or a.verbose:                                       # called from Python, or with -v
            raise
        sys.exit(f"slidereg {a.cmd}: error: {e}")
