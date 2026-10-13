#!/usr/bin/env bash
# H&E registration: Xenium (fixed) <- H&E (moving), then the final registered export.
# Edit the paths; run from any directory. About 1-3 h per slide on 12 cores.
set -euo pipefail
XENIUM=/path/to/xenium_output_dir            # Xenium output (morphology_focus, cells.zarr.zip, transcripts.parquet, ...)
HE=/path/to/he_scan.tif                      # the H&E scan, kept unchanged in the export
SAMPLES=/path/to/SampleCoordinates.geojson   # sample polygons in Xenium pixels (optional; one polygon = no split)
OUT=/path/to/out/slide1
PX=0.25                                      # H&E pixel size (um/px) when the file has none
W=12

# 1. registration: affine (orientation search, one per sample, stitched) -> B-spline -> fine B-spline (20 um)
slidereg register-nuclei --fixed "$XENIUM" --moving "$HE" --moving-px-um $PX --geojson "$SAMPLES" \
    --out "$OUT/registration" --workers $W

# 2. per-cell shifts (cell anchor + null control), relaxed masks, polygons, transcripts, cell table, QC,
#    <slide>.zarr.tar.gz + one archive per sample, REPORT.html
slidereg export-final --xenium "$XENIUM" --target "$HE" --target-px-um $PX \
    --stage2 "$OUT/registration/stage2" --samples-geojson "$SAMPLES" \
    --out "$OUT/final_export" --slide slide1 --workers $W
