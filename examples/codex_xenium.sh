#!/usr/bin/env bash
# CODEX registration: Xenium (fixed) <- CODEX/PhenoCycler (moving), then cell refinement and the final export.
set -euo pipefail
XENIUM=/path/to/xenium_output_dir
CODEX=/path/to/codex_scan.qptiff
SAMPLES=/path/to/sample_annotation.geojson   # sample polygons in Xenium pixels (optional; one polygon = no split)
OUT=/path/to/out/slide1
W=12

# 1. registration: affine (orientation search) -> B-spline (100 um) -> fine B-spline (30 um), fitted to nuclei
slidereg register-nuclei --fixed "$XENIUM" --moving "$CODEX" --out "$OUT/registration" --workers $W

# 2. cell refinement, relaxed masks, every CODEX channel per nucleus / cell / cytoplasm, QC, archives, REPORT.html
slidereg export-final --xenium "$XENIUM" --target "$CODEX" --stage2 "$OUT/registration/stage2" \
    --samples-geojson "$SAMPLES" --out "$OUT/final_export" --slide slide1 --workers $W
