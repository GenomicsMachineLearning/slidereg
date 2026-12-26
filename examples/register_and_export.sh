#!/usr/bin/env bash
#SBATCH --job-name=slidereg
#SBATCH --cpus-per-task=12
#SBATCH --mem=128G
#SBATCH --time=12:00:00
# Register the images of one slide and export cells, transcripts and protein on the fixed one.
# Set the paths in slide.yaml and here, then: bash register_and_export.sh, or sbatch register_and_export.sh
# If the job is stopped, start it again: finished steps are kept.
set -euo pipefail
SETTINGS=slide.yaml                          # images, fixed image and output folder
REG=registration                             # "out" in the settings
OUT=export
SLIDE=slide1

slidereg register --config "$SETTINGS"

# look at $REG/qc/all_images.png before you trust anything below
slidereg export-final --registration "$REG" --xenium-stains --out "$OUT" --slide "$SLIDE"

# optional: a folder for Xenium Explorer. With all transcripts of a complete slide this needs more memory than asked for above
# (about 27 GB for every 100 million), so they are left out here.
slidereg export-explorer "$OUT/$SLIDE.zarr.tar.gz" --out explorer --no-transcripts
