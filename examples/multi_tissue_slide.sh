#!/usr/bin/env bash
# Many tissue pieces on one Xenium slide: outline, correct, name, register, export. See docs/mapping.md.
# Run it step by step: ./multi_tissue_slide.sh 1, look at the result, edit below, ./multi_tissue_slide.sh 2, ...
set -euo pipefail
XENIUM=/path/to/xenium_output_dir
TIFF=$XENIUM/morphology_focus/ch0000_dapi.ome.tif       # the DAPI morphology image
DRAWING=/path/to/drawing.jpg                            # hand drawing with the sample ids; empty = fill in the ids by hand
HE=/path/to/he_scan.tif
PX=0.25                                                 # H&E pixel size (um/px) when the file has none
OUT=/path/to/out/slide1
SPLIT=()                                                # step 2: pieces that hold several tissues, e.g. (003=2 069=2)
MERGE=()                                                # step 2: pieces that belong together, e.g. (010,011)
W=12
mkdir -p "$OUT"

case "${1:?give the step: 1, 2, 3 or 4}" in
1)  # outline -> look at tissues.png
    slidereg segment-tissues "$TIFF" --out "$OUT/tissues.geojson" --figure "$OUT/tissues.png" --workers $W ;;
2)  # correct -> look at tissues_final.png
    if [ ${#SPLIT[@]} -eq 0 ] && [ ${#MERGE[@]} -eq 0 ]; then
        cp "$OUT/tissues.geojson" "$OUT/tissues_final.geojson"
    else
        slidereg edit-tissues "$OUT/tissues.geojson" --tiff "$TIFF" ${SPLIT[@]+--split "${SPLIT[@]}"} \
            ${MERGE[@]+--merge "${MERGE[@]}"} --out "$OUT/tissues_final.geojson" --figure "$OUT/tissues_final.png" --workers $W
    fi ;;
3)  # sample ids -> correct mapping/mapping.csv; run again to redraw mapping_review.png
    slidereg map-tissues "$OUT/tissues_final.geojson" --tiff "$TIFF" ${DRAWING:+--drawing "$DRAWING"} \
        --out "$OUT/mapping" --workers $W ;;
4)  # registration and export per sample
    slidereg register-nuclei --fixed "$XENIUM" --moving "$HE" --moving-px-um $PX --geojson "$OUT/tissues_final.geojson" \
        --mapping "$OUT/mapping/mapping.csv" --out "$OUT/registration" --workers $W
    slidereg export-final --xenium "$XENIUM" --target "$HE" --target-px-um $PX --stage2 "$OUT/registration/stage2" \
        --samples-geojson "$OUT/tissues_final.geojson" --mapping "$OUT/mapping/mapping.csv" \
        --out "$OUT/final_export" --slide slide1 --workers $W ;;
*)  echo "unknown step $1" >&2; exit 1 ;;
esac
