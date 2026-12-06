# Xenium Explorer export (`slidereg export-explorer`)

Turns an `export-final` archive (a slide or a sample) into a folder that Xenium Explorer opens like a Xenium Ranger
output. Everything in the archive is already on the target pixel grid, so the H&E needs **no alignment file** and no
keypoints in the Explorer.

```bash
pip install -e ".[final,explorer]"                 # the explorer extra adds sopa

slidereg export-explorer final/samples/slide1__Case_1.zarr.tar.gz --out explorer/Case_1
slidereg export-explorer final/slide1.zarr.tar.gz --out explorer/slide1 --annotation cell_types.csv
```

## Opening it

1. Copy the folder to the computer with Xenium Explorer and double-click `experiment.xenium`.
2. **H&E** (H&E targets): *Images* > *Add image* > *Import image* > select `he_image.ome.tif` > **"Yes, skip
   alignment"** > *Done*. The H&E is on the morphology's pixel grid, so no alignment file is needed.
3. **Cell groupings** are in the *Cells* panel: `qc_contrast_status` and `sample_id` (when they vary) and every column
   of `--annotation`.
4. CODEX targets: the CODEX channels are channels of the morphology image (*Images* panel), next to the Xenium DAPI.

## What is written

| file | content |
|---|---|
| `experiment.xenium` | metadata with the target pixel size (e.g. 0.25 um for an H&E at 0.25 um/px) |
| `morphology.ome.tif` | the Xenium DAPI through the stage-2 transform (`xenium_dapi_stage2`, uint16, unscaled); CODEX: followed by every CODEX channel (its DAPI renamed `CODEX DAPI`) |
| `he_image.ome.tif` | H&E targets: the target image, pixel-identical to the archive, as a tiled (1024 px) pyramidal interleaved-RGB OME-TIFF (zlib) |
| `cells.zarr.zip` | cell polygons (`--cells final`: after cell refinement, default; `stage2`: as registered), keyed by the Xenium `cell_id` |
| `cell_feature_matrix.zarr.zip` | Xenium counts (`layers['counts']` of the archive table) |
| `transcripts.zarr.zip` | gene transcripts (control codewords left out) at their final (or stage-2) position; `--no-transcripts` skips it |
| `analysis.zarr.zip` | cell groupings |
| `explorer_export.json` | source archive, cell state, pixel size, cell count, channels, groupings |

Cell ids are the Xenium `cell_id` strings, so a `cell_id,group` CSV made from the original Xenium run (or from any table
of this archive) also loads through the Explorer's *Cell* > *Add cell categorization*.

## Notes

- The Explorer frame is the target's pixel grid: in a sample archive the images are the crop around the sample
  polygon, and cells and transcripts are moved into that crop.
- Polygons are mask-derived pixel outlines; the Explorer files store at most 13 vertices per cell (sopa simplifies them),
  and a cell whose mask has several parts is shown by its largest part. The archive's masks stay authoritative.
- Nucleus outlines are not written: the Explorer needs one per cell and some cells have none; the Explorer then draws
  the cell outline for both.
- Cells without a polygon (empty final mask) are left out and counted in `explorer_export.json`.
- The Explorer files are written with [sopa](https://github.com/gustaveroussy/sopa) (`sopa.io.explorer`), with two
  corrections: the morphology is written as uint16 (sopa's default rescales to uint8 by the dtype maximum, which leaves a
  dim DAPI almost black), and `experiment.xenium` is written with the real pixel size (sopa 2.2 passes it to the wrong
  argument).
- Time: an H&E sample archive with 4,545 cells and 2.4 million transcripts (5,447 x 11,070 px) takes ~20 s. A CODEX
  archive (3.7 GB; 64,694 cells; 10,614 x 11,878 px; 24 morphology channels) takes ~4 min and ~10 GB RAM, and writes a
  1.8 GB `morphology.ome.tif`.
