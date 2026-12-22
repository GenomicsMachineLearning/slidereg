# The workflow

One workflow registers a Xenium run to a second image of the same section (H&E or CODEX) and exports the result:

```
affine  ->  coarse B-spline  ->  fine B-spline  ->  cell refinement
\_______________ register-nuclei _______________/    \_ export-final _/
```

The B-splines are fitted to **nuclei**, not to image intensities, and every step is checked on nuclei the fit never saw.
Xenium is the fixed image; the transform maps Xenium -> target ([conventions](conventions.md)).

| step | what happens | detail |
|---|---|---|
| affine | the 8 flips / rotations are tried, then an affine and a full-resolution sub-pixel shift | [registration.md](registration.md) |
| coarse B-spline | smooth B-spline fitted to nucleus offsets (H&E: patch offsets around anchor nuclei, spacing chosen by blocked cross-validation; CODEX: per-nucleus vectors, 100 um) | [registration.md](registration.md) |
| fine B-spline | 20 um (H&E) / 30 um (CODEX) B-spline fitted to per-nucleus vectors, checked on held-out nuclei; output `stage2/` | [registration.md](registration.md) |
| cell refinement | per-cell shifts (frozen gates, null control) with a topology-constrained mask relaxation; then masks, polygons, transcripts, cell table with QC, (CODEX) protein, window QC, ROI figures, one `.zarr.tar.gz` per slide and per sample, `REPORT.html` | [cell-anchor.md](cell-anchor.md), [final-export.md](final-export.md) |

## Commands

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving TARGET --out reg [options]
slidereg export-final    --xenium XENIUM_DIR --target TARGET --stage2 reg/stage2 --out final --slide slide1 [options]
```

Every option is in the [CLI reference](cli.md); runnable scripts are in [`examples/`](../examples).

## What varies

The path is the same for every slide. Only the two ends differ.

**At the start: the target and its samples**

| | H&E | CODEX |
|---|---|---|
| target | colour image (give `--moving-px-um` when the file has none, `--target-px-um` in the export) | fluorescence `.qptiff` (DAPI vs DAPI) |
| one sample on the slide | `register-nuclei ... --out reg` (the whole slide is one sample) | same |
| several samples on the slide | add `--geojson samples.geojson`: one affine per sample polygon, stitched | not needed |
| samples in the export | `--samples-geojson samples.geojson`: a `sample_id` per cell and one archive per polygon (one polygon = no split) | same |

No sample polygons yet? [mapping.md](mapping.md) makes them from the morphology image and names them with a mapping file
(`--mapping`).

The modality is taken from the target (colour image = H&E, fluorescence = CODEX); `--modality` overrides it.

**At the end: signal aggregation**

H&E: the target image is stored unchanged. CODEX: `export-final` also aggregates every channel per nucleus, cell and
cytoplasm on the final masks (mean, sum, median, pixel count), keeps the same table on the stage-2 masks as QC, and adds
`tables/codex_protein`.

## Examples

```bash
# H&E with several samples
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 --geojson samples.geojson --out reg
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 reg/stage2 \
    --samples-geojson samples.geojson --out final --slide slide1

# CODEX, one sample
slidereg register-nuclei --fixed XENIUM_DIR --moving codex.qptiff --out reg
slidereg export-final --xenium XENIUM_DIR --target codex.qptiff --stage2 reg/stage2 --out final --slide slide1
```

![H&E: per-cell refinement ROIs](figures/he_cell_refinement_rois.jpg)

The other QC pictures of a run (nucleus overlay per sample, cell outlines, window shift) are explained in [qc.md](qc.md).

![CODEX: per-cell refinement ROIs](figures/codex_cell_refinement_rois.jpg)

## Reading the result

```bash
slidereg unpack final/slide1.zarr.tar.gz        # extracts once into $TMPDIR and prints the path
slidereg qc-images --help                       # cell-level QC pictures for a transform and sample polygons
slidereg export-explorer final/slide1.zarr.tar.gz --out explorer/slide1   # open in Xenium Explorer (docs/explorer.md)
```

Check every slide's `REPORT.html` (see [qc.md](qc.md) for how to read each picture): the null-control verdict, the shifted and reverted cells, the transcripts outside their
final mask and the window QC are there. Output layout and cell-table columns: [final-export.md](final-export.md).
