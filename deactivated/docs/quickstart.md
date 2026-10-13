# Quickstart

The shortest route through one slide, with what you should see at each step. The [tutorial](tutorial.md) explains the
method and shows example figures; [Concepts](concepts.md) explains the terms.

**Before you start** you need `slidereg` installed ([Installation](installation.md)) and two inputs:

- the **Xenium output folder** (the one that contains `experiment.xenium` and `morphology_focus/`),
- the **target image**: the CODEX/PhenoCycler `.qptiff` or the H&E scan of the same section.

Check each path is the real file: a file of only a few KB is an alias/stub, not the image.

## Step 0: set shortcuts

```bash
X=/path/to/output-XETG...          # the Xenium output folder
T=/path/to/slide.qptiff            # the target (CODEX here; for H&E see below)
OUT=run1                           # where results will go (created for you)
```

## Step 1: register

```bash
slidereg register-nuclei --fixed $X --moving $T --out $OUT/registration
```

Xenium is the *fixed* image (the reference) and the target the *moving* one. Four things happen:

1. **Affine**: the 8 ways of rotating / flipping the target are tried and the best kept (the log prints the scores, e.g.
   `op (False, 2)` = turned 180 degrees), then an affine and a full-resolution sub-pixel shift.
2. **B-spline**: every Xenium nucleus is matched to the target's nuclei and a smooth B-spline is fitted to the vectors.
3. **Fine B-spline**: the nuclei are matched again and a finer B-spline (30 um for CODEX, 20 um for H&E) is fitted.
4. **QC** on nuclei the fits never saw (printed at the end and kept in `stage2/stage2.json`).

`$OUT/registration/stage2` holds the final transform; every other command takes it as `--transform`.

## Step 2: look at the result

```bash
slidereg overlay --fixed $X --moving $T --transform $OUT/registration/stage2 --out check.png
```

This cuts out a 100 um window at a random tissue position and paints Xenium's nuclei **green** and the target's
nuclei **magenta**. Where they agree the colours add up to **white**:

- nuclei that are white, with at most a thin coloured edge: aligned,
- nuclei with a clear green copy beside a magenta copy: a visible offset.

Run it several times with `--seed 1`, `--seed 2`, ... (or give `--x-um` and `--y-um`) to look at different parts of the
slide, especially edges and regions you suspect are distorted.

## Step 3: cell refinement and the final export

```bash
slidereg export-final --xenium $X --target $T --stage2 $OUT/registration/stage2 --out $OUT/final_export --slide slide1
```

Per-cell shifts (only if they beat a null control), the relaxed masks, every transcript, the cell table with QC, CODEX
protein per cell, window QC and ROI figures, one `.zarr.tar.gz` for the slide (and one per sample with
`--samples-geojson`), and `REPORT.html`. Open the report first: see [what to check](tutorial.md#4-what-to-check-in-reporthtml).

## H&E instead of CODEX

The same commands; give the H&E pixel size (most H&E files do not store it; ask whoever scanned it) and, if the slide
carries several tissue samples, their polygons:

```bash
slidereg register-nuclei --fixed $X --moving he.tif --moving-px-um 0.25 --geojson samples.geojson --out $OUT/registration
slidereg overlay --fixed $X --moving he.tif --moving-px-um 0.25 --transform $OUT/registration/stage2 \
    --moving-channel hematoxylin --out check_he.png
slidereg export-final --xenium $X --target he.tif --target-px-um 0.25 --stage2 $OUT/registration/stage2 \
    --samples-geojson samples.geojson --out $OUT/final_export --slide slide1
```

The colour image is turned into its hematoxylin (nuclear) stain, which plays the role of DAPI; the affine uses the tissue
silhouettes and one affine per sample polygon.

## Other things you can do with the transform

**Measure it in windows:**

```bash
slidereg qc --fixed $X --moving $T --transform $OUT/registration/stage2
```

prints the median / p90 remaining shift in 800 random 60 um windows ([Quality control](qc.md)).

**Put Xenium cell outlines on the target image** (GeoParquet in target pixels; `--to um` for micrometres):

```bash
slidereg apply polygons --transform $OUT/registration/stage2 --input $X --output cells_on_target.parquet
```

**Redraw target channels on Xenium's pixel grid** (a zarr in Xenium's frame; `--out-px-um` sets the pixel size):

```bash
slidereg apply image --transform $OUT/registration/stage2 --moving $T --channels DAPI CD45 \
                     --output codex_in_xenium.zarr --out-px-um 0.5
```

**Move a label image** (nearest neighbour, ids never blended) or **your own points** (CSV with `x_um`, `y_um`):

```bash
slidereg apply labels --transform $OUT/registration/stage2 --moving cell_labels.tif --moving-px-um 0.5 --output labels.zarr
slidereg apply points --transform $OUT/registration/stage2 --input points.csv --output points_on_target.csv
```

**From Python or other software:**

```python
import slidereg as sr

result = sr.load_result("run1/registration/stage2")
cx, cy = result.to_moving_px(x_um, y_um)       # arrays of Xenium positions (um) -> target pixels
```

```bash
slidereg export --transform $OUT/registration/stage2 --out exports      # ITK .h5 / NIfTI for ITK, SimpleITK, Slicer
```

## Troubleshooting

| what you see | likely cause and what to do |
|---|---|
| the overlay shows unrelated nuclei | the orientation or the affine failed. Look at the orientation scores in the log; run the affine alone with a forced orientation (`slidereg register --preset dapi_affine --orientation 0,2 --out aff ...`; H&E: `--preset he_dapi_affine`) and pass it with `register-nuclei --affine-dir aff`. |
| log says `orientation ... wins by only ...` | two orientations match almost equally well (e.g. symmetrical tissue). Look at the overlay. |
| `pixel size not found in the file; pass pixel_size_um=` | the file has no pixel size. Add `--moving-px-um` (and `--target-px-um` for the export). |
| `not a TIFF file: header=b'book'` | the path points to a small alias/bookmark file, not the image. Find the real file. |
| `channel 'DAPI' not found; available: [...]` | the message lists real channel names; use one with `--fixed-channel` / `--moving-channel`. |
| some windows or tiles far off | normal near tears, folds and edges; the per-sample tables and overlays in `REPORT.html` show where. |
| out of memory / very slow | on a cluster, request CPUs and memory and pass `--workers`; see [Installation](installation.md). |
