> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use the H&E workflow in docs/tutorial.md instead. Kept for reference.

# Registering an H&E image to Xenium

This page walks through the whole workflow for a slide that was run on Xenium and then stained with
H&E, using a real example: a skin slide with 20 tissue sections (one per case). You will end up with

- the Xenium **cell outlines on the H&E** (with the Xenium cell IDs),
- your **sample/case polygons** (a GeoJSON file) moved from Xenium onto the H&E,
- the **H&E image redrawn in Xenium coordinates** (an OME-TIFF),
- a table saying **which case every cell belongs to**, and
- quality-control numbers and a picture to check it.

If registration is new to you, read [Concepts](../concepts.md) first. For several slides at once and one archive per sample,
see the [batch tutorial](tutorial-batch.md); measured times and accuracy on six slides are in [Performance](performance.md).

> **Status.** The `he_dapi` preset is **experimental**. On this slide it worked well (see
> [How good is it?](#how-good-is-it)), but it has been validated on one slide only. Always look at the
> overlay and the per-case table for your own data.

## What you need

| input | example |
|---|---|
| Xenium output folder | `.../output-XETG00632__0104063__SLIDE__...` |
| H&E image (a single big TIFF) | `.../slideA/T-Skin_ST-slideA-bigtiff.tif` |
| H&E pixel size in µm | `0.25` (the file does not store it; ask whoever scanned it) |
| sample polygons (optional) | `SCOPE_Run3_Slide1_SampleCoordinates.geojson` |

The H&E file here is an uncompressed 18.6 GB image with no lower-resolution copies. `slidereg` builds
reduced copies once (about a minute) and keeps them in a `cache/` folder.

```bash
X=/path/to/xenium_output_folder
H=/path/to/he.tif
G=/path/to/SampleCoordinates.geojson          # polygons drawn on the Xenium image
OUT=HE_slideA
```

## Step 1: register (about 11 minutes on a whole slide, after the one-off cache)

If your slide has several separate samples and you have a polygon for each (as here), register **each sample
separately**; this is the recommended route and is explained in [Registering each sample
separately](per-sample.md):

```bash
slidereg register-samples --fixed $X --moving $H --moving-px-um 0.25 --geojson $G \
                          --preset he_dapi --out $OUT/registration --cache-dir $OUT/cache
```

In short: a whole-slide similarity → affine finds where each sample is (this includes the **silhouette
pre-alignment**, which matches tissue outlines so that a slide of many similar-looking sections cannot lock
onto the wrong pairing: without it the first attempt on this slide was **2.3 mm off**); each sample is cropped
from both images (the H&E pre-warped onto the Xenium grid, both blanked outside the polygon) and registered with
affine → B-spline, several samples at a time; each sample's result is kept only if it beats the whole-slide
transform on an independent nucleus check; the results are stitched into one transform; and finally a **local
refinement measured on nuclei** at full resolution (smoothing chosen by cross-validation) is applied. The
hematoxylin (nuclear) stain of the H&E plays the role of DAPI, and an H&E scan without lower-resolution copies
is reduced once into `cache/` (about a minute).

For a slide that is a single piece of tissue, or when you have no polygons, use the whole-slide registration
(about 10 minutes): `slidereg register --fixed $X --moving $H --moving-px-um 0.25 --preset he_dapi --out
$OUT/registration --cache-dir $OUT/cache` (same pre-alignment and local refinement, one B-spline for the whole
slide).

You will see a line like `prealign: orientation (False, 0), translation (1520, 1820) um, score 0.41, peak ratio
2.18`. The **peak ratio** says how clear the match is: above about 1.3 is unambiguous. A warning (`translation
peak is ambiguous`) means the silhouettes alone are not decisive; check the overlay carefully.

The transform is written to `$OUT/registration/` (see [Conventions](../conventions.md)). Note that `field.npz` is
the transform; the elastix text files describe only the whole-slide affine stage.

## Step 2: look at it, then measure it

```bash
slidereg overlay --fixed $X --moving $H --moving-px-um 0.25 --transform $OUT/registration \
                 --out $OUT/results/overlay.png --seed 1
slidereg qc --fixed $X --moving $H --moving-px-um 0.25 --transform $OUT/registration \
            --n 1500 --cases $G --out $OUT/results/fine_qc.csv
```

`overlay` writes a 100 µm crop with Xenium nuclei in green and H&E nuclei in magenta (white =
agreement). `qc` measures the remaining error in 1500 random 60 µm windows and, with `--cases`, also
**per sample polygon** (`qc_by_case.csv`), so you can see whether one section is worse than the
others. See [Quality control](../qc.md).

## Step 3: move your sample polygons onto the H&E

```bash
slidereg apply geojson --transform $OUT/registration --input $G \
                       --output $OUT/results/SampleCoordinates_on_HE.geojson --xenium $X
```

- The input coordinates are **Xenium image pixels** (0.2125 µm per pixel, which is how QuPath
  annotations on the Xenium image are stored). The output is in **H&E pixels**, which is what QuPath
  expects when you open the H&E.
- All properties (name, classification, colour, `objectType`), the feature order and the `plane` key are
  kept unchanged.
- Long straight edges are cut into pieces of at most 50 µm before moving, because the registration
  bends the image slightly and a long edge should follow that bend (`--max-edge-um 0` turns this off).
- With `--xenium`, the tool reports **how many of the Xenium cells fall inside your polygons** (here
  99.9%). If that number is low when the polygons should cover the tissue, the unit is wrong: check
  `--in-unit` and `--in-px-um`.

If your polygons are in µm instead, use `--in-unit um`. Use `--to um` to get H&E coordinates in µm.

## Step 4: cell outlines with Xenium cell IDs, and which case each cell is in

```bash
slidereg apply polygons --transform $OUT/registration --input $X \
                        --output $OUT/results/cells_on_HE_px.parquet
slidereg cases --xenium $X --geojson $G --output $OUT/results/cell_case_assignment.parquet
```

`cells_on_HE_px.parquet` has one row per Xenium cell: **`cell_id`** (the Xenium cell ID, e.g.
`aaaabkpf-1`), the outline in **H&E pixels** (`geometry`), and the cell centre in H&E pixels
(`x_px`, `y_px`). Open it with `geopandas.read_parquet(...)`. Add `--to um` for micrometres.

`cell_case_assignment.parquet` has two columns, `cell_id` and `case` (the polygon's `name`; empty for
cells outside every polygon). Join it to your cell table on `cell_id` to split the experiment by
sample. A cell is assigned by its centre.

## Step 5: the H&E redrawn in Xenium coordinates

```bash
slidereg apply tiff --transform $OUT/registration --moving $H --moving-px-um 0.25 \
                    --output $OUT/results/HE_in_Xenium_coordinates.ome.tif
```

This makes an H&E image on the **same pixel grid as the Xenium image** (0.2125 µm per pixel by
default), so pixel (i, j) of the H&E file covers the same place as pixel (i, j) of the Xenium
morphology image, and you can overlay them in QuPath or Xenium Explorer.

- Format: tiled, **pyramidal OME-TIFF** (opens fast in viewers), JPEG compression at quality 90 for
  colour images. Use `--lossless` for exact pixel values (much larger), `--quality` to change the JPEG
  quality, `--out-px-um` to choose another pixel size, `--no-pyramid` for a single level.
- It is built in `$TMPDIR` and only the finished file is written to the output folder, so a crashed
  run leaves no half-written image.
- The same command works for multichannel images (e.g. CODEX): channels are written losslessly with
  their names.

For a coarser, smaller image, give a larger pixel size, e.g. `--out-px-um 1`.

## Zarr outputs are `.zarr.tar.gz`

A zarr is a folder with thousands of small files, which is slow on shared storage. `apply image` and
`apply labels` therefore build the zarr in `$TMPDIR`, pack it into a single **`.zarr.tar.gz`**, copy
only that file to the output folder, and delete the temporary copy:

```bash
slidereg apply image --transform $OUT/registration --moving $H --moving-px-um 0.25 \
                     --out-px-um 2 --output $OUT/results/HE_2um.zarr
# writes HE_2um.zarr.tar.gz  (add --no-tar to write a plain .zarr folder instead)
```

To read one back from Python (it first looks for an already-extracted copy in `$TMPDIR` and reuses
it; otherwise it extracts the archive there):

```python
import slidereg as sr
with sr.open_zarr_targz("HE_2um.zarr.tar.gz") as z:
    window = z.zarr[:, 1000:2000, 1000:2000]       # a normal zarr array
    print(z.attrs["channel_names"], z.reused)
sr.clear_zarr_cache()                              # delete all extracted copies in $TMPDIR
```

An archive can only be read after it is extracted, so the first open of a big file takes time; later
opens are immediate. On the command line, `slidereg unpack file.zarr.tar.gz` prints the extracted
folder (and `--clear` removes the extracted copies).

## Step 6: an overview picture

```bash
slidereg figure --fixed $X --moving $H --moving-px-um 0.25 --transform $OUT/registration \
                --geojson $G --out $OUT/results/qc_figure.png
```

A two-panel PNG: on the left the **Xenium DAPI thumbnail** with your polygons and the cells (coloured by
case); on the right the **H&E thumbnail** with the same polygons and cells moved through the
registration. If it worked, the polygons hug the same sections in both panels and each coloured cell
cloud sits on its own tissue section.

## Step 7: cell-level QC pictures

```bash
slidereg qc-images --fixed $X --moving $H --moving-px-um 0.25 --transform $OUT/registration \
                   --geojson $G --out-dir $OUT/results
```

- `qc_nuclei_by_case.png`: one 120 µm window per case, Xenium DAPI green and H&E hematoxylin magenta
  (white = aligned). Each title gives **this window's** remaining shift and the **case median** from a
  1000-window QC, because one window can be unrepresentative. On the example slide 19 of the 20
  windows show white nuclei with thin colour rims. The 20th (`Case_93_1`, 24 µm in that window, case
  median 0.56 µm) sits at the edge of its section, where the H&E's dense edge band lies 10–20 µm away
  from the Xenium nuclei: a **real local offset at the tissue edge** (look at it with
  `slidereg overlay --x-um 2591 --y-um 16598 --size-um 400`).
- `qc_cell_outlines_on_HE.png`: the Xenium cell outlines drawn on the H&E next to the same outlines on
  the DAPI, for the best and worst cases (ranked by their per-case median, not by a single window). The outlines enclose the same nuclei in both panels.

## How good is it?

Two kinds of numbers are given, because they answer different questions. Both come from 60 µm windows at full
resolution on the example slide (20 skin sections, a 23 × 11.5 mm Xenium area, DAPI versus H&E).

**1. Spatially held-out windows (the conservative estimate).** The local correction is fitted using only half of the
grid windows (a checkerboard) and scored on the other half, which is at least 20 µm away from every window it was
fitted on.

| | whole-slide registration | **per-sample registration (final)** |
|---|---|---|
| before the local step: median / p90 | 0.63 / 1.64 µm | **0.26 / 0.74 µm** |
| before the local step: windows > 1 µm / > 2 µm | 26% / 7.0% | **7.4% / 5.0%** |
| after the local step: median / p90 | 0.25 / 1.09 µm | **0.14 / 0.60 µm** |
| after the local step: windows > 1 µm / > 2 µm | 11% / 5.5% | **6.9% / 5.0%** |

(The local step uses half the data here, so a fit on all windows does somewhat better between windows.) For the final
per-sample run the cross-validation found no gain from a second iteration, so one was used in this test.

**2. Random windows (the same measurement the local correction was fitted with, so optimistic).** 1500 random windows
overlap the grid windows whose shift the correction was fitted to cancel, so this flatters the result.

| | earlier version* | whole-slide | **per-sample (final)** |
|---|---|---|---|
| median remaining error | 0.71 µm | 0.136 µm | **0.095 µm** |
| 90th percentile | 1.7 µm | 0.32 µm | **0.23 µm** |
| windows off by more than 1 µm / 2 µm | 33% / 7% | 2.5% / 1.7% | **2.2% / 1.7%** |

\* 1.7 µm per pixel registration without the local step (an early version of the preset).

**3. An independent check that does not use phase correlation.** For random Xenium *nucleus outlines* moved onto the
H&E, the hematoxylin signal inside the outline minus a ring just outside it (divided by the local spread) is clearly
positive when the outline sits on the nucleus.

| registration (3000 nuclei) | median contrast |
|---|---|
| 1.7 µm per pixel, no local step (early version) | 1.14 |
| 0.85 µm per pixel, whole slide, no local step | 1.20 |
| whole-slide registration + local step | 1.35 |
| **per-sample registration + local step (final)** | **1.37** |

Per sample the gain over whole-slide is small on this independent check (+0.02) and per-sample is better in about
12 of the 20 cases; its clearer advantage is in the bulk of the held-out windows (fewer windows over 1 µm, a lower
median and p90). Shifting a transform by 1, 2 and 4 µm lowers this contrast to 1.16, 0.73 and −0.08, so the score is
sensitive to the alignment. Run it with `slidereg qc ... --nuclear-contrast 3000`.

**What the local step cannot do.** It measures the remaining shift in windows and corrects it smoothly, so it leaves
uncorrected (a) places where a window's shift is larger than `clip_um` (default 6 µm; such a window is treated as a
content mismatch and ignored), and (b) places with little reliable evidence (windows whose two images correlate less than
`ncc_floor`, default 0.3). Where nothing is measured, the correction fades to zero. It therefore cannot promise that every
nucleus is registered well.

**The tail, honestly.** About 5% of held-out windows (1.7% of the random ones) remain more than 2 µm off, and no
strategy tried removed them: the B-spline grid, the registration resolution, autotune, the local step, per-sample
registration, weighting the local step by the correct correlation, or a larger clip all left it where it was. What
those windows are is only partly known. The correlation of a window *as registered* (`ncc`) is low for any misaligned
window, so it cannot tell "misaligned" from "nothing to measure". Measured **after applying each window's own measured
shift** (`ncc_aligned`, a column of the QC tables), on the first per-sample run: of the 24 random windows over 2 µm the
median is 0.42 (0.85 for good windows), 33% exceed 0.5 (a measurable, real misalignment) and 25% are below 0.3 (nothing
shared to measure); on the full grid 21% of the 494 windows over 2 µm exceed 0.5 and 46% are below 0.3, and of those
over 6 µm only 11% exceed 0.5. So a minority of the tail is measurable misalignment and a large part is not measurable.
The one flagged window we looked at in colour (`Case_93_1`, x = 2591 µm, y = 16598 µm, "25-65 µm") looks well aligned: it
is an artefact of the nuclear signal extraction (the colour-deconvolution hematoxylin channel is dominated by blue-teal
edge debris there; confirmed by the user). Only that one location has been inspected in colour; check others in colour
(`slidereg overlay`) before concluding anything about them.

**Choosing settings from the data.** `slidereg autotune` (two B-spline grids, 250 and 125 µm, at 0.85 µm per pixel, each
scored on 400 nuclei windows) preferred the **coarser 250 µm grid** (global stage: median 0.41 µm vs 0.59 µm) and, after
the local correction, scored a median of 0.095 µm on the same 1500 random windows (vs 0.136 µm for the whole-slide
registration); tails unchanged. One slide, a small gain, and the random-window caveat applies, so the preset keeps the 125 µm
grid. **Enough tuning was done:** the delivered settings are the ones found good; the autotune result is in
`autotune_demo/best` and works with every other command.

## Settings you may want to change

| situation | what to try |
|---|---|
| The H&E pixel size is not 0.25 µm | `--moving-px-um` with the right value. The similarity step also reports the implied scale (on the example it was 1.002, i.e. 0.2505 µm). |
| The slide has only one or two sections | the silhouette pre-alignment is less decisive; check `peak ratio` and the overlay, or try `--no-prealign` |
| The fixed (Xenium) image covers only part of the H&E, or the other way round | `prealign` assumes the fixed image sits mostly inside the moving one; for partial overlaps lower `min_overlap` in Python (`slidereg.prealign.prealign(..., min_overlap=0.3)`) |
| One case is clearly worse in `qc_by_case.csv` | run `slidereg refine-local` with more iterations or a smaller `--win-um`; to choose settings from the data, use `slidereg autotune` (see [Parameters](../parameters.md#8-choosing-settings-automatically-slidereg-autotune)) |
