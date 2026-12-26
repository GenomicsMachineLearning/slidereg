# Command line

*Written by `docs/reference.py` from the program itself; do not edit.*

`slidereg <command> -h` shows the same text. `slidereg -v <command>` adds debug logging and the full traceback of an error.
Progress goes to standard error. Every command prints a JSON summary to standard output, except `unpack`, `presets` and
`example-data`. The exit code is 0 on success, 1 after an error and 2 for a wrong command line.

## Registration

### `register`

Register any number of images of one tissue at once; you only choose which one is fixed. OUT/transforms/&lt;name> maps the fixed image onto each other image, OUT/registration.json lists everything, OUT/qc holds the check of every image.

```text
slidereg register [--workers N] [--image NAME=PATH [NAME=PATH ...]] [--fixed NAME] [--out OUT]
    [--px-um NAME=UM [NAME=UM ...]] [--channel NAME=CHANNEL [NAME=CHANNEL ...]]
    [--kind NAME=KIND [NAME=KIND ...]] [--config CONFIG] [--samples GEOJSON]
    [--mapping MAPPING] [--allow-unverified] [--nuclei NUCLEI] [--cache-dir CACHE_DIR]
```

| argument | |
|---|---|
| `--image NAME=PATH ...` | the images, each with a short name: xenium=/data/run1 he=/data/he.tif codex=/data/scan.qptiff |
| `--fixed NAME` | the image that stays as it is; all others are moved onto it |
| `--out OUT` | output folder; run again with a new --image, or another --fixed, to go on in it |
| `--px-um NAME=UM ...` | pixel size of an image whose file has none: he=0.25 |
| `--channel NAME=CHANNEL ...` | registration channel of an image (default: its nuclear stain): codex=DAPI-01 |
| `--kind NAME=KIND ...` | xenium, qptiff or tiff, when the path does not tell |
| `--config CONFIG` | YAML file with the same settings (images, fixed, out, samples, ...); options given here win |
| `--samples GEOJSON` | sample polygons in pixels of the Xenium run (without one: of the fixed image): one affine per sample, for slides whose pieces moved separately |
| `--mapping MAPPING` | CSV with the columns piece and sample_id: names the polygons of --samples by sample |
| `--allow-unverified` | accept a --mapping with rows marked 'check' that nobody has verified |
| `--nuclei NUCLEI` | nucleus outlines of the fixed image when there is no Xenium run: a folder from segment-nuclei, a GeoJSON (QuPath) or a label TIFF (Cellpose, StarDist); default: they are segmented |
| `--cache-dir CACHE_DIR` | where the reduced pyramid of a huge single-level TIFF is kept (default: in OUT) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `register-nuclei`

Register one moving image onto one fixed image, usually an H&E or CODEX image onto a Xenium run: affine (with orientation search) -> B-spline -> fine B-spline, both fitted to nuclei and checked on held-out nuclei; OUT/stage2 is the input of export-final.

```text
slidereg register-nuclei [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
    [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving MOVING
    [--moving-kind {xenium,qptiff,tiff}] [--moving-channel MOVING_CHANNEL]
    [--moving-px-um MOVING_PX_UM] --out OUT [--geojson GEOJSON] [--mapping MAPPING]
    [--allow-unverified] [--no-crop] [--in-px-um IN_PX_UM] [--nuclei NUCLEI]
    [--modality {he,codex}] [--affine-dir AFFINE_DIR] [--cache-dir CACHE_DIR] [--no-stage2]
    [--anchor-um ANCHOR_UM] [--patch-um PATCH_UM] [--ncc-floor NCC_FLOOR]
    [--holdout-frac HOLDOUT_FRAC] [--k-folds K_FOLDS] [--refit-all]
    [--qc-max-nuclei QC_MAX_NUCLEI] [--no-matcher-diagnostic]
```

| argument | |
|---|---|
| `--fixed FIXED` | **required** fixed image: Xenium output folder, .qptiff, or any TIFF/OME-TIFF/SVS |
| `--fixed-kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--fixed-channel FIXED_CHANNEL` | registration channel: a name or index, or hematoxylin\|gray_inv\|gray for RGB (default: the nuclear stain) |
| `--fixed-px-um FIXED_PX_UM` | pixel size (um/px) when the file has none (most H&E TIFFs) |
| `--moving MOVING` | **required** moving image: Xenium output folder, .qptiff, or any TIFF/OME-TIFF/SVS |
| `--moving-kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--moving-channel MOVING_CHANNEL` | registration channel: a name or index, or hematoxylin\|gray_inv\|gray for RGB (default: the nuclear stain) |
| `--moving-px-um MOVING_PX_UM` | pixel size (um/px) when the file has none (most H&E TIFFs) |
| `--out OUT` | **required** output folder; OUT/stage2 is the transform that export-final takes |
| `--geojson GEOJSON` | sample polygons in pixels of the fixed image: one affine per sample, then stitched (optional) |
| `--mapping MAPPING` | CSV with the columns piece and sample_id: names the polygons of --geojson by sample |
| `--allow-unverified` | accept a --mapping with rows marked 'check' that nobody has verified |
| `--no-crop` | ignore --geojson: the whole slide is one sample |
| `--in-px-um IN_PX_UM` | um per unit of the polygon coordinates (default: a pixel of the fixed image) |
| `--nuclei NUCLEI` | folder with the nucleus outlines of a fixed image that is no Xenium run (segment-nuclei) |
| `--modality he\|codex` | the recipe: he for hematoxylin against DAPI, codex for the same kind of nuclear stain in both images (default: from the images) |
| `--affine-dir AFFINE_DIR` | reuse the output folder of an earlier affine step |
| `--cache-dir CACHE_DIR` | where the reduced pyramid of a huge single-level TIFF is kept (default: in OUT) |
| `--no-stage2` | skip the fine B-spline (default: run it; export-final uses its result) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

*Settings of the he recipe*

| argument | |
|---|---|
| `--anchor-um ANCHOR_UM` | one nucleus-centred patch per square of this size (default 20) |
| `--patch-um PATCH_UM` | size of these patches (default 40) |
| `--ncc-floor NCC_FLOOR` | reliability: NCC after the measured shift (default 0.5) |
| `--holdout-frac HOLDOUT_FRAC` | fraction of 120 um blocks never used for fitting (default 0.1) |
| `--k-folds K_FOLDS` | folds of the cross-validation (default 4) |
| `--refit-all` | deliver a fit that also uses the permanent holdout |
| `--qc-max-nuclei QC_MAX_NUCLEI` | nuclei measured for the held-out QC (default 100000) |
| `--no-matcher-diagnostic` | skip the second, template-matching check in the QC table |

### `segment-nuclei`

Nucleus outlines of an image, in the layout of a Xenium run, for a registration without one; or convert the outlines of another program.

```text
slidereg segment-nuclei [--workers N] --out OUT [--channel CHANNEL] [--px-um PX_UM]
    [--kind {xenium,qptiff,tiff}] [--outlines OUTLINES] [--diameter-um DIAMETER_UM]
    [--figure FIGURE] image
```

| argument | |
|---|---|
| `image` | any TIFF/OME-TIFF/SVS or .qptiff |
| `--out OUT` | **required** folder for nucleus_boundaries.parquet and cells.parquet |
| `--channel CHANNEL` | nuclear channel (default: hematoxylin, or the channel named like a nuclear stain) |
| `--px-um PX_UM` | pixel size (um/px) when the file has none |
| `--kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--outlines OUTLINES` | take the nuclei from this file instead: a GeoJSON or a label TIFF, in full-resolution pixels of the image |
| `--diameter-um DIAMETER_UM` | typical nucleus diameter in the section (default 5): smaller splits dense nuclei better, larger keeps big ones in one piece |
| `--figure FIGURE` | also write a PNG with the outlines in a few windows |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `qc-images`

Pictures of a registration at the scale of single cells: a nuclei overlay per sample, and Xenium cell outlines on both images; plus the remaining shift per sample.

```text
slidereg qc-images [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
    [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving MOVING
    [--moving-kind {xenium,qptiff,tiff}] [--moving-channel MOVING_CHANNEL]
    [--moving-px-um MOVING_PX_UM] --transform TRANSFORM [--nuclei NUCLEI] --geojson GEOJSON
    [--mapping MAPPING] [--allow-unverified] --out-dir OUT_DIR [--size-um SIZE_UM]
    [--n-outline-panels N_OUTLINE_PANELS] [--n-qc N_QC] [--cases [CASES ...]]
    [--in-px-um IN_PX_UM] [--seed SEED]
```

| argument | |
|---|---|
| `--fixed FIXED` | **required** fixed image: Xenium output folder, .qptiff, or any TIFF/OME-TIFF/SVS |
| `--fixed-kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--fixed-channel FIXED_CHANNEL` | registration channel: a name or index, or hematoxylin\|gray_inv\|gray for RGB (default: the nuclear stain) |
| `--fixed-px-um FIXED_PX_UM` | pixel size (um/px) when the file has none (most H&E TIFFs) |
| `--moving MOVING` | **required** moving image: Xenium output folder, .qptiff, or any TIFF/OME-TIFF/SVS |
| `--moving-kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--moving-channel MOVING_CHANNEL` | registration channel: a name or index, or hematoxylin\|gray_inv\|gray for RGB (default: the nuclear stain) |
| `--moving-px-um MOVING_PX_UM` | pixel size (um/px) when the file has none (most H&E TIFFs) |
| `--transform TRANSFORM` | **required** output folder of a registration (e.g. OUT/stage2) |
| `--nuclei NUCLEI` | folder with the nucleus outlines of a fixed image that is no Xenium run (OUT/nuclei of register) |
| `--geojson GEOJSON` | **required** sample polygons (one overlay per polygon) |
| `--mapping MAPPING` | CSV with the columns piece and sample_id: names the polygons of --geojson by sample |
| `--allow-unverified` | accept a --mapping with rows marked 'check' that nobody has verified |
| `--out-dir OUT_DIR` | **required** folder for the two pictures and qc_by_case.csv |
| `--size-um SIZE_UM` | width of a window (um) (default 120.0) |
| `--n-outline-panels N_OUTLINE_PANELS` | number of windows with cell outlines (default 6) |
| `--n-qc N_QC` | windows for the per-sample medians used in titles and ranking (default 1000) |
| `--cases [CASES ...]` | samples for the outline panels (default: the worst and the best) |
| `--in-px-um IN_PX_UM` | um per unit of the polygon coordinates (default: a pixel of the fixed image) |
| `--seed SEED` | another number draws other random windows (default 0) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

## Export

### `export-final`

The registered export of one slide on the pixel grid of the target image: cell and nucleus masks, polygons, transcripts, counts, protein, the images, QC, figures and a report, as one SpatialData archive per slide and per sample.

```text
slidereg export-final [--workers N] [--registration DIR] [--target TARGET]
    [--images [NAME ...]] [--xenium XENIUM] [--stage2 STAGE2]
    [--target-kind {xenium,qptiff,tiff}] [--target-px-um TARGET_PX_UM]
    [--target-channel TARGET_CHANNEL] [--target-name TARGET_NAME] [--anchor ANCHOR]
    [--canonical CANONICAL] --out OUT [--slide SLIDE] [--xenium-stains [NAME ...]]
    [--no-cell-refinement] [--r-gap-um R_GAP_UM] [--r-allow-um R_ALLOW_UM]
    [--null-ratio-min NULL_RATIO_MIN] [--area-flag AREA_FLAG]
    [--contrast-fail-quantile CONTRAST_FAIL_QUANTILE] [--samples-geojson SAMPLES_GEOJSON]
    [--mapping MAPPING] [--allow-unverified] [--in-px-um IN_PX_UM] [--margin-um MARGIN_UM]
    [--no-archive]
```

| argument | |
|---|---|
| `--out OUT` | **required** output folder; an interrupted export continues in it |
| `--slide SLIDE` | name of the archive: OUT/&lt;slide>.zarr.tar.gz (default slide) |
| `--xenium-stains [NAME ...]` | also move the staining images of the Xenium run (cell boundary, RNA and protein stains) onto the target, and measure them per cell: all of them, or the channels named here |
| `--no-cell-refinement` | no per-cell shifts: cells stay where the registration puts them |
| `--r-gap-um R_GAP_UM` | fill gaps next to a moved cell up to this distance (default 1.0) |
| `--r-allow-um R_ALLOW_UM` | largest distance at which a boundary may be repaired (default 1.0) |
| `--null-ratio-min NULL_RATIO_MIN` | per-cell shifts are used only if they pass the contrast gate this many times as often as randomly rotated ones (default 2.0) |
| `--area-flag AREA_FLAG` | flag \|final / stage-2 area - 1\| above this (default 0.2) |
| `--contrast-fail-quantile CONTRAST_FAIL_QUANTILE` | cells whose final nucleus-outline contrast is in this lowest fraction of all cells fail QC (default 0.05) |
| `--samples-geojson SAMPLES_GEOJSON` | sample polygons: one &lt;slide>__&lt;sample>.zarr.tar.gz per sample |
| `--mapping MAPPING` | CSV with the columns piece and sample_id: names the polygons of --samples-geojson by sample |
| `--allow-unverified` | accept a --mapping with rows marked 'check' that nobody has verified |
| `--in-px-um IN_PX_UM` | um per unit of the polygon coordinates (default: what the registration used, else 0.2125 = Xenium pixels) |
| `--margin-um MARGIN_UM` | margin around each sample polygon (target um) (default 100.0) |
| `--no-archive` | keep the whole-slide zarr as a folder |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

*Input: the output of `register`, or the files one by one*

| argument | |
|---|---|
| `--registration DIR` | output folder of `register`: Xenium run, target, transform, sample polygons and further images are taken from it |
| `--target TARGET` | with --registration: the name of the image to write everything on (default: the fixed one). Else: the target image, kept unchanged |
| `--images [NAME ...]` | with --registration: further images to move onto the target (default: all; none after the option: no further image) |
| `--xenium XENIUM` | Xenium output folder |
| `--stage2 STAGE2` | folder of the transform (OUT/stage2 of register-nuclei) |
| `--target-kind xenium\|qptiff\|tiff` | override the kind inferred from the path |
| `--target-px-um TARGET_PX_UM` | target pixel size when the file has none (H&E) |
| `--target-channel TARGET_CHANNEL` | nuclear channel of the target (default: hematoxylin, or the channel named like a nuclear stain) |
| `--target-name TARGET_NAME` | names the table with the target's protein, &lt;name>_protein (default: codex) |
| `--anchor ANCHOR` | cell-anchor output made on that transform (default: run it into OUT/cell_anchor) |
| `--canonical CANONICAL` | Xenium masks of an earlier export of the same run (default: built into OUT/work/canonical) |

### `export-images`

Write every registered image on the pixel grid of the fixed one, as pyramidal OME-TIFFs that overlay in QuPath, napari or the Xenium Explorer.

```text
slidereg export-images [--workers N] --out OUT [--images NAME [NAME ...]] [--onto NAME]
    [--channels CHANNEL [CHANNEL ...]] [--downsample DOWNSAMPLE] registration
```

| argument | |
|---|---|
| `registration` | output folder of `register` |
| `--out OUT` | **required** folder for the files &lt;name>_on_&lt;fixed>.ome.tif |
| `--images NAME ...` | which images (default: all but the fixed one) |
| `--onto NAME` | use the grid of this image instead of the fixed one |
| `--channels CHANNEL ...` | only these channels of the multichannel images |
| `--downsample DOWNSAMPLE` | write on a grid this many times coarser (default 1: the same pixels) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `export-explorer`

Xenium Explorer folder from an export-final archive: every fluorescence channel in the morphology image, the H&E on the same grid (no alignment file), cell polygons, counts, transcripts and cell groupings.

```text
slidereg export-explorer [--workers N] --out OUT [--cells {final,stage2}]
    [--annotation ANNOTATION] [--groupings [GROUPINGS ...]] [--run-name RUN_NAME]
    [--no-transcripts] source
```

| argument | |
|---|---|
| `source` | &lt;slide>.zarr.tar.gz or a sample archive from export-final (or an unpacked .zarr) |
| `--out OUT` | **required** Explorer folder to write (open OUT/experiment.xenium) |
| `--cells final\|stage2` | cell polygons and transcript positions after cell refinement (final) or as registered (stage2) (default final) |
| `--annotation ANNOTATION` | CSV with a cell_id column; every other column becomes a cell grouping |
| `--groupings [GROUPINGS ...]` | cell-table columns shown as groupings when they have more than one value (default sample_id qc_contrast_status) |
| `--run-name RUN_NAME` | name shown in the Explorer (default: slide__sample) |
| `--no-transcripts` | skip transcripts.zarr.zip (faster, smaller) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

## Tissue pieces

### `segment-tissues`

Outline and number the tissue pieces of one Xenium morphology TIFF as GeoJSON polygons, for review in Xenium Explorer.

```text
slidereg segment-tissues [--workers N] [--out OUT] [--margin-um MARGIN_UM]
    [--min-area-um2 MIN_AREA_UM2] [--max-hole-um2 MAX_HOLE_UM2] [--threshold THRESHOLD]
    [--figure FIGURE] tiff
```

| argument | |
|---|---|
| `tiff` | morphology TIFF or OME-TIFF (2D or z-stack); only this file is read |
| `--out OUT` | GeoJSON to write (default tissues.geojson) |
| `--margin-um MARGIN_UM` | margin around the tissue (default 20.0) |
| `--min-area-um2 MIN_AREA_UM2` | smaller fragments join the piece within 20 um of them, or are ignored (default 250000.0) |
| `--max-hole-um2 MAX_HOLE_UM2` | fill internal gaps up to this size (default 250000.0) |
| `--threshold THRESHOLD` | tissue threshold in image counts (default: from the background) |
| `--figure FIGURE` | also write a PNG of the slide with the numbered outlines |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `edit-tissues`

Correct a tissues.geojson: cut a polygon that holds N tissues, merge polygons.

```text
slidereg edit-tissues [--workers N] [--tiff TIFF] [--split ID=N [ID=N ...]]
    [--merge ID,ID [ID,ID ...]] [--out OUT] [--min-area-um2 MIN_AREA_UM2] [--figure FIGURE]
    [--keep-ids] geojson
```

| argument | |
|---|---|
| `geojson` | output of segment-tissues, or of an earlier edit-tissues |
| `--tiff TIFF` | the morphology TIFF (needed for --split) |
| `--split ID=N ...` | piece and number of tissues in it: 003=2 |
| `--merge ID,ID ...` | pieces to merge, one group each: 010,011 |
| `--out OUT` | default: &lt;input>_edited.geojson |
| `--min-area-um2 MIN_AREA_UM2` | smallest part a cut may leave (default 250000.0) |
| `--figure FIGURE` | also write a PNG of the slide with the numbered outlines (needs --tiff) |
| `--keep-ids` | do not number all pieces again (parts: 003-1, 003-2) |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `map-tissues`

Sample ids for the tissue pieces: AI readers compare the numbered pieces with a hand drawing and write mapping.csv and a review figure for a person to correct; without --drawing an empty mapping.csv to fill in.

```text
slidereg map-tissues [--workers N] --tiff TIFF [--drawing DRAWING] --out OUT
    [--sample-ids SAMPLE_IDS] [--readers READERS] [--model MODEL] [--no-run] geojson
```

| argument | |
|---|---|
| `geojson` | the corrected tissues.geojson |
| `--tiff TIFF` | **required** the morphology TIFF |
| `--drawing DRAWING` | photo or scan of the hand drawing (png, jpg, tiff) |
| `--out OUT` | **required** folder for mapping.csv, mapping_review.png and the input of the readers |
| `--sample-ids SAMPLE_IDS` | text file with the sample ids expected on the slide, one per line |
| `--readers READERS` | independent AI readings (Claude Code CLI; the images are sent to that service) (default 3) |
| `--model MODEL` | model of the readers (default: that of the Claude Code CLI) |
| `--no-run` | start no reader: write the images and PROMPT.md, and use the answers saved in OUT/readings/\*.json |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

## Utilities

### `example-data`

Write a small made-up slide (a Xenium run, an H&E and a CODEX image of one tissue, each turned and warped differently) to try the other commands on.

```text
slidereg example-data [--size-um SIZE_UM] out
```

| argument | |
|---|---|
| `out` | new folder |
| `--size-um SIZE_UM` | width and height of the slide (default 700: about 900 cells) |

### `unpack`

Extract a .zarr.tar.gz into $TMPDIR (or reuse it) and print the path.

```text
slidereg unpack [--workers N] [--tmpdir TMPDIR] [--clear] [archive]
```

| argument | |
|---|---|
| `archive` | the .zarr.tar.gz |
| `--tmpdir TMPDIR` | extract here instead (default: $TMPDIR) |
| `--clear` | remove all extracted copies instead |
| `--workers N` | threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's thread count and the thread pools. |

### `presets`

List the recipes of the affine step, or show one.

```text
slidereg presets [name]
```

| argument | |
|---|---|
| `name` | show the settings of this recipe |
