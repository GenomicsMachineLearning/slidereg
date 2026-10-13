> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use the tutorial (docs/tutorial.md) instead. Kept for reference.

# Tutorial: from Xenium + H&E slides to one archive per sample

This tutorial takes you from the raw files of **several Xenium slides, each with an H&E scan and hand-drawn sample polygons**, to
**one SpatialData archive per tissue sample** that holds the H&E, the Xenium morphology moved onto it, the cell outlines and the
expression table, all in H&E pixel coordinates. It is the workflow that was run on six real slides (112 samples); the times,
sizes and accuracy you should expect are in [Performance](performance.md). The scripts are in `examples/batch_he/`.

If registration is new to you, read [Concepts](../concepts.md) first. The single-slide version of steps 1 and 2 is explained in
[H&E to Xenium](he-xenium.md) and [Per-sample registration](per-sample.md).

```
Xenium output + H&E scan + sample polygons          (per slide)
        │  step 1  slidereg register-samples   →  <slide>/registration/   (the transform)
        │  step 2  slidereg qc                 →  <slide>/results/fine_qc.csv
        │  step 3  QC pictures                 →  <slide>/results/qc/*.png
        │  step 4  slidereg export-samples     →  <slide>/samples/<slide>__<sample id>.zarr.tar.gz
        ▼  step 5  read them in Python
```

## What you need, per slide

| input | notes |
|---|---|
| Xenium output folder | `.../output-XETG...__<ID>__<region>__...`. The ID (for example `0107026`) is what links it to its H&E |
| H&E scan | any TIFF `tifffile` can read (pyramidal or not). Philips `.tiff` files carry the pixel size in their description (`DICOM_PIXEL_SPACING "0.00025"` = 0.25 µm); other scans may not, then ask whoever scanned it |
| sample polygons | a GeoJSON, one feature per sample, in **Xenium pixels** (QuPath on the Xenium image). **The feature `name` is the sample id** (`Case_88`) and must be unique |

Check the pairing before you start: the H&E file name contains the same ID as the Xenium folder (`..._ID_0107026_...tiff`
↔ `output-...__0107026__SLIDE__...`), and `SLIDE`/`SLIDE` are slide 1/2 of the run (`..._Slide1_...`, `..._Slide2_...`
polygons). The registration will tell you if you got it wrong: a wrong pair gives a pre-alignment *peak ratio* below about 1.3.

Environment (see [Installation](../installation.md)): everything below uses the `slidereg` command and, for step 5, `spatialdata`
(`pip install -e ".[spatialdata]"`, or install `spatialdata`, `anndata` and `scanpy` in the same environment).

## Step 0: try one slide by hand

Before a batch, run one slide and read the log. Set shortcuts:

```bash
X=/path/to/output-XETG00114__0107026__SLIDE__20260703__030701     # the Xenium output folder
H=/path/to/306778-26BR_ID_0107026_PN_3000941_XENIUM__20260730_140538.tiff
G=/path/to/SCOPE_Run4_Slide1_SampleCoordinates.geojson
OUT=HE_slideC
```

## Step 1: register every sample (12 to 20 min per slide, longer if the DAPI file is missing)

```bash
slidereg register-samples --fixed $X --moving $H --moving-px-um 0.25 --geojson $G \
                          --preset he_dapi --out $OUT/registration --cache-dir $OUT/cache
```

What you should see in the log, in order:

| log line | what to check |
|---|---|
| `prealign: orientation (False, 3), translation (1640, 1240) um, score 0.493, peak ratio 2.35` | the H&E was rotated and placed on the Xenium image. **Peak ratio at least about 2** is safe; below about 1.3 it is ambiguous: check the pairing |
| `per-sample registration: 20 samples, 4 at a time x 3 threads` | the samples run in parallel |
| `sample Case_88 done in 49 s: accepted` | every sample reports accepted or `FALLBACK to global (contrast 0.15 vs global 0.67)`. A fallback is not an error: the per-sample step did not beat the whole-slide transform on the independent nucleus check, so the whole-slide transform is kept for that sample. Real slides: 0 to 3 per slide |
| `refine: removed global shift x -0.021 y +0.000 um` | the one global translation |
| `local refinement iteration 1: sigma 60 um, held-out error 0.453 -> 0.276 um` | the correction measured on nuclei; the held-out error should fall and end around 0.2 µm |

If the Xenium DAPI file of `morphology_focus` is missing or empty (it happens), `slidereg` uses the z maximum projection
of `morphology.ome.tif` instead and logs `using the z maximum projection of morphology.ome.tif as DAPI`. Everything still works,
but the local refinement is much slower (54 minutes instead of 6 to 13 in the example, see [Performance](performance.md)).

## Step 2: measure it

```bash
slidereg qc --fixed $X --moving $H --moving-px-um 0.25 --transform $OUT/registration --n 1500 \
            --cases $G --nuclear-contrast 3000 --out $OUT/results/fine_qc.csv
```

It prints overall numbers (median, p90, share of windows over 1 and 2 µm, the nuclear contrast) and a per-sample table, and writes
`fine_qc.csv` (one row per window: position, measured shift, `ncc`). **Read the numbers together with `ncc`**: a window without
signal (ncc < 0.3: acellular stroma, a section edge, a tear) gives a shift of 20 to 40 µm that is noise. See [Quality
control](../qc.md#windows-without-signal). On the example slides: median shift 0.09 to 0.14 µm, p90 0.2 to 0.4 µm.

## Step 3: look at the QC pictures

Numbers can mislead (above); always look. Two scripts draw everything:

```bash
ROOT=$PWD examples/batch_he/qc_plots.sh HE_slideC         # figure + qc-images (standard slidereg pictures)
ROOT=$PWD python examples/batch_he/qc_extra_plots.py HE_slideC   # error map + problem windows
```

(they read `examples/batch_he/slides.tsv`; the slide folder is `$ROOT/<name>/`, as written by the batch scripts below.) Results are
in `<slide>/results/qc/`:

| picture | how to read it |
|---|---|
| `qc_error_map.png` | the slide with every QC window coloured by its residual shift (green is good); **x** marks windows without signal; samples outlined in red are flagged (over 15% of their windows with signal are more than 1 µm off), dashed ones fell back to the whole-slide transform. The bars show the share per sample and the share of empty windows |
| `problem_<case>.png` | for each flagged sample, the worst windows and typical ones, three rows: H&E, the Xenium DAPI moved onto it, and an overlay (green DAPI, magenta H&E, white where they coincide). **White nuclei = aligned.** Collagen or empty glass in the worst windows = a QC artefact; displaced nuclei = a real defect |
| `qc_nuclei_by_case.png` | one nuclei overlay per sample |
| `qc_cell_outlines_on_HE.png` | the Xenium cell outlines drawn on the H&E for the three samples with most windows over 1 µm: they should enclose the nuclei |
| `qc_figure.png` | polygons and cells on both images |

What to do with a flagged sample:

| what the picture shows | meaning | action |
|---|---|---|
| worst windows are collagen / glass / tissue edge, typical windows aligned | measurement artefact | none |
| sample fell back to the whole-slide transform and windows look aligned | the per-sample step was not better; the result is fine | none |
| nuclei displaced by a similar amount over a whole region (for example a lifted section edge, 15 to 25 µm) | a real local defect, not fixable by the registration | exclude cells near that edge, or accept |
| nuclei displaced over most of a sample | the registration failed for it | check the polygon (does it cover the right tissue?), then correct it and rerun the slide (`--only Case_88` registers only that sample and is meant for trying settings, in a separate `--out`) |

## Step 4: write one archive per sample

```bash
slidereg export-samples --transform $OUT/registration --fixed $X --moving $H --moving-px-um 0.25 \
        --geojson $G --slide slideC --out-dir $OUT/samples --parallel 3 --workers 6
```

Writes `slideC__<sample id>.zarr.tar.gz` for each polygon and `slideC__samples.csv` (sample id, file, cell count, crop,
seconds). It skips archives that already exist (`--overwrite` to redo). The cells of all archives add up to the cells inside the
polygons: compare the sum of `n_cells` with the number of assigned cells from `slidereg cases`. Contents of an archive:
[One archive per sample](sample-archives.md).

## Step 5: use the archives

```python
import slidereg as sr
sdata = sr.open_sample_targz("HE_slideC/samples/slideC__Case_88.zarr.tar.gz")   # extracts to $TMPDIR once
sdata["table"]                  # AnnData: cells x genes; obs has sample_id, x_he_px, y_he_px, cell_area, ...
sdata["cell_boundaries"]        # GeoDataFrame in H&E pixels, index = cell_id (the same ids as table.obs['cell_id'])
sdata["he"], sdata["morphology"]   # multiscale images on the same pixel grid
```

Look at a window: H&E, the moved DAPI and the cell outlines on the same pixels.

```python
import numpy as np, matplotlib.pyplot as plt
from spatialdata.transformations import get_transformation
he  = sdata["he"]["scale0"]["image"].data           # (3, h, w) dask arrays, placed with a translation
dapi = sdata["morphology"]["scale0"]["image"].data[0]
_, dy, dx = get_transformation(sdata["he"], "global").translation     # H&E pixel of the crop's top-left corner
r0, c0, n = 2000, 3000, 600                                            # a window in crop pixels
fig, ax = plt.subplots(1, 2, figsize=(12, 6))
ax[0].imshow(np.asarray(he[:, r0:r0+n, c0:c0+n]).transpose(1, 2, 0))
ax[1].imshow(np.asarray(dapi[r0:r0+n, c0:c0+n]), cmap="gray")
for g in sdata["cell_boundaries"].geometry:                            # global H&E pixels -> window pixels
    x, y = g.exterior.xy
    for a in ax:
        a.plot(np.array(x) - dx - c0, np.array(y) - dy - r0, "y", lw=0.6)
for a in ax:
    a.set_xlim(0, n); a.set_ylim(n, 0)
```

Put the samples of a slide (or of all slides) in one table:

```python
import glob, anndata as ad
files = sorted(glob.glob("HE_slideC/samples/*.zarr.tar.gz"))
adata = ad.concat([sr.open_sample_targz(f)["table"] for f in files], join="inner", uns_merge=None, merge="first")
adata.obs.sample_id.value_counts()
adata = adata[adata.obs.n_polygons == 1]                 # drop cells inside two overlapping hand-drawn polygons
```

Cut a region from the images, cells and table with `spatialdata.bounding_box_query(sdata, axes=("x", "y"),
min_coordinate=[x0, y0], max_coordinate=[x1, y1], target_coordinate_system="global")` (coordinates are H&E pixels).

## Running many slides (the batch scripts)

`examples/batch_he/` has the scripts that ran the six slides. Edit `slides.tsv` (name, Xenium folder, H&E, polygons; tab separated),
then:

```bash
export ROOT=/where/to/write BIN=/path/to/venv/bin          # one folder per slide is created under ROOT
nohup examples/batch_he/register_all.sh > register_all.log 2>&1 &              # step 1, every slide in turn
nohup examples/batch_he/post_all.sh      > post_all.log     2>&1 &              # steps 2 and 4: waits for each registration
examples/batch_he/qc_plots.sh && python examples/batch_he/qc_extra_plots.py       # step 3
```

Both long scripts are **resumable**: if the node closes, start them again and finished slides are skipped
(a registration is written only when complete; an archive is copied into place only when complete). Running `post_all.sh` while `register_all.sh` runs (it waits for each
registration) overlaps the two: on 12 CPUs, five registrations plus the QC and the export of six slides took about 3 hours
in total (the registrations finished after 2.2 hours). A single slide on an idle node: about 1 hour.

## Troubleshooting

| problem | what to do |
|---|---|
| peak ratio below about 1.3 | the H&E and the Xenium are probably not the same slide: check the IDs and slide numbers |
| `FAILED` in `register_all.log` | read `<slide>/logs/register.log`; a corrupt or empty image file shows as `not a TIFF file: header=b''` |
| DAPI file empty or missing | handled by the fallback to `morphology.ome.tif` (a warning is logged); registration and export are slower |
| a run has no H&E | it cannot be processed here (run 6 of the example had none) |
| a sample looks wrong in the QC | step 3 table above; `--only <sample id>` registers just that sample, for trying settings in a separate `--out` |
| disk | an archive is about 4 MB per megapixel of H&E crop (1 GB typical); `--morphology-px-um 0.85` makes the moved Xenium image smaller |
| archives cannot be read | use the same `spatialdata` version family as recorded in `slidereg_metadata.json` inside the archive |
| the sample polygons are missing | `slidereg find-tissue` can draw them from the DAPI (**experimental**, check the plot): [Finding the tissue samples](find-tissue.md) |
