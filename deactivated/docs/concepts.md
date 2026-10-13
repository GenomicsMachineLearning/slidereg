# Concepts: what registration is and how this tool does it

You do not need any background in image registration to use `slidereg`. This page explains the
ideas and the words the other pages use. Skim it once; the [glossary](#glossary) at the end is there
to look things up.

## The problem

You have two pictures of the same piece of tissue, taken by different instruments, for example:

- a **Xenium** image (where each cell is, and which genes it expresses), and
- a **CODEX** image (which proteins each cell has).

The two pictures do not line up. One may be rotated or flipped, they have different pixel sizes, the
tissue may have stretched a little between scans, and each file uses its own coordinate system. A
cell outline from Xenium therefore does not land on the same cell in CODEX.

**Registration** is the process of finding the mathematical rule that lines the two pictures up. Once
you have the rule you can

- move cell outlines or points from one picture onto the other,
- re-draw one picture on the pixel grid of the other (so you can compare channels pixel by pixel),
- hand the rule to other software.

## How it finds the rule

Registration does not look for cells. It takes one **channel** from each image that shows the same
thing in both, normally the nuclear stain **DAPI**, and searches for the rule that makes the two
DAPI images look most alike. It starts with a blurry, small version of the images (to find roughly
where things are) and then repeats at sharper resolutions (to fine-tune). The search is done by a
well-known open-source program called **elastix**; `slidereg` prepares the images, sets up and runs
elastix, then applies the answer to your data and checks it.

## The two images have roles

- The **fixed** image is the reference. Its coordinates are the ones you end up in.
- The **moving** image is the one that gets mapped onto the fixed one.

The result, called the **transform**, answers one question: *for a point in the fixed image, where is
the same spot in the moving image?* That is all you need to move points and outlines from fixed to
moving, or to redraw the moving image on the fixed image's grid. (It does not give you the opposite
direction. If you need that, register again with the images swapped.)

For Xenium + CODEX, fixed = Xenium and moving = CODEX, so Xenium cell outlines land on the CODEX image
and CODEX channels can be redrawn in Xenium's frame.

## The building blocks of a registration

A registration is a list of **stages**. Each stage improves on the one before.

| stage | what it can do | analogy |
|---|---|---|
| **Translation** | slide the picture sideways/up/down | sliding a photo on a table |
| **Rigid** | slide and rotate | the same, plus turning it |
| **Similarity** | slide, rotate and zoom in or out | plus resizing |
| **Affine** | slide, rotate, zoom (different amounts in x and y) and shear | plus stretching it like a sheet of rubber, but only evenly |
| **B-spline** | bend different parts by different amounts | pushing on a rubber sheet at many points |

The first four are **global**: one rule for the whole picture. The B-spline is **local**: it fixes
places where the tissue stretched or tore a bit more than elsewhere. A typical recipe is
*affine first, then B-spline*: the affine gets everything roughly right, and the B-spline cleans up
the local differences.

In `slidereg` the workflow is *affine, then B-spline, then a fine B-spline*, and the two B-splines are fitted to
nuclei rather than to image intensities ([registration](registration.md)).

## Other steps you will see

- **Orientation search.** Different instruments store the same tissue rotated or flipped. Before
  registering, `slidereg` can try all 8 ways of rotating/flipping the moving image and keep the one
  that matches best. You can also tell it which one is right.
- **Pyramid.** Whole-slide images are enormous (tens of billions of pixels), so files contain several
  copies at lower and lower resolution, like a stack of thumbnails. This stack is the **pyramid**; each
  copy is a **level** (level 0 is the sharpest). Registration works on a level around 1 µm per pixel,
  which is fast and plenty sharp. A smaller number of pixels per µm means a *finer* image.
- **Calibration of levels.** Some files build their lower-resolution copies in a way that nudges them
  by a fraction of a pixel. `slidereg` measures that nudge and corrects for it (see
  [conventions](conventions.md#pyramid-levels-are-not-always-aligned-grid-calibration)). This is
  automatic.
- **Refinement.** Because registration is done on a lower-resolution copy, a tiny constant sideways
  offset can remain (under 1 µm). The refine step measures it on the sharpest images and removes it.
  The affine step does this for you.
- **Quality control (QC).** Registration can look fine in a quick picture and still be wrong where it
  matters. The QC step cuts out many small windows, measures how far the two images are still apart in
  each, and summarises it in micrometres. See [qc.md](qc.md).

## Units: micrometres, and where (0, 0) is

Everything is measured in **µm** (micrometres), starting from the top-left corner of each image, with
`x` going right and `y` going down. A pixel's position is its corner-based position, so pixel
(0, 0) covers 0 to one pixel-width. If your own code assumes pixel *centres*, see
[conventions](conventions.md).

## Which command should I use?

| my data | start with |
|---|---|
| Xenium and CODEX/PhenoCycler, or Xenium and H&E, of the same section | `register-nuclei`, then `export-final` ([tutorial](tutorial.md)) |
| two DAPI images of the same section (another fluorescence instrument, a second imaging round) | `same_slide_DAPI` |
| two images already roughly aligned, only a sideways shift or small rotation | `rigid_only` or `affine_only` |
| something else | `affine_only`, then add a `BSpline` stage if QC shows local error |

## What good looks like

For cell-level work the target is that nuclei overlap, meaning an error of well under one nucleus
(about 8 µm across). On the test slides the held-out per-nucleus error after `register-nuclei` was
0.27-0.38 µm for H&E and 0.16 µm for CODEX. That is a measurement on one slide, not a promise for every slide; always run
`slidereg qc` on your own data.

## Glossary

| term | meaning |
|---|---|
| **registration** | finding the rule that aligns two images of the same thing |
| **fixed / moving image** | the reference image / the image mapped onto it |
| **transform** | the rule: for a point in the fixed image, where is it in the moving image |
| **stage** | one step of a registration (translation, rigid, affine, B-spline, ...) |
| **preset** | a ready-made list of stages with default settings |
| **affine** | a global transform: move, rotate, scale and shear, evenly across the image |
| **B-spline** | a local, flexible transform that can bend different regions differently |
| **grid spacing** (`grid_um`) | how far apart the B-spline's control points are; smaller = more flexible |
| **orientation** | which of the 8 ways of rotating/flipping the moving image makes it match |
| **channel** | one measurement layer of an image, e.g. DAPI (nuclei) or CD45 |
| **DAPI** | a stain that marks cell nuclei; shows in both Xenium and CODEX |
| **H&E** | hematoxylin and eosin stain, a pink/purple colour image of tissue |
| **pyramid / level** | the stack of progressively lower-resolution copies of a big image |
| **pixel size** | how many µm one pixel covers (µm/px); smaller means sharper |
| **scale0** | the sharpest level (level 0) of an image |
| **elastix** | the open-source program that does the actual searching |
| **field / displacement field** | the transform written out as "move this point by (dx, dy)" on a grid |
| **polygon** | an outline, e.g. a cell boundary |
| **warp / resample** | redraw an image on a different pixel grid using a transform |
| **label mask** | an image where each pixel holds the ID number of the cell it belongs to |
| **QC (quality control)** | measuring how well the result lines up |
| **NCC** | normalised correlation: how similar two image windows look (1 = identical pattern) |
| **p90** | the 90th percentile: 90% of values are below it, so it describes the worse cases |
| **per-sample registration** | registering each tissue sample on a slide separately (each can move on its own), then stitching the results (the affine of `register-nuclei --geojson`) |
| **B-spline / fine B-spline** | the two nucleus-level B-spline fits (stored as stage 1 / stage 2): a smooth one for the whole tissue, then a fine one (20-30 um) fitted to per-nucleus vectors |
| **cross-validation / held-out QC** | testing a fit on nuclei or regions it was not fitted on |
| **cell anchor / per-cell shift** | a small translation of one cell, accepted only when its nucleus matches better there; applied by `export-final` |
| **null control** | the same per-cell shifts rotated by a random angle: real shifts must pass the gate at least twice as often |
| **relaxation** | after per-cell shifts, resolving pixels claimed by two cells and small gaps, only where the moves create them |
| **label_id** | the integer value of a cell in the Xenium masks (row + 1 of `cells.parquet`); kept unchanged in every output |
| **silhouette / pre-alignment** | the outline of the tissue (tissue vs background); matched first to find a robust starting position |
| **cache (pyramid cache)** | reduced copies of a huge image that `slidereg` builds once and reuses |
| **GeoJSON** | a text file of outlines (polygons) with names/properties; QuPath exports it |
| **QuPath** | a free viewer for whole-slide images that reads/writes annotations as GeoJSON |
| **OME-TIFF** | a TIFF image with standard metadata (pixel size, channel names); opens in QuPath and Xenium Explorer |
| **tar.gz** | a single compressed archive file (here holding a whole zarr folder) |
| **zarr** | a folder-based file format for big arrays, used for large output images |
| **parquet / GeoParquet** | a compact table file; GeoParquet stores outlines in it |
