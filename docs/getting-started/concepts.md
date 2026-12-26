# The ideas behind it

Five minutes that make the rest of the manual easier to read.

![from images to one archive](../figures/workflow.svg)

## The problem

You have one tissue section and several images of it: a Xenium run, an H&E made afterwards, perhaps a CODEX scan. They do not
fit on each other. Every instrument has its own pixel size and its own way to lay the slide, so the images are turned, sometimes
mirrored, and scaled differently. Between the measurements the tissue was washed, stained and covered again; it stretched a
little, and not everywhere alike.

To say *this cell in the Xenium run is that nucleus in the H&E*, the images have to agree to well below the size of a nucleus
(5-10 µm), everywhere on a slide of 2 cm.

## One image is fixed

You choose one image that stays exactly as it is: the **fixed** image. For every other image slidereg finds a **transform**, a rule
that says for each point of the fixed image where the same point is in the other one. All results are written on the pixels of the
fixed image.

Take the image you want to look at and work in. That is often the H&E, because pathologists annotate it and resampling it would
blur it. It can as well be the Xenium run or the CODEX image. You can change your mind later: running `register` again with
another `--fixed` takes about a minute, because everything that takes long is kept.

## Nuclei are the landmarks

A nucleus is the one thing that every one of these images shows: DAPI in the Xenium run and in CODEX, hematoxylin in the H&E. So
slidereg aligns nuclei, not colours or textures:

1. **Affine.** The images are turned, mirrored, scaled and moved until the tissue lies on the tissue. All eight orientations are
   tried. One image may show only a part of the tissue.
2. **B-spline.** Thousands of nuclei are looked up in the other image. Each gives a small arrow, "this nucleus is 1.3 µm to the
   left", and a smooth deformation is fitted to all arrows.
3. **Fine B-spline.** Now every nucleus is looked up again and a finer deformation takes out what is left around folds and edges.

Some nuclei are left out of the fit on purpose. How far they are off afterwards is the honest error of the registration
([results on real slides](../methods/validation.md)).

## The hub

With three or more images, not every pair is equally easy. DAPI on DAPI is easier than DAPI on hematoxylin, and a Xenium run
brings its nuclei already outlined. So all images are matched to one of them, the **hub**, and the transforms between any two follow
by going through it:

```text
       H&E  (fixed: you look at this one)
        │
     Xenium (hub: its nuclei are known)
        │
      CODEX
```

The hub is the fixed image if that is a Xenium run, else the Xenium run, else (no Xenium run at all) the fixed image, whose nuclei
are then segmented. You never have to choose it, and it stays the same when you fix another image later. The final check compares every image directly with
the fixed one, so an error that came in through the hub would show.

## As registered, and cell by cell

A smooth deformation cannot follow a single cell that moved on its own: a lymphocyte that swelled, a cell at a tear. After the
registration, `export-final` therefore looks at each nucleus once more and may move single cells by up to 4 µm, if the image supports
it. This is tested on every slide against random shifts, and when real shifts are not clearly better than random ones, no cell is
moved ([how](../methods/cell-refinement.md)).

This is why two versions of everything are in the output:

| word in file names | meaning |
|---|---|
| `stage2` | cells as registered, before single cells are moved |
| `final` | after single cells were moved: use this one |

## The target grid

`export-final` writes on the pixels of the fixed image (it calls it the **target**), and the target image itself is stored unchanged,
pixel by pixel. Everything else is brought to it:

- **cells and nuclei**: the Xenium segmentation, moved, with the same cell ids. No cell is segmented again.
- **transcripts**: moved with the transform; each keeps the cell Xenium gave it.
- **images**: the Xenium DAPI, on request its other stains, and every further registered image, resampled.
- **protein per cell**: measured in the original pixels where that is possible.

## Samples and pieces

Many Xenium slides carry several tissue pieces, and each piece moved in its own way when the slide was processed. When you give their
outlines (**sample polygons**, a GeoJSON), each gets its own affine, and the export writes one archive per sample. slidereg can
[draw the outlines](../guide/tissue-pieces.md) and help to name them.

## What it does not do

- It does not align *neighbouring sections*. The nuclei must be the same nuclei: the same section, imaged twice.
- It does not segment cells. The cells are those of the Xenium run. Nuclei of other images are outlined only to have landmarks when
  there is no Xenium run.
- It works in 2D.
