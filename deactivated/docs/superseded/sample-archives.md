> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use export-final (docs/final-export.md) instead. Kept for reference.

# One archive per sample, in H&E coordinates (`export-samples`)

`slidereg export-samples` turns a registered slide (Xenium + H&E) into **one `.zarr.tar.gz` per tissue sample**.
Each archive holds a [SpatialData](https://spatialdata.scverse.org) object whose coordinates are the **pixels of the
original H&E scan** (`global` coordinate system, pixel (0, 0) = top left of the H&E image, 1 px = the H&E pixel
size, 0.25 µm for the Philips scans). Everything in it lines up in that one frame.

```bash
slidereg export-samples --transform registration --fixed $XENIUM_DIR --moving he.tiff --moving-px-um 0.25 \
        --geojson SampleCoordinates.geojson --slide slideC --out-dir samples --parallel 3
```

The hand-drawn polygons say which cells belong to which sample, and **the polygon name is the sample id**
(`Case_88`, ...). Files are called `<slide>__<sample id>.zarr.tar.gz`; `<slide>__samples.csv` lists them
(sample id, file, number of cells, crop, time). An existing archive is skipped unless `--overwrite`.

## What is inside

| element | content |
|---|---|
| `images/he` | the H&E crop around the sample: RGB, uint8, placed in the global frame by a translation. Multi-scale |
| `images/morphology` | the Xenium **morphology_focus** channels (DAPI and the other stains, uint16) **moved onto the H&E pixel grid** (the registration transform inverted). Same placement as `he`; 0 outside the exported region. Multi-scale |
| `shapes/cell_boundaries` | the Xenium cell outlines of the cells of the sample, moved to H&E pixels. The index is the Xenium `cell_id` |
| `shapes/sample_polygon` | the sample polygon in H&E pixels, indexed by the sample id |
| `tables/table` | AnnData: cell × gene counts of `cell_feature_matrix.h5` for the same cells. `obs` has `cell_id`, `sample_id`, `x_he_px`, `y_he_px` (centroid in H&E pixels), `x_xenium_um`, `y_xenium_um`, `n_polygons` and the columns of `cells.parquet` (`cell_area`, `transcript_counts`, ...). It annotates `cell_boundaries`, so SpatialData can join the two |
| `slidereg_metadata.json` (next to the zarr groups) | sample id, slide, pixel sizes, crop (rows, cols), channel names, source files, transform, versions |

The exported region is the polygon's bounding box plus `--margin-um` (default 100 µm) in Xenium space, so the images
also show a rim of neighbouring tissue; the cells and the table are only those **assigned** to the sample.

**Which cells belong to a sample.** A cell belongs to the first polygon that contains its centroid. Hand-drawn polygons
are loose and sometimes overlap; `obs['n_polygons']` is the number of polygons that contain the cell (2 or more in an
overlap), so you can drop those cells. Cells outside every polygon are not exported.

**Morphology.** The moved image is the 4-channel `morphology_focus` (the 2D focus projection of the Xenium morphology
stack), not the 16-plane z-stack `morphology.ome.tif` (DAPI only, 40 GB per slide). If the DAPI file of
`morphology_focus` is missing or empty (it happens), slidereg uses the z maximum projection of `morphology.ome.tif`
for the DAPI channel instead (a warning is logged), everywhere an image is opened (registration included).
`--morphology-px-um 0.85` stores the moved Xenium image at a coarser grid (with a scale transform back to H&E pixels)
if the files are too big; the default keeps the H&E grid.

## Reading one

```python
import slidereg as sr
sdata = sr.open_sample_targz("samples/slideC__Case_88.zarr.tar.gz")   # extracts to $TMPDIR once, then reuses it
sdata["table"], sdata["cell_boundaries"], sdata["he"], sdata["morphology"]
```

or `tar xzf <file>` and `spatialdata.read_zarr(<dir>)`. Use the same `spatialdata` version family as the one written to
`slidereg_metadata.json` (the zarr layout follows the library). To draw it: `spatialdata_plot`, napari-spatialdata,
or crop with `sdata.query.bounding_box`.

## How it is built

For each sample the region is moved onto the H&E image to find the crop; the Xenium pixels are sampled for every H&E
pixel through the inverse of the transform (computed by interpolating the forward map on a 20 µm grid, then bilinearly
to every pixel; the error is far below a pixel), so no extra resampling step is hidden in the H&E image, which is cut
out unchanged. Several samples are written at once (`--parallel`, default workers // 4); each is built in `$TMPDIR` and
only the packed archive is copied to the destination.

Python: `sr.export_samples_spatialdata(transform, fixed, moving, geojson, out_dir, slide, ...)`;
building blocks: `slidereg.spatialdata_out.inverse_maps`, `warp_xenium_to_he`, `assign_cells`.
