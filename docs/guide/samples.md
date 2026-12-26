# Several samples on one slide

Give slidereg one polygon per sample and it does two things: it registers each sample on its own, and it writes one archive per
sample.

```bash
slidereg register --image xenium=/data/run1 he=/data/he.tif --px-um he=0.25 --fixed he \
    --samples samples.geojson --out reg
slidereg export-final --registration reg --out export --slide slide1
```

The registration keeps the polygons (`reg/samples.geojson`), so the export finds them by itself.

## Why register samples one by one

Two pieces of tissue on one slide move independently. One is stretched, the next one is turned by half a degree. A single transform for
the whole slide is a compromise between them. With polygons, each sample gets a first alignment of its own; it is kept only if the nuclei
fit better with it than with the transform of the whole slide.

This matters most for H&E and for slides with many small pieces. One large section needs no polygons.

## The polygons

A GeoJSON file, one feature per piece:

```json
{"type": "FeatureCollection", "features": [
  {"type": "Feature", "properties": {"name": "patient_12"},
   "geometry": {"type": "Polygon", "coordinates": [[[1200, 800], [22000, 800], [22000, 19000], [1200, 19000], [1200, 800]]]}}
]}
```

| rule | |
|---|---|
| where to draw them | on the **Xenium image**, also when another image is fixed. Without a Xenium run: on the fixed image. |
| unit | full-resolution pixels of that image, x to the right, y down. QuPath and Xenium Explorer write them like this. For another unit set `in_px_um` in the [settings file](../reference/config.md); micrometres are `1.0`. |
| name | `properties.name`, or the name of the QuPath class (several of one class are numbered: `Tumour_1`, `Tumour_2`), else `feature_0`, `feature_1`. It becomes the `sample_id` and part of the file names, so it must not contain `/ \ : * ? " < > \|`. |
| two pieces of one sample | give both the same name. They are registered one by one (`<name>_part1`, `<name>_part2`) and exported together. |
| size | around the tissue, with a little margin. Polygons should not overlap; a cell in two polygons belongs to the first. |

Ways to make them:

- **Automatically**, with numbers instead of names: [`segment-tissues`](tissue-pieces.md). For slides with many pieces.
- **In QuPath**: open the DAPI image of the run (`morphology_focus/...ome.tif`), draw and name an annotation per sample, then
  *File > Export objects as GeoJSON*.
- **In Xenium Explorer** (4.1 or newer): draw and name a selection per sample, then download all annotations
  [as GeoJSON](https://www.10xgenomics.com/support/software/xenium-explorer/latest/tutorials/interface-and-features/xe-selecting-multiple-regions-of-interest).
  Its CSV download is in micrometres and not read by slidereg.
- **From another image**: polygons that were drawn on the H&E can be moved to the Xenium frame
  ([in Python](python.md#move-your-own-points-and-polygons)).

## What you get

| | |
|---|---|
| `tables/cells.parquet`, `tables/table` | the column `sample_id` for every cell (empty outside all polygons) and `n_polygons`, how many polygons contain it |
| `samples/slide1__<sample>.zarr.tar.gz` | everything of one sample, cut to the box around its polygon and 100 µm more; the tables hold the cells of this sample only |
| `samples/slide1__samples.csv` | the list of these archives |
| `qc/window_qc_by_sample.csv` | how well each sample fits |
| `figures/qc_nuclei_by_sample.png` | one window per sample, both nuclear stains on top of each other |

With a single polygon the slide is the sample: the cells get their `sample_id`, and there is no second archive. A polygon without any cell is reported and gets no
archive.

## Polygons only for the export

A registration of the whole slide can still be exported per sample, also later, into an export that is already finished:

```bash
slidereg export-final --registration reg --samples-geojson samples.geojson --out export --slide slide1
```
