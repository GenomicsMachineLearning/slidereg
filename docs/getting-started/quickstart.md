# Quick start

Three images of one tissue section, registered and exported in a few minutes. The slide is made up, so you need no data of your
own; the commands are the ones you will use on real slides.

You need slidereg with its extras (`pip install -e ".[final,explorer]"`, see [installation](installation.md)). The times are for
4 threads.

## 1. Make the example slide (5 s)

```bash
slidereg example-data example
```

If you made it when you tested the installation, go on with step 2.

![the three images of the example, as they come from the microscopes](../figures/example_inputs.jpg)

*The example slide (made up, 0.7 mm wide): one tissue, imaged three times. Each image has its own pixel size and orientation and
is slightly warped.*

| in `example/` | |
|---|---|
| `xenium/` | a small Xenium output folder: DAPI, a boundary and an RNA stain, cells, transcripts, counts |
| `he.tif` | an H&E scan at 0.25 µm per pixel (the file does not state it, as many H&E files) |
| `codex.ome.tif` | a CODEX image with DAPI and CD3 at 0.5 µm per pixel |
| `samples.geojson` | two sample polygons, `left` and `right` |
| `images.yaml` | the settings for the next step |

## 2. Register all of them (1-2 min)

`images.yaml` names the images and says which one stays as it is:

```yaml
images:
  xenium: xenium
  he: {path: he.tif, px_um: 0.25}       # this TIFF does not state its pixel size
  codex: codex.ome.tif
fixed: he                               # the image that stays; every other one is moved onto it
out: registered
```

```bash
slidereg register --config example/images.yaml
```

The same without a file:

```bash
slidereg register --image xenium=example/xenium he=example/he.tif codex=example/codex.ome.tif \
    --px-um he=0.25 --fixed he --out example/registered
```

The command ends with a verdict for every moved image. `good` means that the nuclei coincide in small windows all over the tissue:

```text
 "qc": {
  "xenium": {"verdict": "good", "windows": 800, "windows_in_place": 800, "median_um": 0.018, ...},
  "codex":  {"verdict": "good", "windows": 800, "windows_in_place": 800, "median_um": 0.0, ...}
 }
```

Then look at `example/registered/qc/all_images.png`. It shows the same windows in every image with the same nucleus outlines:

![the same windows in all three images after registration](../figures/example_registered.jpg)

*Two windows of the example after registration. The outlines are the Xenium nuclei; they fit in the H&E (left, the fixed image)
and in the CODEX image (right).*

## 3. Export cells, transcripts and protein (1 min)

```bash
slidereg export-final --registration example/registered --xenium-stains \
    --samples-geojson example/samples.geojson --out example/export --slide example
```

Everything is now on the pixel grid of the H&E, because it is the fixed image: cell and nucleus masks, transcripts, counts, the
CODEX image, and (`--xenium-stains`) the staining images of the Xenium run. Open `example/export/REPORT.html` first; it holds the
checks and the pictures.

| in `example/export/` | |
|---|---|
| `REPORT.html` | the report |
| `example.zarr.tar.gz` | the whole slide as one SpatialData archive |
| `samples/` | the same per sample: `example__left.zarr.tar.gz`, `example__right.zarr.tar.gz` |
| `tables/cells.parquet` | one row per cell: position, area, shift, contrast, sample, flags |
| `qc/`, `figures/` | the numbers and pictures of the report |

## 4. Use the result

In Python:

```python
import spatialdata as sd
import slidereg

with slidereg.open_zarr_targz("example/export/example.zarr.tar.gz") as archive:
    sdata = sd.read_zarr(archive.path)
    counts = sdata.tables["table"]                  # genes per cell
    codex = sdata.tables["codex_protein"]           # CODEX intensity per cell
    stains = sdata.tables["xenium_protein"]         # Xenium stains per cell
    print(counts, codex, stains, sep="\n")
```

In Xenium Explorer (writes a folder; open its `experiment.xenium`):

```bash
slidereg export-explorer example/export/example.zarr.tar.gz --out example/explorer
```

In QuPath, napari or any other viewer (every image as an OME-TIFF on the grid of the H&E):

```bash
slidereg export-images example/registered --out example/images
```

## With your own slide

```bash
slidereg register --image xenium=/data/xenium_run he=/data/scan.tif --px-um he=0.25 --fixed he --out reg
```

- `xenium_run` is the output folder of the instrument, unchanged. Which files other images can be: [inputs](../guide/inputs.md).
- Leave `--px-um` out when the file states its pixel size. slidereg stops at once and says so when it does not.
- Several tissue pieces on one slide move separately on the glass. Outline them ([tissue pieces](../guide/tissue-pieces.md)) and give
  the outlines with `--samples`.
- Two whole slides took about an hour to register and two to three hours to export, with 10 threads ([times](../guide/cluster.md#how-long-it-takes)).

Next: [the ideas behind it](concepts.md) in five minutes, or straight to [registering any number of images](../guide/register.md).
