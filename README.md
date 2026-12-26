<p align="center">
  <img src="docs/_static/logo.svg" alt="slidereg logo" width="120">
</p>

<h1 align="center">slidereg</h1>

<p align="center">
  <a href="docs/getting-started/installation.md">Installation</a> ·
  <a href="docs/getting-started/quickstart.md">Quick start</a> ·
  <a href="docs/index.md">Documentation</a> ·
  <a href="docs/methods/validation.md">Accuracy</a> ·
  <a href="docs/guide/troubleshooting.md">Problems</a> ·
  <a href="https://github.com/YibiChen/slidereg/issues">Feedback</a>
</p>

<p align="center">
  <b>Bring images of the same tissue section together, down to the single cell: Xenium, CODEX / PhenoCycler, H&amp;E and other
  images with a nuclear stain, two, three or more at once.</b>
</p>

<p align="center">
  <a href="https://github.com/YibiChen/slidereg/actions/workflows/tests.yml"><img alt="Tests" src="https://github.com/YibiChen/slidereg/actions/workflows/tests.yml/badge.svg"></a>
  <img alt="Python 3.11 or newer" src="https://img.shields.io/badge/python-3.11%2B-3776ab">
  <img alt="Platform: Linux" src="https://img.shields.io/badge/platform-Linux-4c7a34">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue"></a>
</p>

You stained or measured one section on several instruments. The images do not fit: each is turned, scaled and slightly bent. `slidereg` lines them up on
their nuclei, tells you how well it worked, and puts the cells, genes, transcripts and protein of all of them onto the image you choose.

- **Any number of images, one command**: give each image a name and say which one stays fixed.
- **Accurate to the cell, and checked**: the median error per nucleus is 0.27-0.38 µm on H&E and 0.16 µm on CODEX, measured on nuclei that the fit never saw.
  Every run ends with a verdict and pictures.
- **Everything comes along**: cell and nucleus outlines, counts, transcripts and protein per cell, on the untouched pixels of your target image.
- **Xenium protein stains too**: the boundary and interior stains, or a whole protein panel, are moved with the cells and measured in each one.
- **Works without Xenium**: an H&E and a CODEX image alone can be registered as well.
- **Many samples on one slide**: tissue pieces are found, named, registered and exported one by one.
- **Open formats**: SpatialData, OME-TIFF, Parquet and GeoJSON, and folders that open in Xenium Explorer.

<p align="center">
  <img src="docs/figures/hero.jpg" alt="An H&E and a CODEX image with the Xenium DAPI and two Xenium stains moved onto them, cell outlines on top" width="900">
</p>

*Two real slides after registration, 80 µm wide windows. Above, a Xenium run on its H&E; below, a Xenium run on its CODEX image. The first column is the
target image as it came from the microscope; the others were moved onto it together with the cell outlines.*

## What goes in, what comes out

<p align="center">
  <img src="docs/figures/workflow.svg" alt="Images go into register; from its folder, export-final, export-images and Python make the results" width="900">
</p>

| goes in | |
|---|---|
| **Xenium** | the output folder of the instrument, unchanged |
| **CODEX / PhenoCycler** | the `.qptiff` |
| **H&E**, or another stain in colour | TIFF, OME-TIFF, SVS and others |
| **other fluorescence images** | OME-TIFF or TIFF with one nuclear channel |

| comes out | |
|---|---|
| **a transform between any two images** | for points, polygons and images, in Python |
| **a registered dataset** | target image, masks, outlines, counts, transcripts and protein per cell in one SpatialData archive per slide and per sample, with a report |
| **registered images** | OME-TIFF for QuPath, napari and others |
| **a Xenium Explorer folder** | the registered slide, with the H&E or the CODEX channels already in place |

## Installation

Python 3.11 or newer, on Linux:

```bash
git clone https://github.com/YibiChen/slidereg.git
cd slidereg
python -m venv .venv && source .venv/bin/activate
pip install -e ".[final,explorer]"
```

With conda, on a cluster, or when something fails: [installation](docs/getting-started/installation.md).

## Quick start

Try it on a small made-up slide. This takes three minutes and no data of your own:

```bash
slidereg example-data example                                   # a Xenium run, an H&E and a CODEX image of one tissue
slidereg register --config example/images.yaml                  # line them up; the H&E stays fixed
slidereg export-final --registration example/registered --xenium-stains --out example/export --slide example
```

Then look at `example/registered/qc/all_images.png` and `example/export/REPORT.html`. The [quick start](docs/getting-started/quickstart.md) explains each step.

With your own slide:

```bash
slidereg register --image xenium=/data/run1 he=/data/he.tif codex=/data/scan.qptiff --px-um he=0.25 --fixed he --out reg
slidereg export-final --registration reg --xenium-stains --out export --slide slide1
slidereg export-explorer export/slide1.zarr.tar.gz --out explorer
```

`--fixed` is the only choice you have to make. Run the first command again with another `--fixed`, or with one more `--image`, and everything already done is
used again.

## What you can do with it

| | |
|---|---|
| ![three images in one frame](docs/figures/example_registered.jpg) | **Register three or more images.** Each is matched to the Xenium nuclei on its own, so one bad image does not spoil the others. [Guide](docs/guide/register.md) |
| ![Xenium stains on an H&E](docs/figures/xenium_stains_on_he.jpg) | **Move the Xenium protein stains** onto the H&E or CODEX image and measure them per cell, nucleus and cytoplasm. [Guide](docs/guide/xenium-stains.md) |
| ![single cells that were moved](docs/figures/he_cell_refinement_rois.jpg) | **Correct single cells.** A cell that still sits beside its nucleus is moved, if the image supports it and the slide passes a test against chance. [Method](docs/methods/cell-refinement.md) |
| ![tissue pieces with numbers](docs/figures/tissues_step1_outlines.jpg) | **Handle slides with many samples.** Find the pieces, correct them, give them their sample ids (with an AI reading your drawing, or by hand), get one dataset per sample. [Guide](docs/guide/tissue-pieces.md) |
| ![nuclei found in an H&E and a CODEX image](docs/figures/segmented_nuclei.jpg) | **Work without a Xenium run.** slidereg finds the nuclei itself, or takes yours from QuPath, Cellpose or StarDist. [Guide](docs/guide/without-xenium.md) |
| ![registered windows](docs/figures/registered_he.jpg) | **See whether it worked.** Hundreds of small windows are compared after every run; the verdict is `good`, `check` or `failed`, and the pictures show why. [Guide](docs/guide/qc.md) |

## Commands

| command | |
|---|---|
| **`register`** | bring two, three or more images together |
| **`export-final`** | cells, counts, transcripts, protein and images on the target image, with a report |
| **`export-explorer`** | a result as a Xenium Explorer folder |
| **`export-images`** | registered images as OME-TIFF |
| `segment-tissues`, `edit-tissues`, `map-tissues` | outline, correct and name the tissue pieces of a slide |
| `register-nuclei` | one image onto a Xenium run, with all settings and measurements |
| `segment-nuclei` | outlines of all nuclei of an image |
| `qc-images` | more pictures of a registration |
| `unpack`, `presets`, `example-data` | open an archive, list the affine recipes, make the example slide |

`slidereg COMMAND -h` explains the options; all of them are in the [command reference](docs/reference/cli.md). In Python the same steps are
[functions](docs/guide/python.md):

```python
import slidereg

reg = slidereg.register_images({"xenium": "run1", "he": dict(path="he.tif", px_um=0.25), "codex": "scan.qptiff"}, fixed="he", out_dir="reg")
x, y = reg.transform("codex", "he").to_moving_um([1000.0], [2000.0])       # a point of the CODEX image, in um on the H&E
```

## Documentation

| | |
|---|---|
| **Getting started** | [Installation](docs/getting-started/installation.md) · [Quick start](docs/getting-started/quickstart.md) · [Concepts](docs/getting-started/concepts.md) |
| **Registration** | [Register images](docs/guide/register.md) · [Inputs](docs/guide/inputs.md) · [Without a Xenium run](docs/guide/without-xenium.md) · [One pair, step by step](docs/guide/register-pair.md) |
| **Results** | [Export registered cells](docs/guide/export.md) · [Xenium stains](docs/guide/xenium-stains.md) · [Images](docs/guide/images.md) · [Xenium Explorer](docs/guide/explorer.md) · [Python](docs/guide/python.md) |
| **Many samples** | [Samples](docs/guide/samples.md) · [Tissue pieces](docs/guide/tissue-pieces.md) · [Example with 79 tissues](docs/guide/example-79-tissues.md) |
| **Checking and running** | [Check the result](docs/guide/qc.md) · [Cluster](docs/guide/cluster.md) · [Troubleshooting](docs/guide/troubleshooting.md) |
| **Reference** | [Commands](docs/reference/cli.md) · [Python functions](docs/reference/python-api.md) · [Settings file](docs/reference/config.md) · [Output files](docs/reference/output-files.md) · [Cell table](docs/reference/cell-table.md) · [Conventions](docs/reference/conventions.md) |
| **Methods** | [Registration](docs/methods/registration.md) · [Moving single cells](docs/methods/cell-refinement.md) · [Validation](docs/methods/validation.md) |
| **Development** | [Architecture](docs/development/architecture.md) · [Contributing](docs/development/contributing.md) · [From version 0.3 to 0.4](docs/development/migration.md) · [Changes](docs/development/changelog.md) |

## How far to trust it

- **H&E**: on six whole slides the median error per nucleus was 0.27-0.38 µm; five of them were not looked at before. **CODEX**: 0.16 µm on one slide.
- **Three images**: tested on made-up slides with a known answer (median error 0.01-0.02 µm). On real tissue only pairs have been registered so far.
- It needs the **same section** in all images. Neighbouring sections contain other nuclei.
- Where tissue is missing or torn in one image there is nothing to match, and the transform is only continued from its surroundings.
- Look at the pictures of every slide. [How to read them](docs/guide/qc.md) · [All numbers](docs/methods/validation.md)

## Development

```bash
pip install -e ".[dev,final,explorer]"
pytest -q
```

The code is sorted into packages with one job each (`registration`, `refine`, `export`, `tissue`, `qc`, `io`, `core`), described in the
[architecture](docs/development/architecture.md). How to report a problem or send a change: [contributing](docs/development/contributing.md). Scripts written for version 0.3
[keep working](docs/development/migration.md).

## Citation and thanks

If slidereg helped your work, please cite this repository ([CITATION.cff](CITATION.cff)) and the tools it stands on:
[elastix](https://elastix.dev) for the affine alignment, [SpatialData](https://spatialdata.scverse.org) for the archives, and
[sopa](https://gustaveroussy.github.io/sopa) for the Xenium Explorer files.

## License

[MIT](LICENSE)
