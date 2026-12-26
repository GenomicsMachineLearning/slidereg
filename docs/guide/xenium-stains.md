# Move the protein staining of a Xenium run

A Xenium run with cell segmentation staining brings more than DAPI: antibody stains for cell boundaries and cell interiors, a ribosomal
RNA stain, and with the protein assay a whole panel of markers. `--xenium-stains` moves them onto your H&E or CODEX image together
with the cells and measures them in every cell.

```bash
slidereg export-final --registration reg --xenium-stains --out export --slide slide1
```

![the Xenium stains on an H&E](../figures/xenium_stains_on_he.jpg)

*Two windows of a real slide (from a 2 x 2 mm part of it): the H&E, untouched, and the four Xenium channels moved onto its pixels, with
the final cell outlines.*

![the Xenium stains on a CODEX image](../figures/xenium_stains_on_codex.jpg)

*The same with a CODEX image as the target (its DAPI on the left), in a tumour and in dense lymphoid tissue.*

## Which channels

`--xenium-stains` alone takes all of them. To choose, name them as they are called in the run:

```bash
slidereg export-final --registration reg --xenium-stains 18S "alphaSMA/Vimentin" --out export --slide slide1
```

The names of a run:

```python
from slidereg import open_pyramid
print(open_pyramid("/data/xenium_run")[0].channel_names)
# ['DAPI', 'ATP1A1/CD45/E-Cadherin', '18S', 'alphaSMA/Vimentin']
```

| run | channels besides DAPI |
|---|---|
| nuclei only (no segmentation staining) | none; the option stops with a message |
| with cell segmentation staining | boundary (ATP1A1/CD45/E-Cadherin), interior RNA (18S), interior protein (alphaSMA/Vimentin) |
| gene and protein run | these and one image per protein marker |

The DAPI is always moved, as `xenium_dapi_stage2`.

## What you get

| in the archive | |
|---|---|
| `images/xenium_stains` | the stains on the target grid, original intensities (bilinear interpolation, same number type) |
| `tables/xenium_protein` | one row per cell, one column per stain |
| `tables/xenium_protein_counts` | gene and protein runs only: the protein values of the instrument's own software |

Also in the output folder: `qc/xenium_protein_native.parquet` (the same table as a flat file) and `figures/all_images.png` (every
image and stain in the same windows).

```python
stains = sdata.tables["xenium_protein"]
stains.to_df()                              # mean intensity in the whole cell
stains.layers["nucleus_mean"]               # or nucleus, cytoplasm; mean, median, sum
```

The layers are `<compartment>_<statistic>` with the compartments `cell`, `nucleus` and `cytoplasm` (cell without its nucleus) and the
statistics `mean`, `median` and `sum`.

## The numbers are measured before moving

The table is measured on the **original pixels of the Xenium run, with Xenium's own masks**. The values are therefore the same whichever
image is the target, and neither the resampling nor an error of the registration can enter them. The moved image is there for looking
at stains and morphology together, and for measuring your own regions.

As a check, the same cells were measured once more in the moved image on two real slide parts (69,047 and 29,994 cells): the means
agree with a correlation of 0.9996 or better and a ratio of 0.997-0.999 in every stain.

## Things to know

- **Intensities are raw.** Nothing is subtracted or scaled, so compare cells within one slide, not between slides, unless you normalise.
  The software of 10x subtracts the background from the images of the protein panel and then adds a fixed offset of 100
  (since version 4.0, [protein algorithms](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/algorithms-overview/protein-algorithms));
  take that into account for ratios and logarithms.
- **Stains spread.** The boundary stain of a cell is also the boundary stain of its neighbour. A stain in a cell mask says where the light
  is, not which cell made the protein.
- **A mixed channel stays mixed.** `ATP1A1/CD45/E-Cadherin` is one channel with three antibodies.
- **The space it takes**: a stain has two bytes per pixel of the target, so a stain on an H&E of 6 gigapixels is 12 GB before
  compression.
- Moving protein *panel* images has been tested on a made-up run in the layout of a gene and protein run, not yet on a real one.

## Only the images

To get the stains as OME-TIFF for QuPath or napari, without cells and tables:

```bash
slidereg export-images reg --images xenium --out images
```

## Add stains to an export that is already there

Run the same `export-final` command again with `--xenium-stains`. Only the stains are computed, and the archives are written again. This also works for exports that
were made with version 0.3. Stains that an export has stay in it, also when a later command does not name them.
