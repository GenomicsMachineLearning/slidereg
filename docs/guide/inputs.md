# Inputs

What slidereg can read, where it gets the pixel size and the channel names from, and what to do when a file does not state them.

## The images

| image | give | pixel size from | channels from |
|---|---|---|---|
| **Xenium run** | the output folder, unchanged | `experiment.xenium` | the OME metadata of `morphology_focus/` |
| **CODEX / PhenoCycler** | the `.qptiff` | the file | the biomarker names in the file |
| **H&E** or another stain in colour | a TIFF, OME-TIFF, SVS, NDPI | the file, else you | it is a colour image: the hematoxylin is computed |
| **any fluorescence image** | an OME-TIFF or TIFF of 8 or 16 bit or floating-point numbers, best with the channels first | the file, else you | the OME metadata, else `channel_0`, `channel_1`, ... |

Used on real slides: Xenium runs of several software versions (`morphology_focus_0000.ome.tif` and `ch0000_dapi.ome.tif` ...),
CODEX `.qptiff` with 23 channels, H&E as pyramidal OME-TIFF and as one huge flat TIFF. SVS, NDPI and SCN are opened with the same
library ([tifffile](https://github.com/cgohlke/tifffile)) but have not been tried; if yours does not open, convert it to OME-TIFF, for
example with [QuPath](https://qupath.github.io) or `bfconvert`.

The image must show the **same section** as the others. Neighbouring sections contain other nuclei and cannot be matched. It may show only a part of the tissue.

**A bright-field image must be in colour**, with 8 bits per colour. Areas that the scanner left out and filled with black or white do no harm. In a greyscale scan nuclei are dark, but an image with one channel is taken for fluorescence, where they are
bright, so it cannot be registered.

### Files needed from a Xenium run

| file | used for |
|---|---|
| `experiment.xenium` | pixel size |
| `morphology_focus/` (or `morphology_focus.ome.tif`) | DAPI and the other stains |
| `nucleus_boundaries.parquet`, `cells.parquet` | the nuclei that serve as landmarks, and the cells of the export |
| `cell_boundaries.parquet`, `cells.zarr.zip` | cell and nucleus masks (export) |
| `transcripts.parquet`, `cell_feature_matrix.h5` | transcripts and counts (export) |
| `morphology.ome.tif` | only when the DAPI file of `morphology_focus/` is missing or empty: its maximum over z is used |

`register` needs the first three. Nothing is ever written into the folder of the run.

## Pixel size

Everything is computed in micrometres, so the pixel size of each image must be known. Most H&E files do not state it, or state a
screen resolution such as 72 dpi, which slidereg ignores. It then stops right at the start:

```text
/data/he.tif: the file does not tell its pixel size (pixel size not found); give it in um per pixel: --px-um NAME=0.25 for `slidereg register`, ...
```

Give it with `--px-um he=0.25` (`register`), `--moving-px-um 0.25` (`register-nuclei`) or `px_um: 0.25` (settings file). The scanner
software shows it; typical values are 0.25 µm for a 40x and 0.5 µm for a 20x objective. A small error does no harm, because the affine
step corrects the scale. A wrong objective (0.5 instead of 0.25) does.

## The channel used for registration

Only one channel of each image is used to register it, the one that shows the nuclei:

- **Colour images**: the hematoxylin, separated from the eosin by colour deconvolution. Alternatives are `gray_inv` (dark = nucleus)
  and `gray`.
- **Fluorescence images**: the first channel whose name contains `DAPI`, `Hoechst`, `DNA` or `nucle` (in this order). An image with a
  single channel uses that one.

When there is no such name, slidereg lists the channels and stops. Choose one by name or by number, counted from 0:

```bash
slidereg register --image xenium=run1 mif=panel.tif --channel mif=channel_3 --fixed xenium --out reg
```

Two images with the same kind of nuclear stain are matched directly (`codex` recipe), a colour image against a fluorescent one with a
recipe made for that (`he`). slidereg chooses; `modality` in the [settings file](../reference/config.md) overrides it.

## Large files

- **Pyramids** are used when the file has them. A level whose stated size is slightly wrong, or whose pixels are shifted against the
  full image (both occur in practice), is measured and corrected; the log says so
  ([details](../reference/conventions.md#pyramid-levels)).
- **A flat H&E without a pyramid** is read once by `register`, which keeps a small pyramid in `reg/pairs/<name>/cache/`, about 1.5 GB for an
  image of 6 gigapixels. `--cache-dir` puts it elsewhere, so that several runs share it, also runs for different slides. `export-final` reads the file once more.
- **A flat fluorescence image** of more than 400 megapixels (1 x 1 cm at 0.5 µm) cannot be read: `too big to load`. Save it as an OME-TIFF with a pyramid.
- **A file that was copied only in part** is refused: `... is incomplete`. In a Xenium run every file of `morphology_focus/` is checked.
- Only the needed tiles are read, never a whole slide, if the file is stored in tiles, as those of slide scanners are. On a slow network disk the first pass takes longer; copying the images to
  scratch space helps when you work with a slide for longer.

## Sample polygons

A GeoJSON with one polygon per sample or piece, in **full-resolution pixels of the Xenium run** (without a Xenium run: of the fixed
image). The name of the sample is `properties.name`; polygons with the same name are one sample. Without a name it is the class
(`properties.classification.name`), and several polygons of one class are numbered. Other properties are ignored; points and lines are refused, because a sample needs an area.

Where to get them:

- `slidereg segment-tissues` draws them from the DAPI image ([tissue pieces](tissue-pieces.md)),
- draw them by hand on the DAPI image, in QuPath or Xenium Explorer, and export them as GeoJSON.

When the coordinates have another unit, `in_px_um` says how many µm one unit is: 0.2125 (a Xenium pixel) is the default, 1 stands for
polygons in µm.

## Nucleus outlines

Needed only when there is no Xenium run, and then slidereg makes them itself. You can give better ones from Cellpose, StarDist or
QuPath: [without a Xenium run](without-xenium.md).
