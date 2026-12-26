# Export cells, transcripts and protein

`slidereg export-final` turns a registration into data you can analyse: cells, transcripts, counts, protein and images on the pixel
grid of one image, in one archive per slide and per sample, with checks and a report.

```bash
slidereg export-final --registration reg --out export --slide slide1 \
    --samples-geojson samples.geojson --xenium-stains
```

It needs the `final` extra (`pip install -e ".[final]"`) and a Xenium run among the registered images, because cells and transcripts
come from it. Without one, [`export-images`](images.md) writes the images.

## What you choose

| option | |
|---|---|
| `--registration DIR` | the output folder of [`register`](register.md). Images, transforms and sample polygons are taken from it. |
| `--target NAME` | the image to write everything on. Default: the fixed one. |
| `--images NAME ...` | further images to move onto the target. Default: all. `--images` alone: none. |
| `--xenium-stains [NAME ...]` | also move the staining images of the Xenium run and measure them per cell ([more](xenium-stains.md)) |
| `--samples-geojson FILE` | sample polygons: a `sample_id` for every cell and one archive per sample ([more](samples.md)). Default: those of the registration. |
| `--mapping FILE` | sample ids for numbered polygons ([more](tissue-pieces.md)) |
| `--no-cell-refinement` | leave every cell where the registration puts it |
| `--no-archive` | keep the zarr as a folder instead of packing it |

All options: [command line](../reference/cli.md#export-final).

If `register` did not call an image `good`, the log and the report say so again.

## What it does

1. **Masks.** The cell and nucleus masks of the Xenium run are brought to the target grid. Their values stay the same (`label_id`).
2. **Single cells.** Each nucleus is compared with the target once more. Where the image supports it, a cell is moved by up to 4 µm.
   Before that, a test on random shifts decides whether this slide allows it at all
   ([cell refinement](../methods/cell-refinement.md)).
3. **Boundaries.** Where a moved cell now overlaps a neighbour or leaves a gap, only the contact zone is settled. Cells far from a
   moved one do not change by a pixel.
4. **Outlines** are traced from the masks.
5. **Transcripts** are moved with the tissue, and with their cell if it was moved. They keep the cell that Xenium gave them.
6. **Protein.** For a fluorescence target every channel is measured in each nucleus, cell and cytoplasm.
7. **Further images and Xenium stains** are resampled onto the target grid and measured per cell. An image with larger pixels than the target is not blown up to the small pixels: a
   CODEX image of 0.5 µm per pixel on a target of 0.2125 µm is stored with 0.425 µm per pixel. Programs that read SpatialData still show it in the right place.
8. **Checks and pictures**, a cell table, a report, the archives.

## What comes out

```text
export/
  REPORT.html                    open this first (REPORT.md is the same as text)
  slide1.zarr.tar.gz             the whole slide as SpatialData
  samples/slide1__A.zarr.tar.gz  the same per sample, cut to its box; slide1__samples.csv lists them
  tables/cells.parquet           one row per cell
  tables/shifted_cells.parquet   only the cells that were moved
  qc/                            the numbers behind the report
  figures/                       the pictures of the report
```

Every file: [output files](../reference/output-files.md). Every column of the cell table: [cell table](../reference/cell-table.md).

### In the archive

| element | what it is |
|---|---|
| `images/target` | the target image, pixel for pixel as in your file |
| `images/xenium_dapi_stage2` | the Xenium DAPI on the target grid |
| `images/xenium_stains` | the other Xenium stains (`--xenium-stains`) |
| `images/<name>` | every further registered image |
| `labels/cell_final`, `labels/nucleus_final` | masks, value = `label_id` |
| `shapes/cell_final_polygons`, `shapes/nucleus_final_polygons` | outlines |
| `points/transcripts` | all transcripts, with their cell |
| `tables/table` | genes per cell (`layers["counts"]`), the cell table in `obs` |
| `tables/<name>_protein` | intensities per cell of a fluorescence image, for the target and for every further one: `codex_protein` for an image named `codex`. A cell outside of a further image has no value (NaN). The target is measured in the final masks, a further image in the masks as registered, because single cells were moved to fit the target. |
| `tables/xenium_protein` | the same for the Xenium stains |

`stage2` in a name means *as registered*, `final` means *after single cells were moved*. Masks, outlines and positions exist in both
versions, so you can always go back.

Coordinates: `global` is target pixels, `um` is micrometres on the target.

## Read it

```python
import spatialdata as sd
import slidereg

with slidereg.open_zarr_targz("export/slide1.zarr.tar.gz") as archive:
    sdata = sd.read_zarr(archive.path)
    adata = sdata.tables["table"]
```

The archive is unpacked into the temporary folder and stays there for the next time. More, with plots:
[using the results in Python](python.md). For Xenium Explorer: [`export-explorer`](explorer.md).

## Run it again: go on, or add something

The same command can be given again at any time.

- **After an interruption** it goes on where it stopped.
- **On a finished export** it takes little time: the archives stay, the tables, pictures and the report are written again. Without `work/` it returns at once.
- **With something new** it adds it: sample polygons, Xenium stains, further images. Only the new parts are computed, and the archives are written again. What an export
  holds stays in it, also when the later command does not name it.
- **With another slide, target, registration or setting** it stops and says what differs. Use a new output folder then; nothing is ever mixed. An export made with
  slidereg 0.3 is checked too: the positions of its cells must fit the registration you give. One that 0.3 did not finish cannot be continued.

`OUT/work` holds the intermediate results. It can be deleted once the archives are written; adding something later then takes longer, because it is made again.

## Before you use it

Open `REPORT.html`. The questions to answer, with the pictures of a good slide and a list of warning signs, are in
[checking a result](qc.md). In short:

- **Window QC**: is the shift that is left far below a nucleus (median below 0.1 µm)?
- **Nuclei per sample**: white where both images have nuclei, in every sample?
- **Decision**: were single cells moved? If not, `final` equals `stage2`, which is fine. The summary on the screen shows the same: `n_candidates` cells had a proposed shift that was certain enough to be tested;
  `null_control_passed` is true when real proposals passed the contrast test at least twice as often as random ones (`null_ratio`), and false also when there was no proposal at all.
- **Cells to leave out**: `qc_contrast_status == "fail"` marks the 5% of cells whose nucleus is least visible in the target.

## When the Xenium run is the target

Cells and transcripts then stay exactly where the instrument put them, and the other images come to them. Nothing has to be corrected or compared, so there is no refinement of single cells
(`anchor_status` is `not_run`), no window check, and `final` equals `stage2`. The stains are channels of `images/target` already: `--xenium-stains` changes nothing, and `tables/<name>_protein`
(`xenium_protein` for a run named `xenium`) holds all of them.

## From separate files

Without a `register` folder, name the parts one by one. This is the way of earlier versions and it still works:

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 --out reg
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 reg/stage2 --out export --slide slide1
```
