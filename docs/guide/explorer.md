# Open the result in Xenium Explorer

`slidereg export-explorer` turns an archive of `export-final`, a whole slide or one sample, into a folder that Xenium Explorer opens. The H&E
or CODEX image, cells, transcripts and stains share one pixel grid, so **no alignment file and no landmarks** are needed in the
Explorer.

```bash
pip install -e ".[final,explorer]"

slidereg export-explorer export/slide1.zarr.tar.gz --out explorer/slide1
slidereg export-explorer export/samples/slide1__A.zarr.tar.gz --out explorer/A --annotation cell_types.csv
```

## Open it

1. Copy the folder to the computer with Xenium Explorer and double-click `experiment.xenium`.
2. **An H&E**: *Images* > *Add image* > *Import image* > choose `he_image.ome.tif` > *Yes, skip alignment* > *Done*.
3. **CODEX and Xenium stains** are channels of the morphology image: see the *Images* panel, next to the DAPI.
4. **Cell groups** are in the *Cells* panel: `qc_contrast_status` and `sample_id` when they vary, and every column of `--annotation`.

The source can also be the folder of an export; its whole-slide archive is taken. An Explorer folder that slidereg wrote before is replaced; any other Xenium folder is
left alone.

## Your own cell groups

`--annotation` takes a CSV with the column `cell_id` and one column per grouping:

```text
cell_id,cell_type,niche
aaaaaaab-1,T cell,2
aaaaaaac-1,Tumour,1
```

The ids are those of the Xenium run. So a file made for the original run fits, and it can also be loaded later in the Explorer itself. Each cell may stand in one row only;
cells that are not in the file are shown as `Not annotated`.

## Options

| option | |
|---|---|
| `--cells stage2` | cells as registered, before single cells were moved (default `final`) |
| `--no-transcripts` | leave out the transcripts; faster and smaller |
| `--run-name NAME` | the name shown in the Explorer (default: slide and sample) |
| `--groupings COLUMN ...` | other columns of the cell table as cell groups (default `sample_id qc_contrast_status`) |

## What is written

| file | |
|---|---|
| `experiment.xenium` | open this one; it holds the pixel size of the target |
| `morphology.ome.tif` | the Xenium DAPI on the target grid; then the channels of a fluorescence target, the Xenium stains, and further fluorescence images. A name that is there already gets the name of its image in front, such as `CODEX DAPI`. |
| `he_image.ome.tif` | an H&E target, pixel for pixel as in your file |
| `<name>.ome.tif` | a further colour image |
| `cells.zarr.zip`, `cell_feature_matrix.zarr.zip`, `transcripts.zarr.zip` | cells, counts, transcripts of genes (control codewords are left out) |
| `analysis.zarr.zip` | the cell groups |
| `explorer_export.json` | what was exported, with the numbers of cells and channels |

## Good to know

- Outlines are simplified to at most 13 points per cell, the limit of the format. A cell in several pieces is shown by its largest one. For
  analysis use the masks in the archive.
- Only cell outlines are written. The Explorer draws the cell outline for the nucleus as well.
- Cells without a mask on the target (outside the image) are left out and counted in `explorer_export.json`.
- In a sample archive the images are cut to the box around the sample.
- The files are written with [sopa](https://github.com/gustaveroussy/sopa).
- Time: a sample with 4,545 cells and 2.4 million transcripts takes about 20 seconds, one with 64,694 cells and 24 image channels about
  4 minutes and 10 GB of memory.
- **A complete slide** needs much memory: sopa holds all transcripts at once, about 27 GB for every 100 million. The archive of a slide with 1.23 million cells and
  528 million transcripts took 141 GB and about an hour. Two ways around it: `--no-transcripts`, or a folder for each sample.
