# Output files

## `register`

| file | content |
|---|---|
| `registration.json` | the images, the fixed one, the hub, where each transform is, and the check of each image. Input of the export commands. Paths inside the folder are relative, so the folder can be moved. |
| `transforms/<name>/transform/` | the [transform](conventions.md#the-transform-files) from the fixed image to `<name>`: `field.npz`, `transform.json` |
| `qc/all_images.png` | the same windows in every image |
| `qc/window_map.png` | where on the tissue each image is in place |
| `qc/windows_<name>.csv` | the windows of 60 µm that were compared: centre on the fixed image (`x_um`, `y_um`), shift that is left (`dx_um`, `dy_um`, `shift_um`), similarity as it is and after that shift (`ncc`, `ncc_aligned`), contrast in the window (`content`), the result (`same_nuclei`, `in_place`, `area_in_place`) |
| `pairs/<name>/` | matching of `<name>` to the hub, the output of `register-nuclei` (below) |
| `nuclei/` | only when no Xenium run brings nucleus outlines: `nucleus_boundaries.parquet`, `cells.parquet`, `nuclei.json` |
| `samples.geojson` | the sample polygons with their names, when there are any |

`inputs.json` in `pairs/<name>/` and `nuclei/` says what that folder was made from: the content, channel and pixel size of the images, the settings, the polygons. slidereg compares it
before it uses a finished result again.

### The check in registration.json

Every image but the fixed one has these numbers under `qc`. They come from windows of 60 µm; [what the verdict means](../guide/register.md#is-it-good).

| key | |
|---|---|
| `verdict` | `good`, `check` or `failed` |
| `windows` | windows that were compared |
| `windows_with_shared_signal` | those that show the same nuclei in both images (similarity of at least 0.3 after the best shift) |
| `windows_in_place` | those of them that are at most 2 µm off |
| `windows_in_lost_areas` | windows in an area where more than half of the windows are not in place |
| `median_um`, `p90_um`, `frac_gt1um`, `frac_gt2um` | the shift that is left in the windows with a shared signal: median, 90% below, share above 1 and above 2 µm |
| `median_ncc` | their similarity as registered (1 = the same) |
| `tissue_outside` | share of the nuclei on the fixed image that this image does not show |
| `look_at_um` | x and y (µm, fixed image) of the place that fits worst; only when an area does not fit |

## `register-nuclei`

| file | content |
|---|---|
| `stage2/transform/` | **the final transform**, input of `export-final` |
| `affine/` | the first alignment: `transform/`, and what elastix wrote |
| `transform/` (H&E) or `stage1/` (same stain) | the transform after the coarse B-spline |
| `nucleus_registration.json` | settings, results of the checks, times |
| `stage2/stage2.json`, `codex_two_stage.json` | the check of the fine B-spline on nuclei it did not use. `passed: false` is normal on a good slide ([why](../guide/register-pair.md#what-it-prints)). |
| `nucleus_qc.parquet` (H&E) | held-out nuclei: position, shift that is left, `region_unreliable` |
| `anchors.parquet`, `anchors_measured.parquet` (H&E) | the measured patches |
| `stage2/vectors.parquet`, `stage2/stage2_heldout.parquet` | shift of every nucleus; held-out nuclei |

## `export-final`

| file | content |
|---|---|
| `REPORT.html`, `REPORT.md` | the report; the HTML holds its pictures |
| `<slide>.zarr.tar.gz` | the whole slide as SpatialData (`<slide>.zarr` with `--no-archive`) |
| `samples/<slide>__<sample>.zarr.tar.gz` | the same per sample; `samples/<slide>__samples.csv` lists them |
| `tables/cells.parquet` | the [cell table](cell-table.md) |
| `tables/shifted_cells.parquet` | the cells that were moved |
| `figures/*.png` | pictures of the report ([what they show](../guide/qc.md#after-export-final)); `rois.json`: where the windows are |
| `qc/refinement_qc.json` | all numbers of the report, settings, checksum of the target image, times |
| `qc/window_qc.csv`, `qc/window_qc_by_sample.csv` | the shift that is left in 800 windows, and its median per sample |
| `qc/changed_pixels.parquet` | every pixel of a moved cell or of a contact zone that was settled: row, column, cell and nucleus before and after, `kind` (1 moved, 2 overlap, 3 gap filled, 4 left empty). In about a third of them the cell stayed the same: compare `cell_stage2` and `cell_final`. |
| `qc/large_area_change_cells.parquet`, `qc/top_area_change_cells.parquet` | cells to look at |
| `qc/transcripts.json`, `qc/transcripts_per_cell.parquet` | transcripts inside and outside of their cell mask |
| `qc/<name>_protein_stage2.parquet`, `..._final.parquet` | intensities per cell as flat tables; `final` for the target only |
| `qc/xenium_protein_native.parquet` | intensities of the Xenium stains, on the original pixels |
| `cell_anchor/` | proposals for moving single cells, and the test on random shifts (`independent.json`) |
| `samples.geojson` | the sample polygons with their names, when there are any |
| `inputs.json`, `qc/archives.json` | what the export was made from, and what each archive holds; compared when the command is repeated |
| `work/` | intermediate results, to continue after an interruption. Can be deleted once the archives are there. |

With the Xenium run itself as the target, `cell_anchor/`, the window tables, `qc/xenium_protein_native.parquet` and three pictures (`qc_nuclei_by_sample.png`, `qc_cell_outlines.png`,
`roi_panels.png`) are missing, because there is nothing to compare or to move.

### Inside the archive

| element | type | |
|---|---|---|
| `images/target` | the type of your file | the target image, full resolution identical to the file, and smaller copies |
| `images/xenium_dapi_stage2` | uint16 | Xenium DAPI on the target grid |
| `images/xenium_stains` | uint16 | the other stains of the run (`--xenium-stains`) |
| `images/<name>` | as in the file | further registered images. One with larger pixels than the target is kept at a whole multiple of the target pixel; the coordinate systems put it in place. |
| `labels/cell_final`, `nucleus_final`, `cell_stage2`, `nucleus_stage2` | uint32 | masks: value = `label_id`, 0 = background |
| `shapes/<mask>_polygons` | GeoDataFrame | outlines of these masks: `cell_id`, `label_id`, `state`, `n_parts` |
| `shapes/sample_polygon` | GeoDataFrame | in a sample archive: its polygon |
| `points/transcripts` | dask table | [transcripts](cell-table.md#transcripts) |
| `tables/table` | AnnData | genes per cell, raw counts in `layers["counts"]`, cell table in `obs` |
| `tables/<name>_protein` | AnnData | mean intensity per cell of a fluorescence image; layers `<compartment>_<statistic>`. The target is measured in `cell_final`, a further image in `cell_stage2`. |
| `tables/xenium_protein` | AnnData | the same for the Xenium stains |
| `tables/xenium_protein_counts` | AnnData | gene and protein runs: the protein values of the run |

Coordinate systems: `global` (target pixels) and `um`. In a sample archive the images are cut to the box of the sample; its position
on the slide is part of the coordinate systems, so samples and slide still fit together.

## `export-images`

`<name>_on_<grid>.ome.tif`: OME-TIFF with smaller copies, tiles of 1024 pixels, channel names and pixel size. Its description says from which image and transform it was made.

## `export-explorer`

See [Xenium Explorer](../guide/explorer.md#what-is-written).

## `segment-tissues`, `edit-tissues`, `map-tissues`

- `tissues.geojson`: one polygon per piece, in full-resolution pixels of the morphology image. `name` and `classification.name` are the number,
  `review` marks doubtful pieces. A piece that surrounds another one is cut into several polygons with the same number.
- `mapping.csv` and the other files in `mapping/`: [sample ids](../guide/tissue-pieces.md#3-sample-ids).
