# Settings file

`slidereg register --config FILE` reads the settings of a registration from a YAML file. Paths count from the folder of the file. Options given
on the command line win over it.

```yaml
images:
  xenium: /data/run1                          # a path is enough when the file says everything else
  he: {path: he.tif, px_um: 0.25}
  codex:
    path: scan.qptiff
    channel: DAPI-01
fixed: he
out: reg
samples: samples.geojson
```

## Keys

| key | needed | |
|---|---|---|
| `images` | yes | the images, each with a name: a path, or the settings below |
| `fixed` | yes, here or as `--fixed` | the name of the image that stays |
| `out` | yes, here or as `--out` | output folder |
| `samples` | | GeoJSON with [sample polygons](../guide/samples.md) |
| `mapping` | | CSV with the [sample ids](../guide/tissue-pieces.md#the-mapping-file) of numbered polygons |
| `allow_unverified` | | `true`: accept a mapping with `check` rows that nobody has verified |
| `in_px_um` | | µm per unit of the polygon coordinates (default 0.2125, a Xenium pixel; without a Xenium run, a pixel of the fixed image) |
| `nuclei` | | nuclei of the fixed image, only [without a Xenium run](../guide/without-xenium.md#your-own-nuclei) or for a run without nucleus outlines |
| `cache_dir` | | folder for the smaller copies of an H&E without a pyramid (default: in the output folder) |

An unknown key stops the run, so a typing mistake does not go unnoticed.

## Settings of one image

| key | |
|---|---|
| `path` | Xenium output folder, `.qptiff`, or any TIFF / OME-TIFF / SVS |
| `px_um` | µm per pixel, when the file does not say |
| `channel` | nuclear channel: a name or a number (from 0); for a colour image `hematoxylin`, `gray_inv` or `gray` |
| `kind` | `xenium`, `qptiff` or `tiff`, when the path does not tell |
| `modality` | the recipe: `he` (hematoxylin against DAPI) or `codex` (the same kind of nuclear stain in both). Default: from the images |
| `affine_dir` | output folder of an earlier first alignment, to use it again |

How each kind of file is read: [inputs](../guide/inputs.md).

## Settings of the H&E recipe

These can be given for one image, next to `path`, or as arguments of `register_nuclei`. The defaults were chosen on one slide and then
tested on five that nobody had looked at before ([results](../methods/validation.md)). Change them only if a check tells you to.

| key | default | |
|---|---|---|
| `anchor_um` | 20 | one nucleus is measured per square of this size |
| `patch_um` | 40 | size of the surroundings that are matched |
| `min_nuclei` | 3 | nuclei that must be in this patch |
| `ncc_floor` | 0.5 | a match counts from this similarity on |
| `clip_um` | 8 | longer shifts are treated as wrong matches |
| `max_correction_um` | 15 | largest correction the coarse B-spline may make |
| `spacings_um` | 30, 45, 60, 90, 120, 180 | grid spacings to choose from |
| `lams` | 0.3, 1, 3 | stiffness values to choose from |
| `robust_iters` | 2 | rounds in which outliers lose weight |
| `block_um`, `buffer_um` | 120, 40 | size of the blocks that are held out in the cross-validation, and the gap around them |
| `k_folds` | 4 | folds of the cross-validation |
| `holdout_frac` | 0.1 | share of blocks that no fit ever sees |
| `refit_all` | false | after the check, fit once more with all blocks |
| `qc_max_nuclei` | 100000 | nuclei measured for the check |
| `matcher_diagnostic` | true | a second, independent matcher in the check |
| `seed` | 0 | another number draws other random blocks |

What these steps are: [registration](../methods/registration.md).

## Settings of the export

`export_final(...)` and `export_registered(...)` take these as arguments in Python:

| name | default | |
|---|---|---|
| `null_ratio_min` | 2.0 | single cells are moved only if real moves pass this many times as often as random ones |
| `r_gap_um`, `r_allow_um` | 1.0, 1.0 | how far a boundary may move to close a gap or settle an overlap |
| `max_iter` | 10 | rounds of putting back moves that would break a cell |
| `contrast_fail_quantile` | 0.05 | share of cells marked `fail` in `qc_contrast_status` |
| `area_flag` | 0.2 | change of the cell area that is flagged |
| `margin_um` | 100 | margin around a sample in its own archive |
| `in_px_um` | 0.2125 | µm per unit of the sample polygons |
| `qc_windows`, `qc_win_um` | 800, 60 | number and size of the windows of the check |
| `roi_um`, `qc_roi_um` | 40, 120 | size of the windows in the pictures |
| `seed` | 0 | another number draws other random windows |
