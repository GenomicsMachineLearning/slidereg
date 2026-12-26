# Python API

*Written by `docs/reference.py` from the docstrings; do not edit.*

Everything here is imported from the package itself: `from slidereg import register_images`. Examples are in
[Using the results in Python](../guide/python.md).

## Registration

### `register_images`

```python
register_images(
    images, fixed, out_dir, samples=None, mapping=None, nuclei=None, in_px_um=None, workers=None,
    cache_dir=None, allow_unverified=False)
```

Register all `images` = {name: path, `ImageSource` or dict} of one tissue; `fixed` is the name of the one that stays.

A dict holds `path` and, where needed, `px_um` (um per pixel, when the file has none), `channel` (default: the nuclear
stain), `kind`, and settings of the recipe for this image (`modality`, `affine_dir`, `cross_stain.DEFAULTS`).
`samples`: GeoJSON with sample polygons, in full-resolution pixels of the Xenium run (without one: of the image that the
others are matched to), `in_px_um` um each; every sample then gets its own affine. `mapping`: CSV with their sample ids
(`tissue.mapping`). `nuclei`: nucleus outlines of the fixed image when no Xenium run brings them (`nucleus_masks`;
default: segmented here).

Writes the folder described in `registration.folder` and returns it as a `Registration`. Run again with the same
`out_dir`, it goes on after an interruption, adds a new image or takes another fixed image: finished images are kept and
need not be given again. An image that was registered from another file or with other settings is never mixed in silently:
that is an error. Delete `pairs/<name>` to register an image again (or, when it is not given again, to take it out).

### `Registration`

```python
Registration(folder, fixed, hub, images, in_px_um=0.2125, qc=<factory>)
```

The output of `register_images`: the images and the transform between any two of them.

**`.pair(name)`** — The folder of the registration hub -> `name`.

**`.transform(source, target)`** — T: um in image `source` -> um in image `target` (a `RegistrationResult`), for any two images by name.

### `load_registration`

```python
load_registration(folder)
```

Read the output folder of `register_images` (a `Registration` is returned as it is).

### `register_nuclei`

```python
register_nuclei(
    fixed_path, moving_path, out_dir, geojson=None, no_crop=False, fixed_kind=None, moving_kind=None,
    fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
    cache_dir=None, workers=None, affine_dir=None, refit_all=False, qc_max_nuclei=100000,
    matcher_diagnostic=True, reuse_measurements=True, stage2=True, modality=None, mapping=None,
    allow_unverified=False, nuclei=None, in_px_um=None, **params)
```

Register the moving image (H&E, CODEX, IHC ...) onto the fixed one (usually a Xenium run), down to single nuclei.

`geojson`: sample polygons, one affine per sample, stitched into one transform (not used with `no_crop`); their
coordinates are full-resolution pixels of the fixed image, `in_px_um` um each (default 0.2125, a Xenium pixel, or the
fixed image's own pixel size when it is no Xenium run). `mapping`: CSV that gives these polygons their sample ids
(`tissue.mapping`; the named polygons are written to `out_dir/samples.geojson`). `nuclei`: folder with the nucleus
outlines of the fixed image in the Xenium layout; needed when the fixed image is no Xenium run
(`registration.nucleus_masks`). `modality`: 'he' | 'codex', default from the images. `affine_dir`: reuse the output of
an earlier affine step. `params` override the settings of the cross-stain recipe (`cross_stain.DEFAULTS`); the same-stain
recipe has none, so it leaves them out with a warning.
`reuse_measurements`: a run in the folder of an earlier one uses each of its finished steps again whose inputs are still
the same; False measures everything anew.

Writes to `out_dir`: `affine/`, `stage2/` (the final transform, input of `export-final`), the transform before
it (`transform/` or `stage1/`) and `nucleus_registration.json`. Returns (result, QC table or None, report).

### `segment_nuclei`

```python
segment_nuclei(source, out_dir, diameter_um=5.0, workers=None)
```

Find the nuclei of an `ImageSource` in its nuclear channel and write them to `out_dir`. `diameter_um`: typical
diameter in the section; a smaller value splits dense nuclei better, a larger one keeps big nuclei in one piece. Returns a
summary.

### `load_result`

```python
load_result(out_dir)
```

Load a saved transform (accepts the output dir or its transform/ folder; a `RegistrationResult` is returned as it is).

### `RegistrationResult`

```python
RegistrationResult(
    op, field, fixed_extent_um, moving_extent_um, moving_px0_um, fixed_px0_um, preset='', stages=<factory>,
    timings=<factory>, orientation_scores=<factory>, transform_maps=<factory>, qc=<factory>,
    refinement=<factory>, prealign=<factory>, samples=<factory>)
```

The transform T: fixed um -> oriented-moving um, plus what is needed to apply it.

**`.to_moving_um(x_um, y_um)`** — Fixed-frame um -> ORIGINAL moving-image um (orientation undone).

**`.to_moving_px(x_um, y_um, px_um=None, shift_um=(0.0, 0.0))`** — Fixed-frame um -> continuous moving pixel coords (edge-based) at `px_um` um/px (default: the moving image's scale0 pixel size). `shift_um` is the (x, y) grid shift of a calibrated pyramid level (`Image.shift_um`); scale0 has none.

**`.fingerprint()`** — A short text that changes when the transform changes: it tells whether something was measured under this one.

**`.save(out_dir)`** — Write the transform bundle to `out_dir/transform`: field.npz and transform.json. Returns that folder.

### `compose_field`

```python
compose_field(residual, global_res)
```

Total displacement of `T(p) = T0(p + D_r(p))` on the nodes of `residual`.

`residual` maps fixed p to a point q of the pre-warped moving image (which lives in the fixed
frame); `T0` is the global transform (to the oriented moving frame), so the composition is
evaluated by moving to q first and then applying T0 there. Returns (dx, dy) of T(p) - p.

### `DisplacementField`

```python
DisplacementField(dx, dy, spacing_um, origin_um)
```

Shifts in um on a regular grid of nodes, bilinear in between. Call it with fixed um (x, y) to get moving um.

**`.resampled(spacing_um)`** — The same field on a finer (or coarser) node grid of `spacing_um`, bilinearly interpolated; same origin and extent. Used before a local correction that varies faster than the nodes (default 20 um) allow.

**`.extended(box_um)`** — The field on a larger node grid that covers `box_um` = (x0, y0, x1, y1). Outside the present nodes it goes on as the affine that fits the field best (a clamped displacement would drop the rotation and scale there); inside it does not change.

## Export

### `export_final`

```python
export_final(
    xenium_dir, target, stage2_dir, out_dir, anchor_dir=None, slide='slide', target_kind=None,
    target_px_um=None, canonical_dir=None, workers=None, samples_geojson=None, archive=True, mapping=None,
    allow_unverified=False, target_channel=None, target_name=None, xenium_stains=None, images=None,
    refine_cells=True, registration_check=None, **params)
```

Cells, transcripts, protein and images of one slide on the pixel grid of `target`: one SpatialData archive per slide
and per sample, with tables, QC, figures and a report.

`target`: the image whose pixel grid everything is written on, kept as it is: an H&E, a CODEX / IF image, or the Xenium
run itself. `stage2_dir`: the stored tissue transform (Xenium um -> target um; None when the target is the Xenium run).
`target_channel`: its nuclear channel (default: hematoxylin, or the channel named like a nuclear stain).
`target_name`: names the table with the target's protein intensities, `<target_name>_protein` (default: codex).

`refine_cells`: per-cell shifts. `anchor_dir`: a cell-anchor run on that transform (with `independent.json`); if None it
is run here into `out_dir/cell_anchor`. `canonical_dir`: Xenium masks of an earlier export of the same run.

`xenium_stains`: also move the staining images of the Xenium run onto the target: 'all', or a list of channel names.
They become the image `xenium_stains`; the table `xenium_protein` holds their intensity per cell, measured on the
original pixels with Xenium's own masks. `images`: {name: (path or `ImageSource`, transform)}, further images that
were registered to the same Xenium run (transform: Xenium um -> image um); a fluorescence image also gets a table
`<name>_protein`, measured on the stage-2 masks (NaN for a cell outside that image).

`samples_geojson`: sample polygons (`in_px_um` um per unit, Xenium frame; 0.2125 = Xenium pixels): every cell gets the
sample of the first polygon containing its centroid, and (with two or more samples) one
`samples/<slide>__<sample>.zarr.tar.gz` is cut per sample (its box + `margin_um` on the target grid; the tables keep the
sample's cells). `mapping`: CSV that gives the polygons their sample ids (`tissue.mapping`); polygons with the same
sample id are one sample. The polygons are kept in `out_dir/samples.geojson`.

`archive`: pack the whole-slide zarr as `<slide>.zarr.tar.gz` (the directory is removed). `registration_check`: the
verdict of `slidereg register` by image name, for the report. `params` override `FINAL`.

Run again with the same `out_dir`, it goes on after an interruption and adds samples, stains or images that are new;
what an export holds stays in it. A folder that was made from another slide, transform or setting is refused
(`export.folder`). Returns the QC report.

### `export_registered`

```python
export_registered(registration, out_dir, target=None, images=None, target_channel=None, **options)
```

`export_final` with its inputs taken from a registration: everything on the grid of `target` (a name; default: the
fixed image). `images`: names of the further images to move onto it (default: all). The Xenium run gives cells and
transcripts. `options` go to `export_final`.

### `export_images`

```python
export_images(registration, out_dir, images=None, onto=None, channels=None, downsample=1, workers=None)
```

Write registered images on one pixel grid as pyramidal OME-TIFFs, `<name>_on_<onto>.ome.tif`.

`images`: names (default: all but `onto`); `onto`: the image whose grid is used (default: the fixed one);
`channels`: only these channels of the multichannel images; `downsample`: a grid that many times coarser. A file that is
there already is kept, and written again only if the registration or the source image has changed; one with other channels or
on another grid is an error. Returns {name: file, channels, pixel size, shape, verdict of the registration}; there is a verdict
for each image with the fixed one, not for two others.

### `export_explorer`

```python
export_explorer(
    source, out, cells='final', annotation=None, groupings=('sample_id', 'qc_contrast_status'),
    run_name=None, transcripts=True, workers=None)
```

Write a Xenium Explorer folder `out` from a final archive (`.zarr.tar.gz`) or an unpacked `.zarr`. An Explorer folder
that was written there before is replaced.

`cells`: "final" (after cell refinement) or "stage2" (as registered) polygons and transcript positions.
`annotation`: CSV with a `cell_id` column; every other column becomes a cell grouping (missing cells:
"Not annotated"). `groupings`: cell-table columns added as groupings when they have more than one value. An archive without
transcripts of genes gives a folder without transcripts.
Returns a summary dict (also written to `out/explorer_export.json`).

## Tissue pieces and samples

### `segment_tissues`

```python
segment_tissues(
    tiff, out='tissues.geojson', margin_um=20.0, min_area_um2=250000.0, max_hole_um2=250000.0,
    threshold=None, workers=None)
```

Outline every tissue piece of a Xenium morphology TIFF and write `out` (GeoJSON), for manual review.

`tiff`: one morphology TIFF / OME-TIFF (z-stacks are maximum-projected; several channels in the file are all
used). `margin_um`: margin around the tissue (two working pixels if the TIFF has no pixel size). `min_area_um2`: a
smaller fragment is part of the piece within 20 um of it, or ignored if there is none. `max_hole_um2`: larger holes stay
open. `threshold`: tissue threshold in image counts (default: from the background of each channel).

Pieces are numbered 001, 002, ... from top to bottom, then left to right (`classification.name`). `review` is
true where a contact is doubtful: mostly two possible pieces kept as one. Returns the FeatureCollection.

### `edit_tissues`

```python
edit_tissues(
    geojson, tiff=None, split=None, merge=None, out=None, min_area_um2=250000.0, renumber=True,
    workers=None)
```

Correct the polygons of `segment_tissues` after the review: cut some, merge others.

`split`: {piece: number of tissues in it}, e.g. `{"003": 2, "069": 3}`; needs `tiff`, the morphology TIFF. The
cuts join notches of the outline along the darkest way and leave no part below `min_area_um2`. `merge`: groups
of pieces, e.g. `[("010", "011"), ("020", "021", "022")]`. Merged polygons that do not touch stay separate polygons
with the same number. All numbers are those of the input file, and each can be used once.

The other outlines are not changed. `renumber` numbers all pieces again from top to bottom; with False only the
new pieces get other names (`003-1`, `003-2`; a merged piece keeps the first name). The review flag of an edited
piece is cleared, or set if a cut had no notches to go by. Writes `out` (default: <input>_edited.geojson) and
returns the FeatureCollection.

### `map_tissues`

```python
map_tissues(geojson, tiff, out, drawing=None, sample_ids=None, readers=3, run=True, model=None, workers=None)
```

Make, or redraw, the mapping file of a slide in the folder `out`.

`drawing`: photo or scan of the hand drawing (png, jpg, tiff). `readers` independent AI readers propose the ids
with the Claude Code CLI (`claude`); the images are sent to that service. `run=False`: only the input images and the
prompt are written, and readings saved by hand in `out/readings/*.json` are used. `sample_ids`: text file with the
ids expected on the slide, one per line; the readers do not see it.

An existing `mapping.csv` is never overwritten: running again redraws the figure from it. Returns a summary.

### `apply_mapping`

```python
apply_mapping(geojson, mapping, out=None, allow_unverified=False)
```

The polygons of `geojson` named by sample id (the number is kept as `piece`); pieces without an id are left out.
Pieces of one sample stay separate polygons with the same name. Writes `out` when given, returns the collection.

## Images

### `ImageSource`

```python
ImageSource(path, channel=None, px_um=None, kind=None)
```

One image and how to read it. Only `path` is needed when the file states its pixel size and names its channels.

**`.levels(cache_dir=None, workers=None)`** — Every pyramid level (`Image`), finest first.

**`.full()`** — The full-resolution level.

**`.near(target_um, cache_dir=None, workers=None)`** — The level closest to `target_um` um/px, its grid shift against level 0 measured (`Image.calibrate`).

**`.load(target_um, cache_dir=None, workers=None)`** — The registration channel at the level closest to `target_um`, normalised (`Level`).

**`.with_nuclear_channel()`** — The same image with its nuclear channel chosen, by name; a channel that was given is kept and checked.

**`.identity()`** — What makes this the same image in a later run, wherever its file lies by then.

### `Pair`

```python
Pair(fixed, moving, nuclei=None)
```

A moving image to register onto a fixed one, and the nucleus outlines of the fixed image.

**`.with_channels(fixed, moving)`** — The same pair with these channels where none was chosen.

**`.check_transform(res, folder=None)`** — Stop when the transform `res` was made for images of another size or pixel size. `folder`, where it was read from, may name the files (`stage2.json`): a warning when they were others.

**`.identity()`** — `ImageSource.identity` of both images, and which nuclei outline the fixed one.

### `open_pyramid`

```python
open_pyramid(path, kind=None, pixel_size_um=None, cache_dir=None, workers=None)
```

Open every pyramid level of an image as a list of `Image` (finest first).

kind: 'xenium' (Xenium output dir, morphology_focus), 'qptiff' (Akoya/PhenoCycler), or
'tiff' (any tifffile-readable file: OME-TIFF, pyramidal TIFF, SVS/NDPI via tifffile).
pixel_size_um overrides the pixel size read from the file (needed for most H&E TIFFs).
cache_dir: for a huge single-level RGB image (an H&E scan without a pyramid), build once (or
reuse) a mean-pooled pyramid there (`pyramid_cache`); its levels are appended to the result.

### `Image`

```python
Image(
    data, px_um, px0_um, shape0, channel_names, rgb=False, level=0, path='', kind='', shift_um=(0.0, 0.0),
    calibrated=False, pyramid=None, _keepalive=None)
```

One pyramid level of a (possibly huge) image: windowed (C, Y, X) access plus geometry.

**`.calibrate(channel=0, n=12, win=256, seed=0)`** — Measure and store the pixel-grid shift of this level relative to level 0, and check its scale.  Coarser pyramid levels are not always mean-pooled from level 0: Xenium's, for example, are subsampled, which shifts the grid by (f - 1) / 2 full-resolution pixels (0.7 um at 1.7 um/px). Registering on such a level without correcting for it bakes the shift into the transform. Measured with phase correlation against mean-pooled level-0 windows on tissue; the median over windows is stored in `shift_um` (x, y). Level 0 is 0 by definition. The same windows also check the level's pixel size (`px_um`): if the offset grows with position (a mis-stated scale), `px_um` is corrected with a warning; see `measure_level_shift`. Returns the shift.

**`.read(channel, r0=0, r1=None, c0=0, c1=None, black=None)`** — Float32 2D window of one registration channel (see `channels`). `black`: the value for black areas of a colour image (`channels.is_black`), which would count as the strongest stain.

**`.dask()`** — The whole level as a (C, Y, X) dask array, exactly as stored in the file (no resampling).

### `load_level`

```python
load_level(
    path, kind=None, target_um=0.85, channel='DAPI', pixel_size_um=None, calibrate=True, cache_dir=None,
    workers=None)
```

Read one registration channel at the pyramid level closest to `target_um` um/px.

Returns a normalised 2D `Level`. `channel` may be a channel name/index or, for RGB (H&E),
'hematoxylin' | 'gray_inv' | 'gray' | a callable. `calibrate` measures the level's pixel-grid
shift against level 0 (see `Image.calibrate`); leave it on unless the level is known to be
exactly mean-pooled.

### `Level`

```python
Level(
    array, spacing_um, px0_um, shape0, level=0, shift_um=(0.0, 0.0), tissue=None, origin_um=(0.0, 0.0),
    crop=False)
```

A 2D (Y, X) float32 image in [0, 1] plus the geometry needed to go back to scale0.

`spacing_um` is um/px of *this* array; `px0_um` and `shape0` describe the full-resolution
image it was taken from, so pixel coordinates at scale0 can be recovered.

**`.tissue_mask(smooth_um=40.0)`** — Bool (Y, X) tissue silhouette: the stored mask (RGB images), else Otsu of the blurred channel (fluorescence: nuclei-dense tissue vs dark background).

### `robust_normalise`

```python
robust_normalise(arr, lo=1.0, hi=99.5)
```

Percentile clip to [0, 1] (computed on non-zero pixels). Tames hot pixels for MI.

### `load_xenium_polygons`

```python
load_xenium_polygons(xenium_dir, boundaries='cell', per_nucleus=False)
```

Xenium cell (or nucleus) boundaries as a GeoDataFrame in Xenium um, with a `cell_id` column
(the same ids also label the index, so `gdf.loc[cell_id]` works).

Reads `cell_boundaries.parquet` directly (vertices of a cell are consecutive rows). One or two cells in a hundred have
several nuclei. By default there is one row per cell, and the vertices of its nuclei follow each other in one ring: right
for a position per cell. `per_nucleus=True` gives one row per nucleus: right for drawing.

## Archives

### `open_zarr_targz`

```python
open_zarr_targz(path, tmpdir=None, clean=False, workers=None)
```

Open a `.zarr.tar.gz` made by slidereg (or any tar.gz holding one zarr directory).

First checks `$TMPDIR` for an already-extracted copy of this exact archive (same path, size
and modification time) and reuses it; otherwise extracts the archive there. The extracted copy
stays in `$TMPDIR` for later reads unless `clean=True` (removed when used as a context
manager) or `ZarrArchive.clean()` / `clear_zarr_cache()` is called. `with open_zarr_targz(file) as archive`:
`archive.path` is the extracted zarr.

### `build_zarr_targz`

```python
build_zarr_targz(build, out_path, tmpdir=None, level=1, workers=None)
```

Call `build(zarr_dir)` to write a zarr into a temp dir, pack it as `out_path` (a
`.zarr.tar.gz`) and copy only that archive to its destination. Returns `out_path`.

### `clear_zarr_cache`

```python
clear_zarr_cache(tmpdir=None)
```

Remove every extracted zarr that `open_zarr_targz` left in the temp dir.

## The affine step alone

### `register`

```python
register(
    fixed, moving, preset='dapi_affine', stages=None, orientation='preset', field_spacing_um=None, qc=True,
    out_dir=None, overrides=(), prealign=None, save=True)
```

Register `moving` onto `fixed` with elastix.

`preset`: name or `Preset`; gives the stages and how to find the orientation. `stages`: list of `Stage` objects
(or dicts) instead of the preset's. `orientation`: 'preset', 'auto' (try the 8 flips and rotations), None or 'none' (as it
is), or `(transpose, k)`. `overrides`: `["affine.iters=500", ...]` on top of the stages. `field_spacing_um`: node
spacing of the saved field; default 20 um, or a sixth of the last B-spline grid. `qc`: compare patches through the saved
field and store the result in `result.qc`. `prealign`: find the orientation and a first translation from the tissue
silhouettes and the nuclear density before elastix starts (default: as the preset says, and always when the moving image shows
only a part of the fixed one); needed where elastix alone would lock onto a similar-looking structure, as H&E against DAPI on
a slide with many alike sections. `save`: False leaves only elastix's log in `out_dir`.

### `register_paths`

```python
register_paths(
    fixed_path, moving_path, preset='dapi_affine', out_dir=None, fixed_kind=None, moving_kind=None,
    fixed_channel=None, moving_channel=None, target_um=None, fixed_pixel_size_um=None,
    moving_pixel_size_um=None, refine=None, workers=None, cache_dir=None, **kwargs)
```

`register_pair` for two paths.

### `register_pair`

```python
register_pair(
    pair, preset='dapi_affine', out_dir=None, target_um=None, refine=None, workers=None, cache_dir=None,
    **kwargs)
```

Load both images of a `Pair` at the preset's registration resolution, then `register`, a second time if the first
alignment does not fit.

Channels and target pixel size default to the preset's; `kwargs` go to `register`. `refine` (default: the preset's)
removes the global sub-pixel offset left by registering at a coarse level, measured at full resolution
(`qc.windows.refine_translation`). `cache_dir` (default: `out_dir/cache`) is where a reduced pyramid of a huge
single-level RGB image is built once.

### `register_samples`

```python
register_samples(
    fixed_path, moving_path, geojson, out_dir, preset='he_dapi_affine', fixed_kind=None, moving_kind=None,
    fixed_channel=None, moving_channel=None, fixed_pixel_size_um=None, moving_pixel_size_um=None,
    **options)
```

`register_pair_samples` for two paths.

### `register_pair_samples`

```python
register_pair_samples(
    pair, geojson, out_dir, preset='he_dapi_affine', in_px_um=0.2125, global_target_um=None,
    target_um=None, margin_um=300.0, blank_margin_um=40.0, feather_um=150.0, parallel=None, workers=None,
    min_contrast_gain=0.0, n_check=300, cache_dir=None, only=None)
```

Register every sample polygon separately and return one stitched whole-slide result (the per-sample affine of
`register-nuclei --geojson`). `in_px_um`: um per unit of the polygon coordinates. `global_target_um`: pixel size of the
registration of the whole slide that comes first (default 1.7, for a piece below 2 mm that of the preset).

`parallel`: samples registered at the same time (processes; default `workers // 3`); each gets `workers // parallel`
threads. `only`: just these sample names. Writes to `out_dir`: `global/`, `samples/<name>/` and the stitched transform
(`transform/`).

### `stitch`

```python
stitch(global_res, results, geoms_by_name, feather_um=150.0, exclude_neighbours=True)
```

One whole-slide result: the global field, replaced inside each accepted sample's polygon by that
sample's field (full weight inside, linear blend to the global field across `feather_um` outside;
weights are normalised where two samples' bands overlap, the global field takes the remainder).
With `exclude_neighbours` (default) a sample's weight is zero inside every OTHER polygon, so a
neighbour closer than `feather_um` can never act inside a polygon (nor inside one that fell back
to the global field).

### `Preset`

```python
Preset(
    name, description, stages, target_um=0.85, orientation=None, fixed_channel=0, moving_channel=0,
    refine=False, prealign=False, notes='')
```

A recipe for elastix: its stages, the pixel size to work at, and how to find a first position.

### `get_preset`

```python
get_preset(name)
```

A fresh copy of a preset (safe to modify).

### `list_presets`

```python
list_presets()
```

{name: `Preset`} of the recipes of the affine step.

## Threads

### `default_workers`

```python
default_workers()
```

Threads to use: SLURM_CPUS_PER_TASK, else PBS_CPUS (also PBS_NCPUS, NCPUS, PBS_NUM_PPN),
else the cores this process may use (`usable_cpus`).

### `set_workers`

```python
set_workers(n=None)
```

Set the ITK/elastix thread count (and return the worker count for the thread pools).

Safe to call at any time: before itk is imported it sets the environment variable, afterwards
it also updates ITK's global default. `None` uses `default_workers()`.
