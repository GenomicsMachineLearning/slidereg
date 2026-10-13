# Python API

Everything the command line does is available from Python. Terms such as *fixed*, *moving*, *stage* and *preset* are
explained in [Concepts](concepts.md).

```python
import slidereg as sr
```

## The workflow

```python
# both modalities: affine -> B-spline -> fine B-spline, then cell refinement + export (H&E shown; CODEX: no pixel size)
res, qc_table, rep = sr.register_nuclei(xenium_dir, "he.tif", "out/registration", geojson="samples.geojson",
                                        moving_pixel_size_um=0.25, workers=12)     # modality from the image
qc = sr.export_final(xenium_dir, "he.tif", "out/registration/stage2", "out/final_export", slide="slide1",
                     target_px_um=0.25, samples_geojson="samples.geojson", workers=12)
```

`export_final` returns the QC report (also in `OUT/qc/refinement_qc.json` and `OUT/REPORT.html`); keyword arguments
override `slidereg.finalexport.FINAL` (e.g. `r_gap_um=1.0`, `null_ratio_min=2.0`, `contrast_fail_quantile=0.05`,
`archive=True`). The per-cell proposals can be made on their own: `sr.run_cell_anchor(xenium_dir, target, stage2_dir,
out_dir, preset="he_dapi_affine")` (H&E; `"xenium_codex"` for DAPI vs DAPI), then `sr.evaluate_independent(...)`.
`register_nuclei` returns `(transform, per-nucleus QC table or None, report)`; the lower-level pieces are
`sr.register_paths(..., preset=...)` (one intensity-based registration) and `sr.register_codex_two_stage(...)` (the two
nucleus B-splines on top of an existing DAPI-vs-DAPI transform).

Reading an export:

```python
import spatialdata as sd

with sr.open_zarr_targz("out/final_export/slide1.zarr.tar.gz") as arc:   # extracted once into $TMPDIR, reused
    sdata = sd.read_zarr(arc.path)
```

The relaxation itself is a pure function on label arrays (`slidereg.finalexport.relax_window`), handy for testing
other rules on small windows.

## One call

```python
res = sr.register_paths(
    fixed_path, moving_path,
    preset="xenium_codex",        # name or sr.Preset
    out_dir="run1",               # writes run1/transform/...; optional
    fixed_channel=None, moving_channel=None,    # default: the preset's
    target_um=None,               # registration pixel size; default: the preset's
    # forwarded to register(): overrides=["bspline.grid_um=60"], orientation="auto", qc=True, ...
)
```

## Step by step (tune and re-run)

```python
fixed  = sr.load_level(xenium_dir, target_um=0.85, channel="DAPI")
moving = sr.load_level(qptiff,     target_um=0.85, channel="DAPI")

stages = [
    sr.Affine(coarsest_um=50),
    sr.BSpline(grid_um=90, bending_weight=2.0, iters=400),
]
res = sr.register(fixed, moving, stages=stages, orientation="auto")
```

`load_level` reads one registration channel at the pyramid level nearest `target_um` and returns a
`Level` (a normalised 2D array plus its geometry). You can build a `Level` yourself from any array:
`sr.Level.from_array(arr, spacing_um=0.5)`.

### `register(fixed, moving, preset=..., stages=None, orientation="preset", ...)`

| argument | meaning |
|---|---|
| `preset` | name or `Preset`: default stages, orientation handling |
| `stages` | list of `Stage` objects (or dicts) replacing the preset's stages |
| `orientation` | `"preset"` (default), `"auto"`, `None`/`"none"` (identity), or `(transpose, k)` |
| `overrides` | `["bspline.grid_um=60", ...]`, applied on top of the stages |
| `field_spacing_um` | sampling of the saved field; default `min(20, finest B-spline grid / 6)` µm |
| `qc` | run the coarse QC and store it in `res.qc` |
| `out_dir` | if given, writes the bundle and elastix logs |

Returns a `RegistrationResult`. Reload a saved one with `sr.load_result("run1")`.

## Stages

`Translation`, `Rigid`, `Similarity`, `Affine` (linear) and `BSpline`. They are dataclasses; see
the [parameter reference](parameters.md). A custom registration is just a list:

```python
sr.register(fixed, moving, stages=[sr.Rigid(coarsest_um=100), sr.Affine(), sr.BSpline(grid_um=200)],
            orientation=None)
```

Any elastix key not covered by a field can be passed with `extra`:

```python
sr.Affine(extra={"MaximumStepLength": 2.0, "SP_alpha": 0.6})
```

Stages, presets and overrides are plain data: `stage.to_dict()` and `sr.stages_from_dicts([...])`
round-trip, which is how they are stored in `transform.json` and read from YAML.

## Applying a result

```python
res.to_moving_um(x_um, y_um)          # arrays, fixed um -> ORIGINAL moving um
res.to_moving_px(x_um, y_um)          # ... -> moving pixels (scale0, or pass px_um=)

sr.transform_points(xy_um, res, to="px")        # (N, 2) array in, (N, 2) out
gdf = sr.load_xenium_polygons(xenium_dir)       # GeoDataFrame in Xenium um
sr.transform_polygons(gdf, res, to="px")        # any geometry type

moving_levels = sr.open_pyramid(qptiff)         # list of sr.Image, finest first
sr.warp_image(moving_levels[0], res, "codex_in_xenium.zarr", out_px_um=0.5,
              channels=["DAPI", "CD45"])
sr.warp_labels(label_image, res, "labels_in_xenium.zarr")     # nearest neighbour
```

`warp_image(image, res, out_zarr, out_px_um=None, channels=None, order=1, tile=4096, workers=8,
dtype=None)`: `order=1` is bilinear, `order=0` nearest. `tile` must be a multiple of 1024 (or
smaller than 1024); each worker thread writes whole tiles.

An `Image` (from `open_pyramid` or built by hand) is `(C, Y, X)` array-like data plus pixel size and
channel names, so numpy arrays and zarr arrays both work:

```python
sr.Image(data=arr[None], px_um=0.5, px0_um=0.5, shape0=arr.shape, channel_names=["labels"])
```

## Annotations, TIFF and zarr archives

```python
# GeoJSON annotations (e.g. sample polygons drawn on the Xenium image) -> H&E pixels
sr.transfer_geojson("samples.geojson", "samples_on_he.geojson", result,
                    in_unit="px", in_px_um=0.2125, to="px", max_edge_um=50, xenium_dir=xenium_dir)

# which polygon is every point in?
names, n_overlapping = sr.assign_points_to_polygons(x_um, y_um, "samples.geojson", in_px_um=0.2125)

# cell outlines on the H&E with the Xenium cell id (column "cell_id") and centroid x_px, y_px
cells = sr.transform_polygons(sr.load_xenium_polygons(xenium_dir), result, to="px")
cells.to_parquet("cells_on_he.parquet", index=False)

# the H&E (or any image) in Xenium coordinates, as a pyramidal OME-TIFF
img = sr.open_pyramid("he.tif", pixel_size_um=0.25)[0]
sr.write_tiff_in_fixed_frame(img, result, "he_in_xenium.ome.tif", quality=90)   # compression="zlib" = lossless

# zarr outputs as one .zarr.tar.gz (built in $TMPDIR, only the archive is copied)
sr.warp_image(img, result, "he_2um.zarr.tar.gz", out_px_um=2.0)
with sr.open_zarr_targz("he_2um.zarr.tar.gz") as z:         # reuses an extracted copy if present
    window = z.zarr[:, 0:1000, 0:1000]
sr.clear_zarr_cache()
```

`write_tiff_in_fixed_frame(image, result, out_path, out_px_um=None, channels=None, compression=None,
quality=90, tile=512, pyramid=True, workers=None, tmpdir=None)`: `compression=None` means JPEG for RGB and
lossless for multichannel. `open_pyramid(path, pixel_size_um=..., cache_dir=...)` builds reduced copies of
a huge single-level RGB image once (`cache_dir`), and `register_paths` does that for you (default
`out_dir/cache`).

## Deprecated

`register_samples` as a stand-alone workflow, `export_samples_spatialdata` / `open_sample_targz`, `find_tissue` /
`split_sample`, `refine_local`, `autotune`, `write_cell_case_table` and `make_overview_figure` still work but warn; see
[deprecated/](deprecated/README.md) for what replaced each.

## Pre-alignment

```python
from slidereg.prealign import prealign
pa = prealign(fixed_level, moving_level, orientation="auto", grid_um=20.0, min_overlap=0.6)
pa.op, pa.t_um, pa.score, pa.peak_ratio        # orientation, translation (um), clarity of the match
```

`register(..., prealign=True)` (default on for `he_dapi_affine`) uses it before elastix: it matches the
tissue **silhouettes** of the two images (Pearson correlation over the overlap, FFT-based) to find the
orientation and translation, moves the starting point there, and lets elastix refine. `peak_ratio` is the
best score divided by the best score farther than 4 mm away; below about 1.3 the silhouettes do not
determine the alignment uniquely.

## Threads

```python
sr.default_workers()      # what will be used: SLURM_CPUS_PER_TASK, else PBS_CPUS, else the usable cores
sr.set_workers(8)         # elastix's thread count (works before or after itk is loaded); returns 8
```

`workers=` is also accepted by `register_paths` (for its refinement step), `warp_image`, `warp_labels`,
`transform_points`, `transform_polygons`, `run_fine_qc`, `fine_patch_qc` and `refine_translation`;
`None` means `default_workers()`. Elastix's own thread count is global: set it with `set_workers`.

## Exporting

```python
sr.export_transform(res, "exports", formats=("h5", "nifti"), frame="original")
```

```python
import SimpleITK as sitk
tx = sitk.ReadTransform("exports/transform_original.h5")     # fixed um -> moving um
# images need spacing = pixel size in um and origin = spacing / 2 (see conventions.md)
```

## H&E channels

For RGB images the channel is `"hematoxylin"` (colour deconvolution), `"gray_inv"` (1 − luminance)
or `"gray"`, or any callable that takes an RGB `uint8` block `(h, w, 3)` and returns a 2D float
array:

```python
he = sr.load_level("he.svs", target_um=1.7, channel=lambda rgb: 255 - rgb[..., 1],
                   pixel_size_um=0.25)
```
