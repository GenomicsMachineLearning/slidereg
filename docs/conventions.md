# Conventions

This page is the technical reference: coordinate systems, what the output files contain, and one
subtle data issue (pyramid-level alignment) that `slidereg` handles for you. You do not need it to run
the standard workflow; read it if you want to use the output in your own code or other software.

## Fixed and moving

- **fixed** = the reference image; its frame is the output frame of `warp`.
- **moving** = the image that is mapped onto the fixed one.
- The transform **T maps fixed → moving**: for a point `p` in the fixed image, `T(p)` is where the
  same structure is in the moving image. This is what you need to
  - move points/polygons fixed → moving (evaluate T at each vertex), and
  - resample the moving image into the fixed frame (for each fixed pixel, sample the moving image
    at T(pixel)).
- There is no inverse. To move things moving → fixed, register the other way round.

For Xenium ↔ CODEX the usual choice is fixed = Xenium DAPI, moving = CODEX DAPI, so Xenium cell
polygons land on the CODEX image and CODEX channels can be resampled into the Xenium frame.

## Units and pixels

- Physical coordinates are **micrometres, edge-based**: pixel (0, 0) spans [0, px] in both axes,
  its centre is at px/2. This matches Xenium `cell_boundaries` and spatialdata.
- `x` is the column direction, `y` the row direction (image row 0 at the top).
- When you give an image to ITK/SimpleITK yourself, use spacing = pixel size in µm and
  **origin = spacing / 2**, so ITK physical coordinates equal these edge-based µm.
- Pixel outputs (`to="px"`, `to_moving_px`) are continuous edge-based pixel coordinates at the
  moving image's full resolution (scale0) unless you pass `px_um`.

## Orientation

Different platforms store the same tissue rotated or flipped. Before elastix, the moving array is
put through one of the 8 orientations of the square (D4):

    oriented = rot90(arr.T if transpose else arr, k)        # np.rot90, counter-clockwise

`op = (transpose, k)` is stored in the result. `res.to_moving_um` undoes it, so everything you get
from the API refers to the **original** moving image. The affine step of `register-nuclei` searches the
8 options; the generic elastix recipes (`affine_only`, `rigid_only`) assume identity unless you pass `orientation=`.

## The transform bundle

Every registration step (`register-nuclei`: `affine/`, `stage1/`, `stage2/`) writes a `transform/` bundle:

| file | content |
|---|---|
| `transform.json` | orientation, extents, pixel sizes, stages that were run, timings, coarse QC, elastix parameter maps |
| `field.npz` | T sampled as a displacement field on a coarse grid (default 20 µm): `T(p) = p + D(p)`, bilinear. The only thing the apply commands need. |
| `elastix/TransformParameters.N.txt` | the elastix parameter file of each elastix stage. **Not the whole transform:** the B-splines, refinements and per-sample stitching change `field.npz` only, so these files describe only the elastix stages (the affine). Do not use them with transformix for a refined or stitched result. |

**`field.npz` is authoritative:** it is what every later step and the pictures use (`transform.json →
field_is_authoritative` repeats this).

The field is sampled at 20 µm (or a sixth of the finest B-spline grid, if smaller). The B-spline
control grid is ≥ 100 µm in the shipped presets, so bilinear sampling of the field is far more
accurate than a pixel.

## Pyramid levels are not always aligned (grid calibration)

Registration runs on a coarse pyramid level (≈1 µm/px), but the *true* geometry is that of level 0.
A level that was **subsampled** instead of mean-pooled has its pixel grid shifted by up to
(f − 1)/2 full-resolution pixels. Measured against mean-pooled level 0 on a Xenium run:

| Xenium level | µm/px | grid shift (x = y) |
|---|---|---|
| 1 | 0.425 | −0.09 µm |
| 2 | 0.85 | −0.29 µm |
| 3 | 1.7 | −0.71 µm |

The CODEX qptiff levels of the same dataset are exact (0). If this is ignored, the transform
inherits the shift: registered at Xenium level 2 it was 0.7–1 µm off against the full-resolution
images.

`slidereg` therefore **measures** each level it uses (`Image.calibrate()`): phase correlation of the
level against mean-pooled level-0 windows on tissue, median over ~12 windows, stored as
`shift_um` (true pixel-centre position minus the assumed `(i + 0.5) · spacing`). The shift enters the
ITK image origin during registration and the pixel ↔ µm conversions in `qc` and `warp`. It is cached
per file and level, logged at INFO (`level 2 (0.850 um/px) grid shift vs level 0: ...`), and a warning
is issued if a level is too coarse (> 16× level 0) or the windows disagree, in which case 0 is used.
Level 0 is 0 by definition. This also covers H&E SVS/NDPI pyramids, whose conventions vary.

**Level pixel size.** A level's pixel size is `f · px0`, where f is the whole-number downsample factor
(usually 2^k) snapped from the shape ratio. It is not the shape ratio itself: shapes are rounded, and some
writers also crop each level's edge. An iSyntax → OME-TIFF H&E has 99842 px at level 0 and 24954 px at 4×
(not 24960). Its shape ratios mis-state levels 2–3 by 0.03–0.06%, which is 6–14 µm across a 2 cm slide. In
practice the samples far from the image origin then failed to register while the rest were fine. Cropped
levels are logged once per file (`pyramid levels ... are whole-number downsamples cropped at the edge`).
`Image.calibrate()` also checks the scale against the image content: under the stated pixel size, the
offsets of its windows must not grow with position. If they would move points by more than a quarter of a
level pixel across the level, the pixel size is corrected and a warning is logged
(`stated pixel size is off by ...; corrected to ...`). The INFO line reports the measured scale error as
`scale check ±x%`.

## H&E images without a pyramid (the cache)

Some H&E scans are a single huge level (for example 108147 × 57347 px, 18.6 GB,
uncompressed). Registration needs a ~1–2 µm per pixel copy, so `slidereg` streams the image once in row
blocks, mean-pools it and stores levels at 1, 2, 4 and 8 µm per pixel (for a 0.25 µm scan) as `.npy`
files plus a `cache.json` in `cache/` (about 1.5 GB). Later runs map them back from disk. The cache is
tied to the source file (path, size, modification time) and pixel size, so a changed file rebuilds it.
Mean pooling is exactly centred and the pixel size of each level is exactly `factor × px0`, so these
levels need no grid-shift calibration. Overlays and QC still read windows from the original file.

## Silhouette pre-alignment

The H&E affine step first matches tissue silhouettes before elastix.
For RGB images the tissue is everything clearly different from the most common colour (the slide
background, often tinted); for fluorescence it is the blurred channel above an Otsu threshold. The
score is the Pearson correlation of the two silhouettes over their overlap, where the overlap must cover
at least 60% of the fixed image's *area* (an area rule, so tiny overlaps where a few blobs coincide
cannot win). Translation `t` means: a fixed point `p` corresponds to the moving point `p + t`. The
first stage then starts there (its own initialisation is switched off), and `t` is added back to the
saved field.

## Cell ids and label masks (`export-final`)

* `label_id` = row + 1 of the Xenium `cells.parquet` = the value of the cell in Xenium's own `cells.zarr.zip` masks. Every
  label mask, polygon, transcript and table row carries `label_id` and the string `cell_id`; nothing is renumbered.
* Native nucleus labels use a different numbering; they are mapped once to their cell's `label_id` (majority overlap), so a
  binucleate cell has one nucleus label.
* Label masks are on the target pixel grid (uint32, 0 = background). Cytoplasm = cell mask minus the cell's own nucleus.
* Polygons are traced from the masks (exact pixel edges, 4-connectivity, `n_parts` > 1 = MultiPolygon); masks are
  authoritative. Coordinates: `global` = target pixels (edge based: pixel (0, 0) spans [0, 1)), `um` = target um.
* Transcripts keep Xenium's cell assignment; their final position is the registered position plus the cell's applied shift.
* A cell's `sample_id` is the first sample polygon containing its Xenium centroid.

## Zarr archives (`.zarr.tar.gz`)

`export-final`, `apply image` and `apply labels` write the zarr in `$TMPDIR`, pack it (gzip level 1; multithreaded with `pigz`
when installed), copy only the archive to the destination, and delete the temporary copy.
`open_zarr_targz` looks for an extracted copy of that exact archive (same path, size and modification
time) under `$TMPDIR/slidereg_zarr_cache/`; if present it is reused, otherwise the archive is
extracted there. Extracted copies stay until you call `ZarrArchive.clean()`, `open_zarr_targz(...,
clean=True)` or `clear_zarr_cache()`. If an archive is replaced, its old extracted copy is ignored.

## Image kinds

| kind | input | pixel size from | channels from |
|---|---|---|---|
| `xenium` | Xenium output dir (`morphology_focus/`, either `morphology_focus_0000.ome.tif` or the v6 per-channel `ch0000_dapi.ome.tif`) | `experiment.xenium` | OME-XML (DAPI, ATP1A1/CD45/E-Cadherin, 18S, alphaSMA/Vimentin) |
| `qptiff` | Akoya/PhenoCycler `.qptiff` | TIFF resolution tags | `<Biomarker>` in each page's XML |
| `tiff` | any TIFF / OME-TIFF / SVS / NDPI readable by tifffile | TIFF tags, OME `PhysicalSizeX`, or `--*-px-um` | OME-XML, else `channel_0..`; RGB → `hematoxylin` / `gray_inv` / `gray` |

The kind is inferred from the path; override with `--fixed-kind` / `--moving-kind`.
