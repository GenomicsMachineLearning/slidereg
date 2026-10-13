# CLI reference

Generated from `slidereg <command> -h`. Workflow (H&E and CODEX): `register-nuclei` (affine -> B-spline -> fine
B-spline) -> `export-final` (cell refinement and export); see the [tutorial](tutorial.md). `register` and
`codex-residual` are lower-level pieces.
`--workers N` sets the thread count (default: the scheduler allocation, else all visible cores). `-v` before the
command gives debug logging.

## `slidereg register-nuclei`

```
slidereg register-nuclei [-h] [--workers N] --fixed FIXED
                                [--fixed-kind {xenium,qptiff,tiff}]
                                [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM]
                                --moving MOVING [--moving-kind {xenium,qptiff,tiff}]
                                [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM]
                                --out OUT [--geojson GEOJSON] [--no-crop] [--modality {he,codex}]
                                [--affine-dir AFFINE_DIR] [--cache-dir CACHE_DIR]
                                [--anchor-um ANCHOR_UM] [--patch-um PATCH_UM]
                                [--ncc-floor NCC_FLOOR] [--holdout-frac HOLDOUT_FRAC]
                                [--k-folds K_FOLDS] [--refit-all] [--qc-max-nuclei QC_MAX_NUCLEI]
                                [--no-matcher-diagnostic] [--no-stage2]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --out OUT             output dir (usable as --transform by every command)
  --geojson GEOJSON     sample polygons: affine per sample, then stitched (optional)
  --no-crop             ignore --geojson: the whole slide is one sample
  --modality {he,codex}
                        default: H&E for a colour target, CODEX (DAPI vs DAPI) for a fluorescence
                        target
  --affine-dir AFFINE_DIR
                        reuse the output dir of an earlier affine stage
  --cache-dir CACHE_DIR
  --anchor-um ANCHOR_UM
                        one cell-centred patch per square of this size
  --patch-um PATCH_UM
  --ncc-floor NCC_FLOOR
                        reliability: NCC after the measured shift
  --holdout-frac HOLDOUT_FRAC
                        fraction of 120 um blocks never used for fitting
  --k-folds K_FOLDS
  --refit-all           deliver a fit that also uses the permanent holdout
  --qc-max-nuclei QC_MAX_NUCLEI
  --no-matcher-diagnostic
  --no-stage2           skip the frozen 20 um B-spline refinement fitted to the per-nucleus
                        residual vectors (default: run it; OUT/stage2/transform is the transform
                        for export-final)
```

## `slidereg export-final`

```
slidereg export-final [-h] [--workers N] --xenium XENIUM --target TARGET
                             [--target-kind {xenium,qptiff,tiff}] [--target-px-um TARGET_PX_UM]
                             --stage2 STAGE2 [--anchor ANCHOR] [--canonical CANONICAL] --out OUT
                             [--slide SLIDE] [--r-gap-um R_GAP_UM] [--r-allow-um R_ALLOW_UM]
                             [--null-ratio-min NULL_RATIO_MIN] [--area-flag AREA_FLAG]
                             [--contrast-fail-quantile CONTRAST_FAIL_QUANTILE]
                             [--samples-geojson SAMPLES_GEOJSON] [--in-px-um IN_PX_UM]
                             [--margin-um MARGIN_UM] [--no-archive]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --xenium XENIUM       Xenium output dir
  --target TARGET       the target image (H&E or CODEX qptiff), stored unchanged
  --target-kind {xenium,qptiff,tiff}
  --target-px-um TARGET_PX_UM
                        target pixel size when the file has none (H&E)
  --stage2 STAGE2       dir of the stored tissue transform (base -> stage 1 -> stage 2)
  --anchor ANCHOR       cell_anchor output made on that transform (default: run it into
                        OUT/cell_anchor)
  --canonical CANONICAL
                        existing canonical Xenium masks dir (default: built into
                        OUT/work/canonical)
  --out OUT
  --slide SLIDE         name of the zarr: OUT/<slide>.zarr
  --r-gap-um R_GAP_UM
  --r-allow-um R_ALLOW_UM
  --null-ratio-min NULL_RATIO_MIN
  --area-flag AREA_FLAG
                        flag |final / stage-2 area - 1| above this
  --contrast-fail-quantile CONTRAST_FAIL_QUANTILE
                        cells whose final nucleus-outline contrast is in this lowest fraction of
                        all cells fail QC
  --samples-geojson SAMPLES_GEOJSON
                        sample polygons: one <slide>__<sample>.zarr.tar.gz per polygon
  --in-px-um IN_PX_UM   um per unit of the polygon coordinates (Xenium px)
  --margin-um MARGIN_UM
                        margin around each sample polygon (target um)
  --no-archive          keep the whole-slide zarr as a directory
```

## `slidereg apply`

```
slidereg apply [-h] {points,polygons,image,labels,tiff,geojson} ...

positional arguments:
  {points,polygons,image,labels,tiff,geojson}
    points              CSV with x_um,y_um columns (fixed frame)
    polygons            polygons fixed -> moving (GeoParquet/GeoJSON/Xenium)
    image               resample a moving image into the fixed frame
    labels              same, nearest-neighbour (label masks)
    tiff                write the moving image in the fixed frame as an OME-TIFF (e.g. H&E in
                        Xenium coordinates)
    geojson             move GeoJSON annotations fixed -> moving (e.g. sample polygons from Xenium
                        to H&E)

options:
  -h, --help            show this help message and exit
```

### `slidereg apply points`

```
slidereg apply points [-h] [--workers N] --input INPUT --output OUTPUT [--to {um,px}]
                             --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --input INPUT
  --output OUTPUT
  --to {um,px}
  --transform TRANSFORM
                        the --out dir of `register`
```

### `slidereg apply polygons`

```
slidereg apply polygons [-h] [--workers N] --input INPUT --output OUTPUT [--to {um,px}]
                               [--cell-shifts CELL_SHIFTS] --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --input INPUT         Xenium output dir (cell boundaries) or a geopandas-readable file
  --output OUTPUT       .parquet (GeoParquet) or .geojson/.gpkg
  --to {um,px}
  --cell-shifts CELL_SHIFTS
                        parquet from `match-nuclei --cell-shifts-out` (cell_id, dx_um, dy_um):
                        move each cell by its own shift (experimental, see docs/nucleus-
                        matching.md)
  --transform TRANSFORM
                        the --out dir of `register`
```

### `slidereg apply image`

```
slidereg apply image [-h] [--workers N] --moving MOVING
                            [--moving-kind {xenium,qptiff,tiff}] [--moving-channel MOVING_CHANNEL]
                            [--moving-px-um MOVING_PX_UM] --output OUTPUT [--out-px-um OUT_PX_UM]
                            [--channels [CHANNELS ...]] [--level LEVEL] [--no-tar]
                            [--tmpdir TMPDIR] --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --output OUTPUT       output zarr
  --out-px-um OUT_PX_UM
                        output pixel size (default: input's)
  --channels [CHANNELS ...]
                        subset of channels
  --level LEVEL         input pyramid level (default 0)
  --no-tar              write a plain .zarr folder instead of a .zarr.tar.gz
  --tmpdir TMPDIR       where the zarr is built and packed (default $TMPDIR)
  --transform TRANSFORM
                        the --out dir of `register`
```

### `slidereg apply labels`

```
slidereg apply labels [-h] [--workers N] --moving MOVING
                             [--moving-kind {xenium,qptiff,tiff}]
                             [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM]
                             --output OUTPUT [--out-px-um OUT_PX_UM] [--channels [CHANNELS ...]]
                             [--level LEVEL] [--no-tar] [--tmpdir TMPDIR] --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --output OUTPUT       output zarr
  --out-px-um OUT_PX_UM
                        output pixel size (default: input's)
  --channels [CHANNELS ...]
                        subset of channels
  --level LEVEL         input pyramid level (default 0)
  --no-tar              write a plain .zarr folder instead of a .zarr.tar.gz
  --tmpdir TMPDIR       where the zarr is built and packed (default $TMPDIR)
  --transform TRANSFORM
                        the --out dir of `register`
```

### `slidereg apply tiff`

```
slidereg apply tiff [-h] [--workers N] --moving MOVING [--moving-kind {xenium,qptiff,tiff}]
                           [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM]
                           --output OUTPUT [--out-px-um OUT_PX_UM] [--channels [CHANNELS ...]]
                           [--level LEVEL] [--lossless] [--quality QUALITY] [--no-pyramid]
                           [--tile TILE] [--tmpdir TMPDIR] --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --output OUTPUT       output .ome.tif
  --out-px-um OUT_PX_UM
                        output pixel size (default: the fixed image's, 0.2125 for Xenium)
  --channels [CHANNELS ...]
                        subset of channels
  --level LEVEL         input pyramid level (default 0)
  --lossless            lossless (zlib) instead of JPEG for RGB
  --quality QUALITY     JPEG quality for RGB (default 90)
  --no-pyramid          single resolution only
  --tile TILE
  --tmpdir TMPDIR       temporary files (default $TMPDIR)
  --transform TRANSFORM
                        the --out dir of `register`
```

### `slidereg apply geojson`

```
slidereg apply geojson [-h] [--workers N] --input INPUT --output OUTPUT [--xenium XENIUM]
                              [--in-unit {px,um}] [--in-px-um IN_PX_UM] [--to {um,px}]
                              [--px-um PX_UM] [--max-edge-um MAX_EDGE_UM] --transform TRANSFORM

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --input INPUT
  --output OUTPUT
  --xenium XENIUM       Xenium output dir: report the fraction of cells inside the polygons
                        (catches a wrong unit)
  --in-unit {px,um}     input coordinates: pixels of the fixed image (default) or um
  --in-px-um IN_PX_UM   um per input pixel when --in-unit px (Xenium: 0.2125)
  --to {um,px}
  --px-um PX_UM         output pixel size when --to px (default: scale0)
  --max-edge-um MAX_EDGE_UM
                        subdivide edges longer than this before transforming (0 = off)
  --transform TRANSFORM
                        the --out dir of `register`
```

## `slidereg overlay`

```
slidereg overlay [-h] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
                        [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving
                        MOVING [--moving-kind {xenium,qptiff,tiff}]
                        [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM]
                        --transform TRANSFORM --out OUT [--x-um X_UM] [--y-um Y_UM]
                        [--size-um SIZE_UM] [--seed SEED]

options:
  -h, --help            show this help message and exit
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --transform TRANSFORM
  --out OUT             PNG file
  --x-um X_UM           centre x in the fixed image (default: random tissue)
  --y-um Y_UM           centre y in the fixed image
  --size-um SIZE_UM
  --seed SEED           which random tissue position
```

## `slidereg qc`

```
slidereg qc [-h] [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
                   [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving MOVING
                   [--moving-kind {xenium,qptiff,tiff}] [--moving-channel MOVING_CHANNEL]
                   [--moving-px-um MOVING_PX_UM] --transform TRANSFORM [--n N] [--win-um WIN_UM]
                   [--out OUT] [--nuclear-contrast N] [--mask [MASK]] [--cases CASES]
                   [--cases-px-um CASES_PX_UM]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --transform TRANSFORM
  --n N
  --win-um WIN_UM
  --out OUT             CSV for the per-window table (default TRANSFORM/fine_qc.csv)
  --nuclear-contrast N  also run the independent nucleus-outline contrast check on N nuclei
                        (--fixed must be a Xenium output dir with nucleus_boundaries.parquet)
  --mask [MASK]         a quality mask (.npz) to report inside / outside of; without a value,
                        TRANSFORM/masks/quality_mask.npz if it exists (see docs/masking.md)
  --cases CASES         GeoJSON of sample polygons: also write a per-case summary (qc_by_case.csv
                        next to the table)
  --cases-px-um CASES_PX_UM
                        um per unit of the --cases coordinates (Xenium pixels: 0.2125)
```

## `slidereg qc-images`

```
slidereg qc-images [-h] [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
                          [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving
                          MOVING [--moving-kind {xenium,qptiff,tiff}]
                          [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM]
                          --transform TRANSFORM --geojson GEOJSON --out-dir OUT_DIR
                          [--size-um SIZE_UM] [--n-outline-panels N_OUTLINE_PANELS] [--n-qc N_QC]
                          [--cases [CASES ...]] [--in-px-um IN_PX_UM] [--seed SEED]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --transform TRANSFORM
  --geojson GEOJSON     sample polygons (one overlay per polygon)
  --out-dir OUT_DIR
  --size-um SIZE_UM
  --n-outline-panels N_OUTLINE_PANELS
  --n-qc N_QC           windows for the per-case medians used in titles/ranking (default 1000)
  --cases [CASES ...]   cases for the outline panels (default: random)
  --in-px-um IN_PX_UM
  --seed SEED
```

## `slidereg stage2-figure`

```
slidereg stage2-figure [-h] --dir DIR --fixed FIXED --moving MOVING
                              [--moving-kind {xenium,qptiff,tiff}] [--moving-px-um MOVING_PX_UM]
                              --out OUT [--n-bad N_BAD] [--n-good N_GOOD] [--size-um SIZE_UM]

options:
  -h, --help            show this help message and exit
  --dir DIR             the register-nuclei output dir (with stage2/)
  --fixed FIXED         Xenium output dir
  --moving MOVING
  --moving-kind {xenium,qptiff,tiff}
  --moving-px-um MOVING_PX_UM
  --out OUT             output PNG
  --n-bad N_BAD
  --n-good N_GOOD
  --size-um SIZE_UM
```

## `slidereg refine`

```
slidereg refine [-h] [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
                       [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving MOVING
                       [--moving-kind {xenium,qptiff,tiff}] [--moving-channel MOVING_CHANNEL]
                       [--moving-px-um MOVING_PX_UM] --transform TRANSFORM --out OUT [--n N]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --transform TRANSFORM
  --out OUT             output dir (may equal --transform to overwrite)
  --n N
```

## `slidereg export`

```
slidereg export [-h] --transform TRANSFORM --out OUT [--format {h5,nifti} [{h5,nifti} ...]]
                       [--frame {original,oriented}]

options:
  -h, --help            show this help message and exit
  --transform TRANSFORM
  --out OUT
  --format {h5,nifti} [{h5,nifti} ...]
  --frame {original,oriented}
```

## `slidereg unpack`

```
slidereg unpack [-h] [--workers N] [--tmpdir TMPDIR] [--clear] archive

positional arguments:
  archive

options:
  -h, --help       show this help message and exit
  --workers N      threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible
                   cores). Sets elastix's thread count and the thread pools.
  --tmpdir TMPDIR
  --clear          remove all extracted copies instead
```

## `slidereg register`

```
slidereg register [-h] [--workers N] --fixed FIXED [--fixed-kind {xenium,qptiff,tiff}]
                         [--fixed-channel FIXED_CHANNEL] [--fixed-px-um FIXED_PX_UM] --moving
                         MOVING [--moving-kind {xenium,qptiff,tiff}]
                         [--moving-channel MOVING_CHANNEL] [--moving-px-um MOVING_PX_UM] --out OUT
                         [--preset PRESET] [--config CONFIG] [--set STAGE.KEY=VAL]
                         [--orientation ORIENTATION] [--target-um TARGET_UM] [--prealign]
                         [--no-prealign] [--local-refine] [--no-local-refine]
                         [--cache-dir CACHE_DIR] [--no-qc] [--refine] [--no-refine]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for RGB (default: the
                        preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E TIFFs)
  --out OUT             output dir (transform bundle in OUT/transform)
  --preset PRESET       see `slidereg presets`
  --config CONFIG       YAML file: {preset:, stages: [{kind:, ...}], orientation:}
  --set STAGE.KEY=VAL   override a stage parameter, e.g. bspline.grid_um=60 (repeatable)
  --orientation ORIENTATION
                        'auto', 'none' or 'transpose,k' (default: the preset's)
  --target-um TARGET_UM
                        registration pixel size (default: preset's)
  --prealign            force the silhouette pre-alignment (orientation + translation) on
  --no-prealign         skip it (default: the preset's; on for the H&E presets)
  --local-refine        force the local image-feedback correction on
  --no-local-refine     skip it (default: the preset's; on for he_dapi)
  --cache-dir CACHE_DIR
                        where to build the reduced pyramid of a huge single-level H&E image
                        (default: OUT/cache)
  --no-qc               skip the coarse QC at the end
  --refine              force the full-resolution global shift refinement on
  --no-refine           skip the refinement (default: the preset's)
```

## `slidereg codex-residual`

```
slidereg codex-residual [-h] [--workers N] --xenium XENIUM --codex CODEX
                               [--codex-kind {xenium,qptiff,tiff}] [--codex-px-um CODEX_PX_UM]
                               --base BASE --out OUT

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all
                        visible cores). Sets elastix's thread count and the thread pools.
  --xenium XENIUM       Xenium output dir
  --codex CODEX         CODEX image (.qptiff)
  --codex-kind {xenium,qptiff,tiff}
  --codex-px-um CODEX_PX_UM
  --base BASE           output dir of an existing transform (e.g. `slidereg register`)
  --out OUT
```

## `slidereg presets`

```
slidereg presets [-h] [name]

positional arguments:
  name

options:
  -h, --help  show this help message and exit
```

## Deprecated commands

They still run and print a warning naming the replacement ([deprecated/](deprecated/README.md)).

| command | use instead |
|---|---|
| `refine-local` | register-nuclei (stage 1 + stage 2) |
| `register-samples` | register-nuclei --geojson |
| `autotune` | register-nuclei |
| `export-samples` | export-final --samples-geojson |
| `find-tissue` | hand-drawn sample polygons (export-final --samples-geojson) |
| `split-tissue` | hand-drawn sample polygons (export-final --samples-geojson) |
| `match-nuclei` | export-final (per-cell shifts with the null control) |
| `cases` | the sample_id column of the export-final cell table |
| `figure` | the export-final ROI figures |
