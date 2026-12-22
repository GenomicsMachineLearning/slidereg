# CLI reference

Generated from `slidereg <command> -h`. One workflow for H&E and CODEX: `register-nuclei` (affine -> coarse B-spline -> fine
B-spline) -> `export-final` (cell refinement and export), see [workflow.md](workflow.md). `export-explorer` turns an archive
into a Xenium Explorer folder ([explorer.md](explorer.md)). `segment-tissues`, `edit-tissues`, `map-tissues`, `qc-images`, `unpack` and `presets` are tools.
`--workers N` sets the thread count (default: the scheduler allocation, else all visible cores). `-v` before the command gives debug logging.

## `slidereg register-nuclei`

```
usage: slidereg register-nuclei [-h] [--workers N] --fixed FIXED
                                [--fixed-kind {xenium,qptiff,tiff}]
                                [--fixed-channel FIXED_CHANNEL]
                                [--fixed-px-um FIXED_PX_UM] --moving MOVING
                                [--moving-kind {xenium,qptiff,tiff}]
                                [--moving-channel MOVING_CHANNEL]
                                [--moving-px-um MOVING_PX_UM] --out OUT
                                [--geojson GEOJSON] [--mapping MAPPING]
                                [--allow-unverified] [--no-crop]
                                [--modality {he,codex}]
                                [--affine-dir AFFINE_DIR]
                                [--cache-dir CACHE_DIR]
                                [--anchor-um ANCHOR_UM] [--patch-um PATCH_UM]
                                [--ncc-floor NCC_FLOOR]
                                [--holdout-frac HOLDOUT_FRAC]
                                [--k-folds K_FOLDS] [--refit-all]
                                [--qc-max-nuclei QC_MAX_NUCLEI]
                                [--no-matcher-diagnostic] [--no-stage2]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any
                        TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for
                        RGB (default: the preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E
                        TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any
                        TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for
                        RGB (default: the preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E
                        TIFFs)
  --out OUT             output dir (usable as --transform by every command)
  --geojson GEOJSON     sample polygons: affine per sample, then stitched
                        (optional)
  --mapping MAPPING     CSV with the columns piece and sample_id: names the
                        polygons of --geojson by sample (docs/mapping.md)
  --allow-unverified    accept a --mapping with rows marked 'check' that
                        nobody has verified
  --no-crop             ignore --geojson: the whole slide is one sample
  --modality {he,codex}
                        default: H&E for a colour target, CODEX (DAPI vs DAPI)
                        for a fluorescence target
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
  --no-stage2           skip the frozen 20 um B-spline refinement fitted to
                        the per-nucleus residual vectors (default: run it;
                        OUT/stage2/transform is the transform for export-
                        final)
```

## `slidereg export-final`

```
usage: slidereg export-final [-h] [--workers N] --xenium XENIUM --target
                             TARGET [--target-kind {xenium,qptiff,tiff}]
                             [--target-px-um TARGET_PX_UM] --stage2 STAGE2
                             [--anchor ANCHOR] [--canonical CANONICAL] --out
                             OUT [--slide SLIDE] [--r-gap-um R_GAP_UM]
                             [--r-allow-um R_ALLOW_UM]
                             [--null-ratio-min NULL_RATIO_MIN]
                             [--area-flag AREA_FLAG]
                             [--contrast-fail-quantile CONTRAST_FAIL_QUANTILE]
                             [--samples-geojson SAMPLES_GEOJSON]
                             [--mapping MAPPING] [--allow-unverified]
                             [--in-px-um IN_PX_UM] [--margin-um MARGIN_UM]
                             [--no-archive]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --xenium XENIUM       Xenium output dir
  --target TARGET       the target image (H&E or CODEX qptiff), stored
                        unchanged
  --target-kind {xenium,qptiff,tiff}
  --target-px-um TARGET_PX_UM
                        target pixel size when the file has none (H&E)
  --stage2 STAGE2       dir of the stored tissue transform (base -> stage 1 ->
                        stage 2)
  --anchor ANCHOR       cell_anchor output made on that transform (default:
                        run it into OUT/cell_anchor)
  --canonical CANONICAL
                        existing canonical Xenium masks dir (default: built
                        into OUT/work/canonical)
  --out OUT
  --slide SLIDE         name of the zarr: OUT/<slide>.zarr
  --r-gap-um R_GAP_UM
  --r-allow-um R_ALLOW_UM
  --null-ratio-min NULL_RATIO_MIN
  --area-flag AREA_FLAG
                        flag |final / stage-2 area - 1| above this
  --contrast-fail-quantile CONTRAST_FAIL_QUANTILE
                        cells whose final nucleus-outline contrast is in this
                        lowest fraction of all cells fail QC
  --samples-geojson SAMPLES_GEOJSON
                        sample polygons: one <slide>__<sample>.zarr.tar.gz per
                        polygon
  --mapping MAPPING     CSV with the columns piece and sample_id: names the
                        polygons of --samples-geojson by sample
                        (docs/mapping.md)
  --allow-unverified    accept a --mapping with rows marked 'check' that
                        nobody has verified
  --in-px-um IN_PX_UM   um per unit of the polygon coordinates (Xenium px)
  --margin-um MARGIN_UM
                        margin around each sample polygon (target um)
  --no-archive          keep the whole-slide zarr as a directory
```

## `slidereg export-explorer`

```
usage: slidereg export-explorer [-h] [--workers N] --out OUT
                                [--cells {final,stage2}]
                                [--annotation ANNOTATION]
                                [--groupings [GROUPINGS ...]]
                                [--run-name RUN_NAME] [--no-transcripts]
                                source

positional arguments:
  source                <slide>.zarr.tar.gz or a sample archive from export-
                        final (or an unpacked .zarr)

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --out OUT             Explorer folder to write (open OUT/experiment.xenium)
  --cells {final,stage2}
                        cell polygons and transcript positions after cell
                        refinement (final) or as registered (stage2)
  --annotation ANNOTATION
                        CSV with a cell_id column; every other column becomes
                        a cell grouping
  --groupings [GROUPINGS ...]
                        cell-table columns shown as groupings when they have
                        more than one value
  --run-name RUN_NAME   name shown in the Explorer (default: slide__sample)
  --no-transcripts      skip transcripts.zarr.zip (faster, smaller)
```

## `slidereg segment-tissues`

See [tissues.md](tissues.md).

```
usage: slidereg segment-tissues [-h] [--workers N] [--out OUT]
                                [--margin-um MARGIN_UM]
                                [--min-area-um2 MIN_AREA_UM2]
                                [--max-hole-um2 MAX_HOLE_UM2]
                                [--threshold THRESHOLD] [--figure FIGURE]
                                tiff

positional arguments:
  tiff                  morphology TIFF or OME-TIFF (2D or z-stack); only this
                        file is read

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --out OUT
  --margin-um MARGIN_UM
  --min-area-um2 MIN_AREA_UM2
                        smaller fragments join the piece within 20 um of them,
                        or are ignored
  --max-hole-um2 MAX_HOLE_UM2
                        fill internal gaps up to this size
  --threshold THRESHOLD
                        tissue threshold in image counts (default: from the
                        background)
  --figure FIGURE       also write a PNG of the slide with the numbered
                        outlines
```

## `slidereg edit-tissues`

See [tissues.md](tissues.md#correcting-the-result-slidereg-edit-tissues).

```
usage: slidereg edit-tissues [-h] [--workers N] [--tiff TIFF]
                             [--split ID=N [ID=N ...]]
                             [--merge ID,ID [ID,ID ...]] [--out OUT]
                             [--min-area-um2 MIN_AREA_UM2] [--figure FIGURE]
                             [--keep-ids]
                             geojson

positional arguments:
  geojson

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --tiff TIFF           the morphology TIFF (needed for --split)
  --split ID=N [ID=N ...]
                        piece and number of tissues in it: 003=2
  --merge ID,ID [ID,ID ...]
                        pieces to merge, one group each: 010,011
  --out OUT             default: <input>_edited.geojson
  --min-area-um2 MIN_AREA_UM2
                        smallest part a cut may leave
  --figure FIGURE       also write a PNG of the slide with the numbered
                        outlines (needs --tiff)
  --keep-ids            do not number all pieces again (parts: 003-1, 003-2)
```

## `slidereg map-tissues`

See [mapping.md](mapping.md).

```
usage: slidereg map-tissues [-h] [--workers N] --tiff TIFF [--drawing DRAWING]
                            --out OUT [--sample-ids SAMPLE_IDS]
                            [--readers READERS] [--model MODEL] [--no-run]
                            geojson

positional arguments:
  geojson               the corrected tissues.geojson

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --tiff TIFF           the morphology TIFF
  --drawing DRAWING     photo or scan of the hand drawing (png, jpg, tiff)
  --out OUT             folder for mapping.csv, mapping_review.png and the
                        input of the readers
  --sample-ids SAMPLE_IDS
                        text file with the sample ids expected on the slide,
                        one per line
  --readers READERS     independent AI readings (Claude Code CLI; the images
                        are sent to that service)
  --model MODEL         model of the readers (default: that of the Claude Code
                        CLI)
  --no-run              start no reader: write the images and PROMPT.md, and
                        use the answers saved in OUT/readings/*.json
```

## `slidereg qc-images`

```
usage: slidereg qc-images [-h] [--workers N] --fixed FIXED
                          [--fixed-kind {xenium,qptiff,tiff}]
                          [--fixed-channel FIXED_CHANNEL]
                          [--fixed-px-um FIXED_PX_UM] --moving MOVING
                          [--moving-kind {xenium,qptiff,tiff}]
                          [--moving-channel MOVING_CHANNEL]
                          [--moving-px-um MOVING_PX_UM] --transform TRANSFORM
                          --geojson GEOJSON [--mapping MAPPING]
                          [--allow-unverified] --out-dir OUT_DIR
                          [--size-um SIZE_UM]
                          [--n-outline-panels N_OUTLINE_PANELS] [--n-qc N_QC]
                          [--cases [CASES ...]] [--in-px-um IN_PX_UM]
                          [--seed SEED]

options:
  -h, --help            show this help message and exit
  --workers N           threads to use (default: SLURM_CPUS_PER_TASK, else
                        PBS_CPUS, else all visible cores). Sets elastix's
                        thread count and the thread pools.
  --fixed FIXED         fixed image: Xenium output dir, .qptiff, or any
                        TIFF/OME-TIFF/SVS
  --fixed-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --fixed-channel FIXED_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for
                        RGB (default: the preset's)
  --fixed-px-um FIXED_PX_UM
                        pixel size (um/px) when the file has none (most H&E
                        TIFFs)
  --moving MOVING       moving image: Xenium output dir, .qptiff, or any
                        TIFF/OME-TIFF/SVS
  --moving-kind {xenium,qptiff,tiff}
                        override the kind inferred from the path
  --moving-channel MOVING_CHANNEL
                        channel name/index, or hematoxylin|gray_inv|gray for
                        RGB (default: the preset's)
  --moving-px-um MOVING_PX_UM
                        pixel size (um/px) when the file has none (most H&E
                        TIFFs)
  --transform TRANSFORM
  --geojson GEOJSON     sample polygons (one overlay per polygon)
  --mapping MAPPING     CSV with the columns piece and sample_id: names the
                        polygons of --geojson by sample (docs/mapping.md)
  --allow-unverified    accept a --mapping with rows marked 'check' that
                        nobody has verified
  --out-dir OUT_DIR
  --size-um SIZE_UM
  --n-outline-panels N_OUTLINE_PANELS
  --n-qc N_QC           windows for the per-case medians used in
                        titles/ranking (default 1000)
  --cases [CASES ...]   cases for the outline panels (default: random)
  --in-px-um IN_PX_UM
  --seed SEED
```

## `slidereg unpack`

```
usage: slidereg unpack [-h] [--workers N] [--tmpdir TMPDIR] [--clear] archive

positional arguments:
  archive

options:
  -h, --help       show this help message and exit
  --workers N      threads to use (default: SLURM_CPUS_PER_TASK, else
                   PBS_CPUS, else all visible cores). Sets elastix's thread
                   count and the thread pools.
  --tmpdir TMPDIR
  --clear          remove all extracted copies instead
```

## `slidereg presets`

```
usage: slidereg presets [-h] [name]

positional arguments:
  name

options:
  -h, --help  show this help message and exit
```
