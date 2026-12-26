# From version 0.3 to 0.4

**Your commands and scripts keep working.** Every command and option of version 0.3 is still there, old folders can be continued, and the functions that scripts
use are still found under their old import paths. Some inner functions take [other arguments](#import-paths). This page lists what moved and which results are a
little different.

## New

- [`register`](../guide/register.md): any number of images at once; you only name the one that stays. It replaces `register-nuclei` for daily work
  and is the way to get results on an image other than the Xenium run.
- [`export-final --registration`](../guide/export.md) takes everything from that folder, and carries further images along.
- [`--xenium-stains`](../guide/xenium-stains.md): the protein stains of a Xenium run, moved to the target and measured per cell. They can be added to a finished
  export of version 0.3: repeat its command with this option.
- [`export-images`](../guide/images.md): registered images as OME-TIFF.
- [Registration without a Xenium run](../guide/without-xenium.md), with `segment-nuclei` or your own outlines.
- `example-data`: a small made-up slide to [try everything](../getting-started/quickstart.md).

## The same work in the new way

| 0.3, still works | 0.4 |
|---|---|
| `register-nuclei --fixed RUN --moving he.tif --out reg` | `register --image xenium=RUN he=he.tif --fixed xenium --out reg` |
| `export-final --xenium RUN --target he.tif --stage2 reg/stage2 --out final --slide s1` | `export-final --registration reg --target he --out final --slide s1` |
| one `register-nuclei` for the H&E and one for the CODEX image | one `register` with three images |

A finished `register-nuclei` folder does not have to be computed again to be used with `export-final --stage2`.

## Results that change

Transforms and exports that already exist are not affected. A **new** registration can differ from one made with 0.3 in these points:

- **Near the border of the image.** Version 0.3 never matched nuclei in the first 0.7 mm from the upper and left border, or in a strip at the
  lower and right border. The transform there was only extended from the inside. Now they are matched like all others. On the left border of a real H&E the shift
  that is left fell from 1.17 µm (90% below 4.26 µm) to 0.09 µm (0.23 µm); elsewhere both versions leave 0.04 µm. If tissue on your slide reaches so close to
  the border, registering it again is worth it.
- **The scale of older registrations.** The last change of 0.3 corrected the pixel size of the smaller copies of an image. A registration made before it can be off by up to 0.4 µm at
  the far end of the slide, when the Xenium image is an odd number of pixels wide. On a real slide the shift that is left grew by 0.17 µm per cm; registered
  again it stays below 0.03 µm from one end to the other.
- **Shifted smaller copies.** The smaller copies in an image file can lie [beside the full image](../reference/conventions.md#pyramid-levels), by several µm in some
  files. Version 0.3 measured this in twelve places, but gave up when one of them had no clear pattern, and went on without the correction. Its log then says
  `grid shift measurements disagree`. A registration with this line in its log is worth repeating.
- **CODEX with sample polygons.** `register-nuclei --geojson` now gives a CODEX image one affine per sample, as it did for H&E. Version 0.3
  ignored the polygons there without saying so.
- **The first alignment** is checked against the density of nuclei, and repeated from the position of the tissue when it does not fit. This only matters for tissue
  without a clear outline or far from the middle of its image, for example images cut out of a larger slide. On six whole slides the result was the same.
- **A used output folder.** `register-nuclei` uses finished steps again only for the same images, settings and polygons. Version 0.3 could return the transform of
  the image that was registered there before. Steps in a folder of version 0.3 are used as they are, with a warning: **to register a slide again with 0.4, give a new folder.**

`export-final` writes the same tables, masks, outlines and archives as before when it gets the same transform, with these differences:

- The outermost row and column of a moved image are filled; single pixels were 0 there.
- Sample archives are cut at whole pixels of every image in them, so that images, masks and outlines lie exactly on each other. Their boxes can be a few pixels
  larger.
- New are `REPORT.md` next to `REPORT.html`, `inputs.json` and `qc/archives.json` (what the export was made from, what its archives hold), and entries in
  `refinement_qc.json`: `decision.cell_refinement`, `decision.n_candidates`, `grid.nuclear_channel`, `grid.target_name`, and `xenium_stains` and `images` when
  there are any.

**Names of samples.** A polygon without a name gets the name of its QuPath class, numbered when several have the same class (`Tumour_1`, `Tumour_2`); version 0.3
called it `feature_0`, `feature_1`. Names that cannot be part of a file name are refused before the work starts.

**A folder that was made from something else** is refused: another slide, target, transform or setting needs a new output folder. Version 0.3 mixed the two without
a word. Exports of version 0.3 are recognised by their files, so the same command can still add samples or stains to them. After registering a slide again, export it into a new folder. An export
that version 0.3 did not finish is refused, because nothing tells what it was made from.

## Import paths

The modules are now sorted into packages ([architecture](architecture.md)). What you import from `slidereg` itself did not change. An old path
like `slidereg.nucleusreg` still works and says where the function is now, as a `DeprecationWarning`. Python shows it when your script or notebook
itself uses the old path. A setting that a script changes on an old module, such as `slidereg.nucleusreg.DEFAULTS`, still takes effect.

| 0.3 | 0.4 |
|---|---|
| `slidereg.apply`, `geo` | `slidereg.io.xenium`, `core.polygons` |
| `slidereg.archive` | `slidereg.io.archive` |
| `slidereg.cellanchor` | `slidereg.refine.cell_anchor` |
| `slidereg.channels`, `image`, `orient`, `parallel` | `slidereg.core.*` |
| `slidereg.codexmasks` | `slidereg.export.masks` |
| `slidereg.codexreg` | `slidereg.registration.same_stain` |
| `slidereg.explorer` | `slidereg.export.explorer` |
| `slidereg.figure` | `slidereg.qc.figures` |
| `slidereg.finalexport` | `slidereg.export.*`, `slidereg.refine.clusters`, `refine.relax` |
| `slidereg.loaders`, `pyramid_cache` | `slidereg.io.images`, `io.pyramid_cache` |
| `slidereg.mapping`, `tissues` | `slidereg.tissue.*` |
| `slidereg.nucleimatch` | `slidereg.registration.matching` |
| `slidereg.nucleusreg` | `slidereg.registration.*` |
| `slidereg.prealign`, `presets`, `samples`, `stages` | `slidereg.registration.*` |
| `slidereg.register`, `transform` | `slidereg.registration.elastix`, `core.result`, `core.field` |

Functions that took each property of both images as its own argument now take one `Pair`:

```python
from slidereg import Pair, load_result
from slidereg.qc import run_fine_qc

pair = Pair.of("run1", "he.tif", "DAPI", "hematoxylin", moving_pixel_size_um=0.25)
windows = run_fine_qc(load_result("reg/stage2"), pair)
```

`refine_stage2`, `match_nuclei`, `run_cell_anchor`, `evaluate_independent`, `register_codex_two_stage`, `make_case_overlay_grid` and `make_cell_outline_panels`
accept the old arguments as well, under their old path. These do not:

| function of 0.3 | now |
|---|---|
| `qc.run_fine_qc`, `qc.refine_translation`, `cellanchor.propose`, `finalexport.window_qc`, `nucleusreg.measure_anchors`, `cross_fit_qc`, `stage2_vectors`, `stage2_qc` | a `Pair` in place of the image arguments |
| `nucleusreg.nucleus_centroids`, `qc.nuclear_contrast` | the argument `xenium_dir` is called `nuclei_dir`; its place is the same |
| `finalexport.write_spatialdata` | `moved=` and `cell_tables=` instead of `protein=` |
| `finalexport.load_protein` | also returns the names of the channels |
| `RegistrationResult.save(folder, elastix_params)` | takes only the folder; the alignment step writes the files of elastix itself |
| `samples.register_samples` | settings after the pixel sizes only by name |
| `codexmasks.XENIUM_MASK_PX_UM`, `explorer.write_rgb_ome_tiff`, `finalexport.target_dask`, `pd_cat`, `export_sample_archives`, `nucleusreg.nuclear_contrast_for` | gone; they were helpers of other functions |

`from slidereg import *` no longer gives `run_cell_anchor`, `evaluate_independent` and `register_codex_two_stage`. Import the first two from `slidereg.refine.cell_anchor`. `from slidereg import
register_codex_two_stage` still works; its successor is `slidereg.registration.same_stain.fit_two_bsplines`.

The folder `deactivated/` of the repository (features that were taken out before version 0.3) is unchanged. Its code belongs to the old modules and is not tested with 0.4.

## The command line

- `qc-images` prints its numbers as JSON, like the other commands, instead of three lines of text. Its polygons are in pixels of the fixed image, as in `register-nuclei`.
- `unpack --clear` refuses the name of an archive. It always removed all unpacked archives, not only the one named.
- `export-final --stage2` stops when the transform was made for images of another size or pixel size.
- `--fixed-channel` and `--moving-channel` of `register-nuclei` are used for CODEX as well. Version 0.3 always took the DAPI there.
- An error in the input is one line instead of a Python traceback, and the exit code is 1 (2 for a wrong option). In Python, an unknown channel or sample is a
  `ValueError`, not a `KeyError` or `IndexError`.
- `export_final(...)` in Python refuses a setting that it does not know, instead of ignoring it. `n_rois` is gone; it had no effect.

## Requirements

- Python 3.11 or newer. Version 0.3 said 3.10, but its libraries need 3.11.
- `pandas` 2.1 or newer, `tifffile` 2025.5.21 or newer.

## Errors that you may have worked around

- `export-final` no longer stops with a `KeyError` when no cell needs to be moved.
- Reading uncompressed TIFF files works with zarr 3.5.
- A resolution of 72 dpi in a TIFF is no longer taken as its pixel size; slidereg asks for it instead.
- Images whose Xenium run stores its DAPI as `dapi*.ome.tif` open.
