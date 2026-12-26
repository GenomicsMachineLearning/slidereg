# Architecture

How the package is organised, what each part may use, and where to change something.

## The packages

```
slidereg/
  core/           geometry and small helpers: pixel levels, orientations, transforms, labels, sample polygons, threads, notes on what a result was made from
  io/             reading and writing: image pyramids, Xenium folders, OME-TIFF, packed zarr archives
  qc/             measuring a registration: shifts in windows, contrast of nucleus outlines, pictures
  registration/   images -> transforms
  refine/         per-cell shifts on top of a transform
  export/         transforms -> registered cells, transcripts, protein, images, reports
  tissue/         tissue pieces of a slide: outline, correct, name
  cli/            the command line, one module per group of commands
  example.py      the made-up slide of `slidereg example-data` (also used by the tests)
  _compat.py      import paths of version 0.3
```

Three of them are the parts a user sees, and they do not know each other: **registration** turns images into transforms,
**export** turns transforms into files, **tissue** prepares sample polygons. What they share sits below them.

```
   cli
    │
    ├── tissue        registration        export ── refine
    │      │                │               │         │
    │      └────────────────┴───── qc ──────┴─────────┘
    │                              │
    └──────────────────────────── io
                                   │
                                  core
```

Imports go downwards only. A few crossings are on purpose: `register_nuclei`, `register_images` and `export_final` call
`tissue.mapping` to name sample polygons (`--mapping`), `export.registered` reads the output folder of `registration.multi`, and
`refine` measures its per-cell shifts with the nucleus matcher of `registration`. `tests/test_architecture.py` fails when another
one appears.

## The data that travels between the parts

| object or file | what it is | written by | read by |
|---|---|---|---|
| `Image` (`io/images.py`) | one pyramid level: lazy pixels, pixel size, channel names, measured grid shift | `io.images.open_pyramid` | everything |
| `ImageSource`, `Pair` (`io/source.py`) | an image as the user names it (path, channel, pixel size, kind); a fixed and a moving one plus the nuclei of the fixed one | the caller | `registration`, `qc`, `export` |
| `DisplacementField` (`core/field.py`) | shifts in um on a regular grid, bilinear in between | fits | `RegistrationResult` |
| `RegistrationResult` (`core/result.py`) | the transform fixed um -> moving um; saved as `transform/field.npz` and `transform/transform.json` | every registration step | `refine`, `export`, `qc` |
| `Registration` (`registration/folder.py`) | the folder of `slidereg register`: images, fixed, hub, one transform per image | `register_images` | `export.registered` |
| label masks | zarr, value = `label_id` = row + 1 of Xenium's `cells.parquet`; never renumbered | `export.masks`, `export.warp`, `refine.clusters` | `export` |
| sample polygons | GeoJSON, one name per polygon, in full-resolution pixels of the Xenium run | `tissue`, QuPath, Xenium Explorer | `registration.samples`, `export.samples` |

Steps talk through folders. Each step writes its result and is skipped when that result exists, so an interrupted run continues. Next to the result it writes what
the result was made from (`core/record.py`): the content of the images, their channel and pixel size, the settings, the polygons. A result is used again only if this
note agrees with what is asked for now. One without a note was made by version 0.3, or put there by hand. `register-nuclei` uses such a
step with a warning when the sizes of the images agree; `export-final` compares the positions of the cells with the transform (`export/folder.py`).

## Registration

| module | job |
|---|---|
| `multi` | any number of images: checks the inputs, picks the hub, runs `nuclei` once per image, composes transforms, compares every image with the fixed one |
| `folder` | its output folder: reading and writing it, the transform between any two images, whether an old result can be used again |
| `nuclei` | one pair: picks the recipe from the stains |
| `same_stain`, `cross_stain` | the two recipes (DAPI on DAPI; hematoxylin on DAPI): which steps, in which order, with which parameters |
| `elastix`, `stages`, `presets`, `prealign` | the affine step: orientation search, first alignment, elastix |
| `samples` | one affine per sample polygon, stitched into one transform |
| `anchors`, `matching` | measuring: where does a patch or a single nucleus sit in the other image? |
| `bspline`, `fine`, `heldout` | fitting a B-spline to the measured shifts; checking it on nuclei the fit never saw |
| `nucleus_masks` | nucleus outlines when there is no Xenium run |

The parameters are dictionaries next to the code that uses them (`cross_stain.DEFAULTS`, `same_stain.CODEX_STAGE1` and
`CODEX_RESIDUAL`, `fine.STAGE2`, `refine.cell_anchor.CELL_ANCHOR`, `export.final.FINAL`). The settings for H&E and
`CELL_ANCHOR` were fixed before the validation slides were looked at, the `CODEX_*` ones were chosen on the one CODEX slide; changing them means validating again
([validation](../methods/validation.md)).

## Export

`export.final.export_final` is a list of steps, one function each, in the order they run:

canonical masks (`masks`) → masks and DAPI on the target grid (`warp`) → per-cell shifts (`refine.cell_anchor`) → relaxed masks
(`refine.clusters`, `refine.relax`) → outlines (`polygons`) → transcripts (`transcripts`) → protein of the target (`protein`) →
Xenium stains and further images (`moved`) → cell table (`tables`) → archives (`archives`, `sdata`, `samples`, `io.archive`) →
figures and report (`figures`, `report`).

`export.folder` decides whether a folder that is in use fits the new call, and what is still to be made; `export.archives` compares what each archive holds
with what it should hold.

`export.registered` feeds it from a `register` folder and writes images alone; `export.explorer` turns an archive into a Xenium
Explorer folder.

## Where do I change ...?

| I want to | look at |
|---|---|
| read another file format | `io/images.py`: a reader returns a list of `Image`, finest first; `open_pyramid` picks the reader |
| find the nuclear channel of another platform | `core/channels.py` (`nuclear_channel`) |
| add a recipe for another pair of stains | a module like `registration/same_stain.py`; `registration/nuclei.py` chooses it |
| use another affine | `registration/presets.py`, `registration/stages.py` |
| use another nucleus segmentation | nothing: pass its outlines with `--nuclei` ([guide](../guide/without-xenium.md)); to build one in, `registration/nucleus_masks.py` |
| write something more into the archive | a step in `export/final.py`; `export/sdata.py` writes images and tables it is given |
| add a column to the cell table | `export/tables.py`, and the [list of columns](../reference/cell-table.md) |
| add a command | the module of its group in `cli/`; then `python docs/reference.py` |

## Conventions in the code

- Coordinates are micrometres, edge based, `x` before `y`; arrays are `(row, column)` or `(channel, row, column)`
  ([conventions](../reference/conventions.md)).
- Large images are never read whole: levels are lazy, work happens in tiles or windows, threads come from `core.parallel`.
- A result that takes time is written under a temporary name and renamed when it is complete (`core.record.complete`).
- A mistake of the user is a `ValueError`, `FileNotFoundError` or `ImportError` with a sentence that names the file and the way out; the command line prints it in one line. It is
  raised before the work starts.
- Heavy libraries (`matplotlib`, `spatialdata`, `scanpy`, `sopa`) are imported inside the functions that need them, so that
  `import slidereg` and `slidereg -h` stay quick and `register` works without the `final` extra.
