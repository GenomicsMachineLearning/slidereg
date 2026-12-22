# slidereg

**Line up whole-slide images of the same tissue section (Xenium, CODEX/PhenoCycler, H&E) down to the single cell, and
deliver the result as SpatialData archives.**

You have a Xenium run and a second image of the same section from another instrument. They do not align: they are
rotated, scaled differently and locally distorted. `slidereg` registers them on nuclei, checks the result on nuclei the
fit never saw, moves individual cells where the evidence supports it, and writes the target image, the Xenium masks,
transcripts, expression and (for CODEX) protein per cell into one archive per slide and per sample, with an HTML report.
Any archive can be opened in Xenium Explorer, with the H&E already aligned (`export-explorer`).

The coarse alignment uses [elastix](https://elastix.dev) (through `itk-elastix`); everything at the nucleus level is done
in `slidereg`.

## The workflow

One path for H&E and CODEX:

```
affine (with orientation search)  ->  coarse B-spline  ->  fine B-spline  ->  cell refinement
\______________________ register-nuclei ______________________/     \ export-final /
```

```bash
pip install -e ".[final]"                          # see docs/installation.md

slidereg register-nuclei --fixed XENIUM_DIR --moving TARGET --out reg
slidereg export-final    --xenium XENIUM_DIR --target TARGET --stage2 reg/stage2 --out final --slide slide1
slidereg export-explorer final/slide1.zarr.tar.gz --out explorer/slide1     # optional: Xenium Explorer folder
```

`TARGET` is an H&E TIFF (add `--moving-px-um` / `--target-px-um` when the file has no pixel size) or a CODEX `.qptiff`.
The variations are at the two ends: several samples on one slide (`--geojson` at the start, [step by step](docs/mapping.md)) and the CODEX protein
aggregation (at the end). See [docs/workflow.md](docs/workflow.md).

![nucleus overlay per sample](docs/figures/qc_nuclei_by_sample.jpg)

One run, one picture per question: nucleus overlay per sample (above), per-cell ROIs, cell outlines on the target and
window-shift statistics are shown in [docs/qc.md](docs/qc.md).

## Commands

| command | purpose |
|---|---|
| `register-nuclei` | affine -> coarse B-spline -> fine B-spline, checked on held-out nuclei; `reg/stage2` is the input of `export-final` |
| `export-final` | cell refinement, masks, polygons, transcripts, cell table, QC, `.zarr.tar.gz` per slide and per sample, `REPORT.html` |
| `export-explorer` | an `export-final` archive as a Xenium Explorer folder: Xenium DAPI (+ CODEX channels) as the morphology, the H&E on the same grid (*Add image* > "Yes, skip alignment", no alignment file), cells, counts, transcripts, cell groupings (`--annotation`) |
| `segment-tissues` | outline and number the tissue pieces of a Xenium morphology TIFF as GeoJSON polygons, to review in Xenium Explorer |
| `edit-tissues` | correct those polygons: cut one that holds N tissues, merge several |
| `map-tissues` | give the pieces their sample ids: AI readers compare them with a hand drawing, a person corrects `mapping.csv` (or fills it in) |
| `unpack` | extract a `.zarr.tar.gz` once into `$TMPDIR` and print the path (`slidereg.open_zarr_targz` in Python) |
| `qc-images` | cell-level QC pictures: nucleus overlay per sample, cell outlines on the target |
| `presets` | list the affine recipes |

## Documentation

| | |
|---|---|
| [Workflow](docs/workflow.md) | the one path, what varies, examples. Start here. |
| [Installation](docs/installation.md) | installing, clusters, what to do if it fails |
| [Registration](docs/registration.md) | `register-nuclei`: affine, coarse and fine B-spline, held-out QC, results |
| [QC pictures](docs/qc.md) | the five QC figures of a run, with one example slide and how to read them |
| [Cell anchor](docs/cell-anchor.md) | per-cell translations, the gate and the null control |
| [Final export](docs/final-export.md) | `export-final`: relaxation, outputs, cell-table columns, reading an archive |
| [Xenium Explorer](docs/explorer.md) | `export-explorer`: opening an archive in Xenium Explorer, the files, loading the H&E |
| [Many tissues on one slide](docs/mapping.md) | step by step: outline, correct, sample ids (with AI or by hand), register and export per sample; the mapping file |
| [Example: 79 tissues](docs/example-multi-tissue.md) | the same steps on a real slide, with the pictures |
| [Tissue pieces](docs/tissues.md) | `segment-tissues`: polygons per tissue piece from one TIFF, review flags, limits |
| [CLI reference](docs/cli.md) | every command and option |
| [Conventions](docs/conventions.md) | coordinates, label ids, file contents |

Features that are no longer part of the workflow (old commands, their tests and docs) are kept in
[`deactivated/`](deactivated/README.md); they are not installed or tested.

## How far to trust it

- H&E: on six slides, held-out median per-nucleus error 0.27-0.38 um after the fine B-spline, which rescues locally
  deformed regions and leaves good ones unchanged ([details](docs/registration.md)).
- CODEX: on one slide, held-out median 0.16 um, p90 0.57 um, 2.1% of nuclei above 2 um ([details](docs/registration.md)).
- Cell refinement passed the null control on all seven slides so far (ratio 2.05-2.68); a slide that fails it keeps the
  masks as registered. Transcripts keep Xenium's cell assignment; for shifted cells a few % fall outside their final mask
  (recorded per cell).
- Check every slide's `REPORT.html` (how to read it: [docs/qc.md](docs/qc.md)). Only 2D images are supported; the transform maps Xenium -> target.

## Development

```bash
pip install -e ".[dev,final,explorer]"
pytest -q
```

MIT licence.
