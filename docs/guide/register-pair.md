# Register one pair of images

[`slidereg register`](register.md) is the command for everyday use. Behind it, `register-nuclei` matches one image to one Xenium run.
Use it directly when you want every option of that step, or when you have scripts of slidereg 0.3.

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 --out reg_he
slidereg register-nuclei --fixed XENIUM_DIR --moving scan.qptiff --out reg_codex
```

Every image needs an output folder of its own.

Here `--fixed` is the Xenium run whose nuclei are used, and the transform leads from it to the other image. The folder `stage2` is what
`export-final` takes:

```bash
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 reg_he/stage2 --out export --slide slide1
```

`export-final` stops when the transform was made for images of another size or pixel size, and warns when it was made with another file (a transform of
version 0.3 does not name its files, so there only the size can be compared).

Repeat the command to go on after an interruption. Finished steps are used again only for the same images, settings and polygons; with others they are made again and
**replace** the former result. Steps of slidereg 0.3 are the exception: they are used as they are, with a warning. To register such a slide again, give a new folder.

## The two recipes

The recipe follows from the images. `--modality he` or `codex` overrides it.

| | an H&E against DAPI | DAPI against DAPI (CODEX, IF) |
|---|---|---|
| **first alignment** | from the position of the tissue: 8 orientations on its outline and the nuclear density, then an affine; with `--geojson` one affine per sample | 8 orientations on the nuclear stain, then an affine; when the result does not fit, once more from the position of the tissue; with `--geojson` one affine per sample |
| **coarse B-spline** | one nucleus per 20 µm square; its 40 µm surroundings are matched; spacing (30-180 µm) and stiffness chosen by cross-validation | every nucleus is matched; spacing 100 µm |
| **fine B-spline** | every nucleus is matched again; spacing 20 µm | the same; spacing 30 µm |
| **check** | nuclei that were kept out of the fit | the same |
| **folders** | `affine/`, `transform/` (coarse), `stage2/` (fine) | `affine/`, `stage1/` (coarse), `stage2/` (fine) |

How and why: [registration](../methods/registration.md).

### What it prints

The summary on the screen tells for each step how far nuclei that were kept out of the fit are off, `before` and `after` it, and gives a `verdict` with `"passed": true` or `false`. This is **not** the verdict `good`, `check` or `failed` of `register`. It asks
whether the fine B-spline improved the slide in every point of a strict list, for example 10% fewer nuclei that are more than 2 µm off. When the step before was good already, there is
little left to improve, and `false` is the normal answer: five of the [six slides tested](../methods/validation.md) got it, and all of them became better. Look at
`median_um` and `p90_um` under `stage2`, `all`, `after` instead: on good slides about 0.3 and 0.8 µm for an H&E, 0.2 and 0.6 µm for CODEX. The same numbers are in `stage2/stage2.json`.

## Useful options

| option | |
|---|---|
| `--moving-channel NAME` | the nuclear channel, when its name does not say so |
| `--geojson FILE`, `--mapping FILE` | sample polygons and their ids ([samples](samples.md)) |
| `--no-crop` | ignore the polygons for the first alignment |
| `--nuclei DIR` | a folder with nuclei (`segment-nuclei`); then `--fixed` can be any image ([without a Xenium run](without-xenium.md)) |
| `--no-stage2` | stop after the coarse B-spline |
| `--qc-max-nuclei N` | nuclei measured for the check (default 100,000) |
| `--affine-dir DIR` | take the first alignment from an earlier run |
| `--cache-dir DIR` | where the smaller copies of a large H&E are kept, to share them between runs |

All options: [command line](../reference/cli.md#register-nuclei).

## Look at one transform

`qc-images` draws nuclei and cell outlines for any stored transform, one window per sample. The polygons are in pixels of the fixed image. It needs outlines of the nuclei on
the fixed image: a Xenium run brings them, a registration without one has them in `reg/nuclei` (`--nuclei reg/nuclei`):

```bash
slidereg qc-images --transform reg_he/stage2 --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 \
    --geojson samples.geojson --out-dir qc
```

## In Python

```python
from slidereg import load_result, register_nuclei

register_nuclei("XENIUM_DIR", "he.tif", "reg_he", moving_pixel_size_um=0.25, geojson="samples.geojson")
t = load_result("reg_he/stage2")
x, y = t.to_moving_um([1000.0], [2000.0])           # um in the Xenium run -> um in the H&E
```

Settings of the H&E recipe can be changed by name (`register_nuclei(..., anchor_um=15)`); they are listed under
[settings of the H&E recipe](../reference/config.md#settings-of-the-he-recipe). They were chosen on one slide and then tested on
five that had not been looked at before, so change them only if a check tells you to.
