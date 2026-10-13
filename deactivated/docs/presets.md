# Presets: the elastix recipes

You do not choose a preset in the workflow. `register-nuclei` uses one internally for its **affine** step (orientation
search + affine on image intensities, with elastix); the B-spline and the fine B-spline are fitted to nuclei and are
not presets ([registration.md](registration.md)).

Presets matter only for the lower-level command `slidereg register --preset NAME`, a single intensity-based registration
(for a quick check, another pair of images, or to force an orientation and pass the result to `register-nuclei
--affine-dir`). `slidereg presets` lists them, `slidereg presets NAME` prints one, `sr.get_preset(name)` returns a copy.

| preset | what it runs | used by |
|---|---|---|
| `dapi_affine` | 8-orientation search -> affine -> full-resolution sub-pixel shift (DAPI vs DAPI) | the affine of `register-nuclei` for CODEX |
| `he_dapi_affine` | silhouette pre-alignment with 8-orientation search -> similarity -> affine -> sub-pixel shift (DAPI vs hematoxylin) | the affine of `register-nuclei` for H&E |
| `xenium_codex` | orientation search -> affine -> 125 um intensity B-spline -> sub-pixel shift (DAPI vs DAPI) | `register` (default); a one-shot intensity registration |
| `same_slide_DAPI` | the same recipe for any DAPI-vs-DAPI pair of the same section | `register` |
| `affine_only` | affine | `register` |
| `rigid_only` | rotation + translation | `register` |
| `he_dapi` | **deprecated** (pre-alignment -> similarity -> affine -> intensity B-spline -> window correction) | replaced by `register-nuclei` |

Notes:

* The orientation search tries the 8 flips / rotations and keeps the best: on the test data a 270 degree rotation for two
  of three H&E slides and 180 degrees for the CODEX slide.
* H&E: the hematoxylin stain (nuclei bright, like DAPI) is registered against Xenium DAPI. The silhouette pre-alignment
  stops a slide of many similar sections from locking on to the wrong pairing; the similarity step absorbs a slightly
  wrong pixel size. Most H&E TIFFs carry no pixel size: pass `--moving-px-um` (often 0.25).
* The pyramid levels used for the registration are calibrated (see [conventions](conventions.md)) and the final
  sub-pixel shift is measured at full resolution.
* An intensity B-spline (as in `xenium_codex`) is not needed before the nucleus B-splines; on the CODEX test slide it
  differed from a pure affine by a median 0.4 um (max 3 um), well inside what the first nucleus B-spline corrects.

## Making your own

```python
import slidereg as sr
p = sr.get_preset("affine_only")
p.stages[0].coarsest_um = 100
res = sr.register(fixed, moving, p)
```

or a YAML file for the CLI (`slidereg register --config my.yaml ...`, see the [CLI reference](cli.md)).
