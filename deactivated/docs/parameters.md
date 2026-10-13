# Settings (parameters) explained

You can use `slidereg` without changing any setting: the presets already contain sensible values. This
page is for when you want to understand or tune them. Each setting is explained in plain words, with
what changing it does, and when it is worth touching. Words you do not know are in the
[glossary](concepts.md#glossary).

**How to change a setting**

- On the command line: `--set STAGE.NAME=VALUE`, e.g. `--set bspline.grid_um=90`. `STAGE` is the
  stage's name (`affine`, `bspline`, ...) or its position (`0` = first stage, `1` = second).
- In Python: pass `overrides=["bspline.grid_um=90"]` to `register`, or build the stage yourself:
  `sr.BSpline(grid_um=90)`.
- Always re-run `slidereg qc` after a change; do not judge only by one overlay.

**A word of caution:** the advice below comes from one Xenium + CODEX slide pair. It is a good
starting point, not a rule.

## 1. Choosing which stages to use

| stage | it can... | use it when |
|---|---|---|
| `Translation` | shift | the images already match in size and angle |
| `Rigid` | shift + rotate | same instrument, same scale, just placed differently |
| `Similarity` | shift + rotate + resize equally in both directions | scale differs a bit |
| `Affine` | shift, rotate, resize differently in x and y, shear | the normal first stage between two instruments |
| `BSpline` | bend different regions by different amounts | the tissue is slightly distorted between scans |

A `BSpline` stage should come **after** a linear stage (`Affine` etc.), so it only has to fix what is
left. Use the simplest list that works: more freedom means more risk of fitting noise.

## 2. Settings every stage has

| setting | default | what it means | when to change it |
|---|---|---|---|
| `coarsest_um` | 50 (linear stages), 13 (B-spline) | how blurry/small the first attempt is, as µm per pixel. A larger number means the stage starts by looking at larger structures. | **the most important one.** Increase it if the result is tens of µm off or a stage "locks on" to the wrong thing; the stage is more robust but starts less precisely. |
| `factors` | none | the exact list of shrink steps, e.g. `(32, 16, 8, 4, 2, 1)` (the number is how many times smaller the image is shrunk at each step). Overrides `coarsest_um`. | only if you want full manual control |
| `iters` | 256 | the maximum number of improvement steps at each sharpness level | increase if elastix stops before converging (log shows it hit the maximum); costs time |
| `metric` | `mi` | how "similar" is measured. `mi` (mutual information) works when the two images look different (fluorescence vs H&E); `ncc` (correlation) and `msd` (squared difference) assume they look alike | use `ncc` for two images of the same kind (e.g. DAPI vs DAPI) if `mi` struggles |
| `bins` | 32 | resolution of the histogram used by `mi` | rarely; 32–50 are typical |
| `sampler` | `random` | which pixels are looked at in each step. `random` picks a fresh random set each time (fast, robust); `full` uses all pixels (slow, repeatable) | `full` if you need an exactly repeatable result |
| `samples` | 8000 (linear), 10000 (B-spline) | how many pixels are looked at per step | more = smoother and slower; try it if results vary between runs |
| `init` | `geometrical_center` | first stage only: where it starts. `center_of_gravity` starts by matching the bright mass of the images | use `center_of_gravity` if the tissue is far from the image centre |
| `extra` | empty | any other elastix setting, e.g. `{"MaximumStepLength": 2}` | for elastix experts |

### The key idea: start blurry, then sharpen

Registration works best when it first finds the rough position on a blurry, small copy of the images,
and only then fine-tunes on sharper copies. `coarsest_um` sets how blurry the first copy is. If it is
too sharp, the search can match the wrong nucleus to a neighbouring one and get stuck (this happened
in testing: a start that was too sharp left the result about 100 µm off). If a registration is
clearly wrong, make `coarsest_um` bigger before trying anything else.

## 3. Settings of the `BSpline` stage

| setting | default | what it means | when to change it |
|---|---|---|---|
| `grid_um` | 125 | the distance between the control points that bend the image, in µm. A **smaller** number lets the image bend in smaller regions | in testing at 0.85 µm per pixel, 60 and 125 µm gave similar results; at the coarser 1.7 µm per pixel, 60 µm and 30 µm were **worse** (they fit noise). Increase (125–250) for noisy or dissimilar images; decrease only if the QC shows structured local error |
| `bending_weight` | 1.0 | how strongly bending is discouraged (a smoothness penalty). 0 turns it off | raise it (2–5) if the result looks unnaturally wobbly; lower it if real distortion is not being captured |

## 4. Settings for the whole registration (`register`, `register_paths`, `register` command)

| setting | default | meaning |
|---|---|---|
| `orientation` | from the preset | which way the moving image is rotated/flipped first. `auto` tries all 8 and keeps the best; `none` leaves it alone; `T,K` forces one (`T` = 1 to flip/transpose first or 0 not to; `K` = number of 90° turns) |
| `target_um` / `--target-um` | from the preset (0.85 µm per pixel for `xenium_codex`) | how sharp the images are that registration works on; the closest available level of each file is used |
| `refine` / `--refine`, `--no-refine` | from the preset (on for `xenium_codex`) | after registering, measure and remove a small constant sideways offset on the sharp images |
| `field_spacing_um` | the smaller of 20 µm and one sixth of the B-spline grid | how finely the result is written down. You almost never need to change it |
| `qc` / `--no-qc` | on | the quick check printed at the end of `register` |
| `*_channel`, `*_px_um`, `*_kind` | from the preset / the file | which channel to use, the pixel size if the file has none, and the file type if it cannot be guessed |

### What is "the orientation"?

Think of the moving image as a photo that might be upside-down, mirrored, or turned by 90°. There are
exactly 8 possibilities (4 turns, each with or without mirroring). `T,K` means: if `T` is 1, first
flip the image across its diagonal (a "transpose"); then turn it counter-clockwise by `K` × 90°. The
CODEX test slide needed `0,2`: no flip, turned 180°. `slidereg` normally finds this itself.

## 5. Practical tuning recipes

| situation | try |
|---|---|
| result is wildly wrong | check the overlay; set `--orientation`; raise `affine.coarsest_um` (e.g. 100) |
| good overall, but local errors in some regions | add or keep a `BSpline` stage; try `bspline.grid_um` 100 or 90; compare with QC on the same windows |
| B-spline looks wobbly / unrealistic | raise `bspline.bending_weight`, or use a larger `grid_um` |
| results change between runs | raise `samples` (or `sampler=full`) so the result is steadier |
| images look very different (e.g. H&E vs DAPI) | keep `metric=mi`; use a larger `coarsest_um` and a larger B-spline grid |
| images are already nearly aligned | `rigid_only` or `affine_only`; they are fast |

## 6. Nucleus-level settings (current workflow)

The coarse stages above give a tissue-level alignment at about 1 um. The nucleus-level steps are fixed recipes; their
parameters were chosen on one slide and validated blind, so change them only with a held-out check.

| step | where | key settings (defaults) |
|---|---|---|
| H&E B-spline | `register-nuclei` (`nucleusreg.DEFAULTS`) | `--anchor-um` 20, `--patch-um` 40, `--ncc-floor` 0.5, control spacing and penalty by blocked CV, `--holdout-frac` 0.1, `--k-folds` 4 |
| H&E fine B-spline | `nucleusreg.STAGE2` (frozen) | 20 um spacing, lambda 0.3, search +-14 um, correction cap 20 um; `--no-stage2` to skip |
| CODEX B-spline / fine B-spline | `codexreg.CODEX_STAGE1` / `CODEX_RESIDUAL` (frozen) | 100 um then 30 um spacing, lambda 1, search 8 um, clip 7 um, cap 8 um |
| per-cell proposals | `cellanchor.CELL_ANCHOR` (frozen) | search 6 um, 0.4 <= shift <= 4 um, NCC >= 0.6, NCC gain >= 0.05, contrast gain >= 0.10, neighbour deviation <= 3 um |
| export | `finalexport.FINAL` / `export-final` options | `--null-ratio-min` 2, `--r-gap-um` 1, `--r-allow-um` 1, `--area-flag` 0.2, `--contrast-fail-quantile` 0.05, `--margin-um` 100 |

The window-based local refinement (`refine-local`) and `autotune` are deprecated
([deprecated/finer-local-correction.md](deprecated/finer-local-correction.md)).

## 7. What the B-spline can and cannot do (evidence)

It is natural to expect that a finer B-spline grid registers nuclei better. On the H&E-to-Xenium test
slide it did not. All rows use the same 800 windows and the same pre-alignment and global refinement:

| registration pixel size | B-spline grid | median | p90 | windows > 1 µm | > 2 µm | Jacobian min |
|---|---|---|---|---|---|---|
| 1.7 µm | 125 µm | 0.79 µm | 1.69 | 34% | 5.9% | 0.97 |
| **0.85 µm** | **125 µm** | **0.58 µm** | **1.29** | **21%** | **3.4%** | 0.98 |
| 0.85 µm | 60 µm | 0.80 µm | 1.82 | 38% | 7.8% | 0.93 |
| 0.85 µm | 125 µm, then a second 40 µm stage | 0.84 µm | 2.05 | 42% | 10.6% | 0.87 |
| 0.85 µm | 30 µm, bending weight 3 | 1.18 µm | 2.70 | 59% | 21% | 0.71 |

Registering at a finer pixel size helps; a finer grid hurts, because mutual information between DAPI and
H&E is not reliable at nucleus scale, so a flexible B-spline fits noise. (The last column is the smallest local area change of the transform; 0.71 means the tissue is locally compressed by up to 29%, which is not physical.) The rare very bad windows
(about 1% over 5 µm) did not move with any B-spline setting. The local refinement of section 6 on top
of the 0.85 µm / 125 µm row brought the median to 0.29 µm and the windows over 1 µm to 6.5% (random windows, so
the number is optimistic; the spatially held-out estimate is a median of 0.25 µm).

Practical consequence: keep the intensity B-spline coarse (about 125 µm) and register at about 0.85 µm per pixel; the
nucleus-scale flexibility comes from B-splines fitted to nuclei (`register-nuclei`).
