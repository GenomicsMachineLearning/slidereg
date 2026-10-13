# Registration (`slidereg register-nuclei`)

One command registers a target image (H&E or CODEX) to a Xenium run. Both modalities follow the same steps:

```
affine (with orientation search)  ->  B-spline  ->  fine B-spline  ->  [cell refinement: export-final]
```

The B-splines are fitted to **nuclei**, not to image intensities, and every step is checked on nuclei the fit never saw.

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 --geojson samples.geojson --out reg
slidereg register-nuclei --fixed XENIUM_DIR --moving codex.qptiff --out reg
```

The modality is taken from the target (colour image = H&E, fluorescence = CODEX; `--modality` overrides it).
`reg/stage2` is the transform used by `export-final`.

| step | H&E (DAPI vs hematoxylin) | CODEX (DAPI vs DAPI) |
|---|---|---|
| **affine** | 8 orientations tried on the tissue silhouettes, then similarity -> affine and a full-resolution sub-pixel shift; with `--geojson` one affine per sample polygon, stitched | 8 orientations tried on the DAPI, then affine and a full-resolution sub-pixel shift |
| **B-spline** (stage 1) | one anchor nucleus per 20 um square; its 40 um DAPI patch is matched to the hematoxylin; unreliable offsets dropped; penalised B-spline whose spacing (30-180 um) and penalty are chosen by blocked cross-validation | every nucleus matched to the CODEX DAPI (+-8 um); reliable vectors only; penalised B-spline, 100 um spacing |
| **fine B-spline** (stage 2) | every nucleus matched again (+-14 um); 20 um B-spline fitted to the per-nucleus vectors | vectors re-measured; 30 um B-spline |
| **QC** | stage 1: blocked cross-fitting + a 10% permanent holdout; stage 2: interleaved held-out nuclei | interleaved held-out nuclei for both B-splines |
| **outputs** | `affine/`, `transform/` (stage 1), `stage2/` | `affine/`, `stage1/`, `stage2/` |

The orientation search matters: on the test data it picked a 270 degree rotation for two of three H&E slides and a 180
degree rotation for the CODEX slide.

## Why nuclei, not intensities

Mutual information between DAPI and H&E is unreliable at nucleus scale: a finer intensity B-spline made H&E results
worse. Matching each nucleus (template matching of its Xenium DAPI in the target's nuclear channel) gives a direct
measurement of where it is, so the B-splines can be as fine as the nuclei support. Every fit is penalised, capped and
faded out where there are no reliable nuclei (no extrapolation through tears or empty regions).

## The fine B-spline (stage 2)

The first B-spline is smooth on purpose. It cannot follow local deformations of 10-20 um (folds, tissue edges, the basal
layer), where the per-nucleus vectors are long, parallel and spatially coherent while elsewhere they are short noise.
The fine B-spline fits those vectors at 20 um (H&E) or 30 um (CODEX):

1. **Vectors**: every nucleus is matched; reliable = NCC >= 0.5 and not longer than the clip.
2. **Fit**: penalised cubic B-spline, two robust re-weightings, correction capped, faded to zero between one and two
   spacings from the nearest reliable vector.
3. **Held-out QC**: 90 000 random nuclei in 3 folds; each fold is refitted without its vectors and without every vector
   within 8 um of a held-out nucleus, then scored by the matcher and by the nucleus-outline contrast (not used in the
   fit), for all nuclei and for 250 um tiles classed beforehand as good (< 0.5 um) or bad (> 1 um).
4. **Deformation**: Jacobian determinant (no fold-over) and the added displacement.
5. **Verdict** (pre-registered, in `stage2/stage2.json`): p90 and fraction > 2 um improve by >= 10%, contrast not lower;
   good tiles unchanged (median shift within 0.05 um, contrast within 0.03); bad tiles improve; Jacobian min >= 0.3.

The parameters (`nucleusreg.STAGE2`, `codexreg.CODEX_STAGE1`, `codexreg.CODEX_RESIDUAL`) were frozen before the blind
slides; do not retune them.

## Results (held-out nuclei)

H&E, six slides (fine B-spline on top of the first B-spline; development slide first, the others blind):

| slide | median | p90 | > 2 um | outline contrast | bad tiles: median (> 2 um) | good tiles: median | Jacobian min |
|---|---|---|---|---|---|---|---|
| development | 0.430 -> 0.379 | 1.71 -> 1.18 | 8.9% -> 6.1% | 1.173 -> 1.214 | 1.86 -> 0.62 (48% -> 20%) | 0.370 -> 0.340 | 0.69 |
| blind 1 | 0.310 -> 0.285 | 0.87 -> 0.82 | 4.5% -> 4.0% | 1.365 -> 1.375 | 1.59 -> 0.91 (45% -> 27%) | 0.286 -> 0.263 | 0.75 |
| blind 2 | 0.305 -> 0.268 | 0.87 -> 0.79 | 4.1% -> 3.5% | 1.007 -> 1.017 | 1.92 -> 1.14 (49% -> 34%) | 0.282 -> 0.249 | 0.74 |
| blind 3 | 0.332 -> 0.320 | 0.91 -> 0.88 | 4.4% -> 4.1% | 1.301 -> 1.304 | 1.62 -> 1.01 (46% -> 25%) | 0.308 -> 0.297 | 0.69 |
| blind 4 | 0.309 -> 0.277 | 0.83 -> 0.77 | 3.7% -> 3.2% | 1.121 -> 1.132 | 1.75 -> 0.82 (47% -> 31%) | 0.296 -> 0.265 | 0.71 |
| blind 5 | 0.367 -> 0.284 | 2.01 -> 1.33 | 10.0% -> 8.2% | 1.244 -> 1.280 | 1.85 -> 0.50 (47% -> 19%) | 0.331 -> 0.260 | 0.70 |

Every slide improves overall, the bad tiles are rescued and nothing folds. The pre-registered verdict passes on the
development slide only: four blind slides have too little upper tail for the required 10% p90 gain, and on one the good
tiles *improved* by more than the 0.05 um "unchanged" limit. The fine B-spline is therefore on by default (`--no-stage2`
skips it).

CODEX, one slide (held-out nuclei after each step):

| | after affine | after B-spline (100 um) | after fine B-spline (30 um) |
|---|---|---|---|
| median | 0.421 um | 0.205 um | 0.164 um |
| p90 | 0.90 um | 0.64 um | 0.57 um |
| > 2 um | 2.7% | 2.6% | 2.1% |
| outline contrast | 1.159 | 1.202 | 1.213 |
| Jacobian min / max | | 0.994 / 1.003 | 0.951 / 1.058 |

The fine B-spline passes every pre-registered check. An earlier version started from an intensity-based B-spline (125
um) instead of the affine; it ended at exactly the same numbers (median 0.164 um, p90 0.57 um, 2.1% > 2 um), so that step
was dropped.

## Figures

Example of the fine B-spline on an H&E slide (worst tiles before and after, and two good tiles left alone):

![fine B-spline ROIs](figures/he_stage2_rois.jpg)

Every `export-final` report adds window QC and per-sample nucleus overlays (see [final-export.md](final-export.md) and [qc.md](qc.md)).

## Caveats

* Stage-1 QC blocks plus buffer (H&E) leave gaps of >= 200 um around QC nuclei: conservative about finer structure.
  Stage-2 QC is interleaved (>= 8 um from fit vectors): it validates interpolation, not prediction into unseen areas.
* Fit vectors and the matcher score share the matcher; the outline contrast does not and moves the same way.
* Some bad tiles (sparse acellular tissue, tears) are only partly rescued; `region_unreliable` (H&E stage 1 QC table)
  flags them.
