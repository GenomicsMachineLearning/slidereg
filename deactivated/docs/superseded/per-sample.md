> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use register-nuclei --geojson (per-sample affine inside it) instead. Kept for reference.

# Registering each sample separately (`register-samples`)

Use this when one slide carries **several separate tissue samples** (sections) and you have a polygon for
each (for example the `SampleCoordinates.geojson` drawn on the Xenium image, or one made automatically
by [`slidereg find-tissue`](find-tissue.md)). If your slide is one piece of
tissue, use `slidereg register` instead.

## Why register samples separately

Every section on a slide can shift, rotate or stretch a little **on its own** between the two scans. A single
whole-slide B-spline has to compromise across all of them, and the gaps between sections give it no
information. Registering each sample separately lets each one have its own affine and its own B-spline, and
it is also naturally parallel: samples are independent, so several can be registered at the same time.

On the test slide (20 skin sections, Xenium + H&E) this lowers the median error and the share of windows
more than 1 µm off (numbers below). The gain in nucleus contrast is small, the windows more than 2 µm off are
not removed, and the total time is about the same.

## The strategy, step by step

1. **Whole slide, coarse (about 1 minute).** Silhouette pre-alignment, then similarity → affine at 1.7 µm
   per pixel. This registers the two whole slides well enough to know where each sample is. There is no
   B-spline at this stage.
2. **Move the sample polygons.** Each polygon's box (plus a margin, default 300 µm) is the region to crop.
3. **Crop both images to each sample.** The Xenium DAPI is cropped directly. The H&E is **pre-warped through
   the whole-slide transform onto the Xenium grid**, so the two crops start nearly aligned (the later steps
   only have to fix what is left). Both crops are **blanked outside the sample polygon** (dilated by 40 µm) so
   a neighbouring section that moves differently cannot pull the fit.
4. **Register each crop pair** with the preset's affine → B-spline stages at 0.85 µm per pixel. Several
   samples run at once, each in its own process.
5. **Compose and check.** Each sample's transform is composed with the whole-slide one, `T(p) = T0(p + D(p))`
   (not a sum of displacements). It is **accepted only if it beats the whole-slide *affine* transform on an
   independent check inside that polygon**: the median nucleus-outline contrast of up to 300 nuclei, which does
   not use the measurement that the registration or the local step fit with. Otherwise the whole-slide transform
   is kept for that sample (the fallback). This is a low bar, because a per-sample B-spline nearly always beats
   an affine. All 20 samples passed on the test slide, so the fallback has only been tested on synthetic
   data.
6. **Stitch into one whole-slide transform.** Inside each polygon the sample's transform has full weight; across
   a margin outside it (default 150 µm) it blends linearly into the whole-slide field. A sample's weight is **zero
   inside every other polygon**, so a neighbour closer than the margin cannot act there. The result is an
   ordinary transform, so `apply polygons`, `apply geojson`, `apply tiff`, `qc`, `qc-images`, `figure` and the
   rest work unchanged.
7. **After stitching: one global translation refinement** measured on the stitched transform (about 0.5 µm; leaving it out put the
   per-sample result behind the whole-slide one before the local step in half of the cases, applying it puts it ahead in
   19 of 20), then **local refinement, once, on the whole slide** ([Parameters](../parameters.md#6-local-refinement-measured-on-nuclei-refine-local)).

## Running it

```bash
slidereg register-samples --fixed $X --moving $H --moving-px-um 0.25 --geojson $G \\
                          --preset he_dapi --out OUT --cache-dir cache
```

| option | default | meaning |
|---|---|---|
| `--geojson` | required | the sample polygons (in Xenium pixels unless `--in-px-um` says otherwise) |
| `--global-target-um` | 1.7 | pixel size of the whole-slide affine step |
| `--target-um` | the preset's (0.85) | pixel size of the per-sample step |
| `--margin-um` | 300 | crop margin around each polygon |
| `--feather-um` | 150 | width over which a sample's transform is blended into the whole-slide one outside its polygon |
| `--parallel N` | workers // 3 | samples registered at the same time (processes) |
| `--workers N` | scheduler allocation | total threads; each parallel sample gets `workers // parallel` of them |
| `--only NAME ...` | all | register only these samples (testing) |
| `--no-local-refine` | the preset's | skip the final local refinement |
| `--finer-local` | off | finer multi-scale local correction (experimental, see [Finer local correction](finer-local-correction.md)) |
| `--cell-mask` | off | register the DAPI and the hematoxylin only around the Xenium cells (experimental, see [Cell-structure images](cell-mask.md)) |
| `--mask` | off | register only where both images are in focus and on tissue (experimental, see [Quality mask](masking.md)) |

On 12 CPUs it runs 4 samples at a time with 3 threads each. Memory grows with the number of parallel samples
(each holds a crop of the order of 10 000 × 5 000 pixels).

Output folder (works as `--transform OUT` for every other command):

| path | content |
|---|---|
| `OUT/transform/` | the final transform (stitched + local refinement) |
| `OUT/stitched_before_local/` | the stitched transform before the local step (useful for `validate_holdout`) |
| `OUT/global/` | the whole-slide affine |
| `OUT/samples/<name>/` | each sample's registration in its crop frame (residual only) and elastix log |
| `transform/transform.json → samples` | per sample: accepted or fallback, the two contrast values, time |

**`field.npz` is the transform.** The elastix parameter files in `transform/elastix/` and
`transform.json → transform_maps` describe only the elastix stages of the whole-slide affine. The per-sample
registrations, the stitching and the local refinement change `field.npz` only; do not use the elastix text files
with transformix for this result.

## How good is it?

The full tables, the three kinds of measurement and their caveats are in [H&E to
Xenium](he-xenium.md#how-good-is-it). In short, on the test slide (20 skin sections), per-sample registration versus the
whole-slide registration, spatially held-out windows (the conservative test):

| | whole-slide | **per-sample (final)** |
|---|---|---|
| before the local step: median / p90 / windows > 1 µm | 0.63 / 1.64 µm / 26% | **0.26 / 0.74 µm / 7.4%** |
| after the local step: median / p90 / windows > 1 µm | 0.25 / 1.09 µm / 11% | **0.14 / 0.60 µm / 6.9%** |
| windows > 2 µm (after) | 5.5% | **5.0%** |

On random windows (optimistic) the median is 0.095 µm (whole-slide 0.136 µm); the independent nucleus-outline contrast is
1.373 (whole-slide 1.347). Time on 12 CPUs: about 11 minutes (whole slide 65 s, 20 samples about 3 minutes, the global
shift and the local refinement the rest; the local step is whole-slide, so sample-level parallelism only speeds up the
middle stage and the total did not fall).

**The gain is in the bulk, not the tail:** the windows more than 2 µm off stay at about 5% (held-out). See "The tail,
honestly" in the H&E page; the short version is that a minority of them are measurable misalignments and none of the
strategies tried (including this one) removed them. The Case_93_1 window flagged earlier is a nuclear-signal artefact,
not a misalignment.

## Limitations

- **You need polygons**, and they should not overlap (overlapping bands are normalised, but two samples that
  overlap in space cannot both be right).
- The per-sample step starts from the whole-slide affine. If that is wrong by more than the margin (default
  300 µm), a sample can be cropped on the wrong tissue: check `OUT/global/` and the pre-alignment peak ratio
  first (a ratio below about 1.3 is ambiguous).
- A fixed-image mask for elastix did not work in this elastix build (it ran away even with the exact
  sampler), so each crop is **blanked** outside its polygon instead. A polygon that cuts through tissue
  therefore creates an artificial edge in both crops; the 40 µm dilation reduces this.
- The fallback to the whole-slide transform has never been exercised on real data (every sample was accepted); the
  decision rule is unit-tested (`tests/test_samples.py`).
- The acceptance check needs the Xenium nucleus outlines (`nucleus_boundaries.parquet`); without them every
  sample is accepted.
- The orientation (8 flips/rotations) is decided once, for the whole slide.

## Python

```python
import slidereg as sr
res = sr.register_samples(xenium_dir, "he.tif", "samples.geojson", "OUT", preset="he_dapi",
                          moving_pixel_size_um=0.25, cache_dir="cache", parallel=4, workers=12)
res.samples["per_sample"]["Case_88"]          # accepted?, contrast_global, contrast_sample, seconds
```

The building blocks are public: `sr.compose_field(residual_field, global_result)` computes `T0(p + D(p))` and
`sr.stitch(global_result, per_sample_results, polygons_by_name, feather_um)` builds the whole-slide field.
