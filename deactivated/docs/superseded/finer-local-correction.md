> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use register-nuclei (stage 1 + stage 2) instead. Kept for reference.

# A finer local correction (`--finer-local`, `refine-local --finer`)

> **Experimental.** Built to remove the 2 to 8 µm local displacements that stay after the usual local step on slide F. It works when the
> displacement is a smooth field (it does on synthetic data), but **on F the displacement that is left is not predictable at fine scales**,
> so the honest gain is small and the badly aligned windows are not fixed. Off by default.

The usual local correction (`refine_local`) measures the residual shift in 60 µm windows on an 80 µm grid and fits a field smoothed over at least
40 µm (chosen by cross-validation). The finer version adds stages with smaller windows and a finer field.

```bash
slidereg register-samples ... --cell-mask --finer-local --out OUT/registration        # in the registration
slidereg refine-local --fixed $X --moving $H --moving-px-um 0.25 --transform OUT/registration/stitched_before_local \
        --out OUT2 --finer --cell-mask OUT/registration/masks/cell_mask_cell.npy        # or on a saved transform
```

## What is implemented

* **A schedule of stages** (`refine_local(schedule=...)`, `localrefine.multiscale_schedule()`): 60 µm windows on an 80 µm grid, then 40 µm on 40 µm, then
  30 µm on 30 µm, each with smoothing scales matched to its grid (down to 15 µm) and **its own cross-validation**. Windows never overlap, so the folds stay
  independent. A stage is applied only if its held-out error beats "no correction" by `min_gain` (5%); a stage that fails ends and the next one runs.
* **A finer transform**: the field nodes (20 µm) cannot follow a 25 µm structure, so the field is resampled to 15 µm nodes (`DisplacementField.resampled`) before a fine stage.
* **Measurement on the cell-structure images** (`cell_mask=`): both windows are multiplied by the [cell mask](cell-mask.md); windows with fewer than 5% cells are skipped.
* **18 times faster measurement**: `fine_patch_qc` now reads and warps one 480 µm block at a time and cuts the windows from it (the same pixels as before;
  identical results for the raw images, 3600 windows in 5 s instead of 89 s). That is what makes 30 000 to 60 000 windows per stage affordable: the finer correction of a whole slide takes about 5 minutes.
* **A held-out check for the whole schedule** (`validate_holdout(schedule=..., cell_mask=...)`): the slide is cut into 80 µm squares coloured like a checkerboard; the correction is fitted
  only on windows wholly inside the training squares and scored on 60 µm windows in the test squares, always measured on the raw images.

## What the data say (slide F)

1. **Synthetic test.** A deformation that changes over 35 µm: the usual local step leaves the median residual at 1.7 µm (before: 1.6); the finer schedule brings it to 0.4 µm.
   So the machinery works when the structure is there (`tests/test_localrefine.py`).
2. **How fast does the residual change on F?** Dense windows (20 µm spacing) in two epidermis patches: the shifts of two windows 20 to 40 µm apart already differ by
   0.25 to 0.4 µm rms, and that difference stops growing beyond about 60 µm. The large residuals form compact clusters 100 to 300 µm across, inside which the vectors change direction
   from one window to the next.
3. **Can a field learn it?** Fitting on a checkerboard of 40 µm windows and predicting the other half, the held-out error of the windows that were more than 1 µm off falls by
   0.7% to 8% (patch A and B, best scale 30 µm), and by 0 to 5% over all windows. With shrinkage of small shifts, nothing. At 40 and 30 µm the residual is almost unpredictable from the neighbours.
4. **A dense optical flow does not change that.** A TV-L1 flow between the two cell-structure images raised the contrast of the hematoxylin inside Xenium nucleus outlines by about 0.2 (1.48 to 1.69 and 1.49 to 1.72),
   but that is the same information the flow was fitted on (the outlines are derived from the DAPI); its mean displacement is only 0.3 to 0.4 µm, so it is mostly adjusting nucleus
   shape. Fitted without the held-out squares and applied there, it changed nothing (windows over 1 µm: 18% to 20% in patch A; 0% in B): the same unpredictability. It is not in the tool.

**Held-out result** (the conservative figure; 4071 test windows never used for fitting; cell-structure images):

| local step | median | p90 | over 1 µm | over 2 µm |
|---|---|---|---|---|
| none | 0.256 µm | 0.935 | 9.4% | 5.6% |
| usual (60/80 µm) | 0.190 | 0.884 | 9.1% | 5.5% |
| finer, with stage 2 forced to apply (40/40 µm) | **0.166** | **0.856** | **8.7%** | 5.5% |

In the actual run (full data) cross-validation applied stage 1 and one iteration of stage 2 (held-out error 0.252 to 0.238 µm), and rejected stage 3 (30 µm) and the second iteration.
So the finer correction gives **a small real gain in the bulk (the median window 0.02 µm better, p90 0.03 µm) and leaves the tail as it is**.

**In-sample QC overstates it.** The usual 1500 random QC windows, measured after the full-data fit on the raw images, show the finer run at median 0.095 µm and p90 0.322
(against 0.136 and 0.436 for the baseline), 589 windows better and 140 worse, nuclear contrast 1.179 to 1.189. But the 40 µm windows of the fit cover the whole tissue, so almost every QC
window overlaps data the field was just fitted to cancel. Do not quote those numbers as accuracy; the held-out table above is the figure to use.

**Use.** For slides like F, leave it off: the gain is below 0.05 µm. Try it when you know the deformation is smooth at a fine scale (check with the held-out validation, which tells you in about 4
minutes whether stage 2 helps). The windows that are still more than 2 µm off (31 of 33 in the cell-structure run) are neighbour-to-neighbour incoherent displacements in sharp, nuclei-rich epidermis; no smooth field
fits them, and a dense flow would be fitting nucleus shape rather than tissue motion.

The pictures and tables are in `HE_slideF_cellmask_finer/results/qc/` (made with `examples/batch_he/qc_mask_compare.py`).
