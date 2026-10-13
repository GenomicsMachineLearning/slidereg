> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use export-final (per-cell shifts) instead. Kept for reference.

# Per-nucleus matching (`match-nuclei`)

> **Experimental.** Tried on slide F only. It finds something the window-based corrections cannot: the displacement that is left after
> registration is **real and shared by neighbouring nuclei**, but it changes over 10 to 20 µm, too fast for any transform field. It is therefore
> offered as a per-cell correction table, not as a transform, and is not part of `register-samples` or `export-samples` yet.

The window-based local corrections measure one shift per 40 to 60 µm window. Here every Xenium **nucleus** is its own measurement: the DAPI of the
nucleus (its polygon box plus 3 µm) is a template, searched by normalised cross-correlation in the hematoxylin of the H&E (pulled through the current
transform) within ±8 µm, with a sub-pixel peak.

```bash
slidereg match-nuclei --fixed $X --moving $H --moving-px-um 0.25 --transform OUT/registration \
        --out OUT/nuclei_own_shift.parquet --cell-shifts-out OUT/cell_shifts.parquet [--sigma-um 10]
slidereg apply polygons --transform OUT/registration --input $X --cell-shifts OUT/cell_shifts.parquet --output cells_on_HE_px.parquet
```

## What it produces

* `nuclei_own_shift.parquet`: one row per nucleus: `x_um, y_um` (centroid), `dx_um, dy_um` (the shift that registers the H&E there; the same sign as `slidereg qc` and
  `refine_local`, so a cell moves as `T(p - s)`), `score` (best NCC), `ncc0` (NCC as registered). 441 000 nuclei of slide F took 394 s on 12 threads.
* `cell_shifts.parquet`: the shift of each nucleus smoothed over its neighbours (Gaussian, `--sigma-um` 10; the own noise is about 0.3 to 0.4 µm, the smoothed value much less).
  `apply polygons --cell-shifts` moves every cell polygon by its own shift when it is carried onto the H&E. Python: `slidereg.nucleimatch.match_nuclei`, `cell_shifts`
  (`leave_self_out=True` gives a pure prediction), `transform_polygons(..., cell_shifts=)`, and for experiments `nucleus_field`, `refine_nuclei`, `holdout_predictions`.

## What it showed on slide F (the usual raw-image registration, local step included)

**Own shifts.** 441 174 of 479 483 nuclei matched (92%; 99% of them with NCC ≥ 0.5). The median own shift is 0.43 µm, p90 1.34 µm; 15.0% of the nuclei are more than 1 µm
and 6.3% more than 2 µm from their H&E position. NCC as registered 0.783, at each nucleus' own best shift 0.828. (A single nucleus is noisy, so these tails are wider than
the window figures: 4.7% of windows over 1 µm.)

**Neighbours agree.** Predicting a nucleus' shift from the nuclei around it, without itself (`leave_self_out`):

| neighbours within | nuclei with at least 5 | variance of the own shift explained (dx / dy) | nuclei with own shift > 2 µm that the neighbours confirm (agree within 1 µm) |
|---|---|---|---|
| 10 µm | 16% | 0.62 / 0.56 | 76% (of 1534) |
| 15 µm | 69% | 0.48 / 0.45 | 59% (of 11 881) |
| 25 µm | 91% | 0.37 / 0.34 | 33% (of 20 641) |

So the 2 to 8 µm displacements that the 40 µm windows could not predict are not noise: nuclei 10 µm apart share them. Their scale is 10 to 20 µm.

**Held-out check on the nucleus' own image.** The slide is cut into a checkerboard of blocks; the shift of every nucleus is predicted from the nuclei of the *other* blocks and the NCC of the nucleus
at that predicted shift is measured (an independent check: the prediction never saw this nucleus). 43 737 randomly chosen nuclei and the 65 163 nuclei with own shift > 1 µm:

| blocks / smoothing | nuclei | NCC as registered | NCC at the predicted shift | NCC at own best (upper bound) | improved / worse |
|---|---|---|---|---|---|
| 20 µm / σ 10 µm | all | 0.782 | **0.809** | 0.827 | 46% / 2.6% |
| 20 µm / σ 10 µm | own shift > 1 µm | 0.444 | **0.537** | 0.777 | 59% / 4.7% |
| 40 µm / σ 15 µm | all | 0.782 | 0.803 | 0.827 | 39% / 2.2% |
| 40 µm / σ 15 µm | own shift > 1 µm | 0.444 | 0.505 | 0.777 | 52% / 5.2% |
| 80 µm / σ 30 µm | all | 0.782 | 0.798 | 0.827 | 27% / 1.9% |
| 80 µm / σ 30 µm | own shift > 1 µm | 0.444 | 0.474 | 0.777 | 39% / 5.4% |

Neighbours within 10 to 20 µm close about 40% of the gap to the own-best NCC for all nuclei and 16% for the nuclei that are off by more than 1 µm; at 80 µm almost nothing.
The own-best NCC is a maximum over shifts, so part of that gap is noise: do not read "gap closed" as accuracy.

**But a transform field cannot follow it.** A nucleus-driven field (σ 8 to 35 µm, 10 µm nodes) fitted only on nuclei in the training squares of an 80 µm checkerboard and scored on 4071 held-out 60 µm
windows (raw images, phase correlation): median 0.153 → 0.153 (σ 8 and 12 µm), 0.150 (σ 20 and 35 µm); p90 0.680 → 0.680, 0.683, 0.692, 0.692: nothing, because the test windows are at least 20 µm from the data.
(The same reason as the [finer local correction](finer-local-correction.md).) The only way to use it is at the cell: `cell_shifts`.

**Smoothed cell shifts** (σ 10 µm, 99.6% of the nuclei): median 0.25 µm, p90 0.87, 8.4% over 1 µm, 3.6% over 2 µm. In the picture `nm_overlay.png` (the three 90 µm windows with the most nuclei more than
2 µm off) the Xenium outlines as registered sit visibly beside the hematoxylin nuclei (about 3 µm), and sit on them when moved by the shift of their neighbours, without their own measurement.

## How to use it, and how far to trust it

* Use it when you need the **cell-level** H&E (features of the H&E nucleus of each Xenium cell, outlines on the H&E): for most cells the correction is 0.1 to 0.3 µm and does not matter, for the 4 to 8% in
  the displaced clusters it is 1 to 3 µm, which is a large part of a nucleus radius (4 µm).
* The improvement is measured by held-out neighbours only; the own shift of a nucleus cannot be verified by anything independent of the image pair. A cell with few neighbours gets little correction
  (`min_weight`), and a shift of more than 6 µm is ignored (`clip_um`).
* One slide, one registration; the effect on other slides is unknown. The result tables, the shifts and the pictures of the F run are in `HE_slideF_nuclei/`.
