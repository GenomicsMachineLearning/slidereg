# Reading the QC pictures

Every `export-final` run writes five QC figures to `figures/` and embeds them in `REPORT.html`. This page shows each
type on one run, so you know what a good slide looks like and what to do when one looks different.

**Example run:** H&E slide `HE_Xenium3-1` (20 samples, 533,203 Xenium cells, 0.25 um/px H&E). The pictures were cut with
`docs/figures/make_qc_gallery.py`. All numbers on this page come from that run's `qc/refinement_qc.json` and
`qc/window_qc.csv`.

| picture | question it answers | file in `figures/` |
|---|---|---|
| [Overview](#1-overview-where-and-how-much-cells-moved) | where are the ROIs, how far and how much did cells move? | `overview.png` |
| [Per-cell ROI panels](#2-per-cell-refinement-roi-panels) | what did the refinement do to individual cells? | `roi_panels.png`, `rois.json` |
| [Nuclei overlay per sample](#3-nucleus-overlay-per-sample) | is every sample aligned at the nucleus level? | `qc_nuclei_by_sample.png` |
| [Cell outlines on the target](#4-xenium-cell-outlines-on-the-target) | do the final cell outlines fit the target image? | `qc_cell_outlines.png` |
| [Window shift](#5-window-shift-whole-slide-residual) | what is the residual error over the whole slide? | `qc/window_qc.csv` |

## 1. Overview: where and how much cells moved

![overview](figures/qc_overview.jpg)

Left: the target with the 8 ROI locations (numbers match the ROI panels). Middle: applied per-cell shifts. Right: cell
area change, final vs stage 2.

On this slide 24,749 cells (4.6%) were shifted, median 0.73 um, p99 3.45 um, maximum 4.0 um (the cap). 40,360 cells were
only relaxed at their boundary. The area change is centred on 0 (median -0.5%, p90 +3.7%, p99 +15%).

*Warning signs:* a shift histogram piled up at the cap, or an area-change histogram that is not centred on 0.

## 2. Per-cell refinement ROI panels

![ROI panels, first four of eight](figures/qc_roi_panels.jpg)

Eight 40 um windows (the full figure has all eight): the cells with the most shifts, the most resolved overlap, the most
gap filled, a reverted cell, and a random good tile that should not change. Columns: stage-2 outlines, final outlines
with the applied shift as arrows, the pixel bookkeeping (moved blue, overlap red, gap green, vacated yellow), and
Xenium DAPI (green) against target hematoxylin (magenta), where white means aligned. The text lists each shifted cell's
shift and outline contrast before -> after.

In the ROIs shown, the listed applied shifts range from about 0.5 to 3.6 um and the contrast of the shifted cells
rises in most rows. The last ROI of the full figure is a random good tile and shows no change.

*Warning signs:* arrows that disagree with their neighbours, shifted cells whose contrast after the shift is lower than
before, a random good tile that changed. Re-draw any ROI from `rois.json`.

## 3. Nucleus overlay per sample

![nuclei per sample](figures/qc_nuclei_by_sample.jpg)

One 120 um window per sample: Xenium DAPI in green, target hematoxylin in magenta, white where they coincide. The title
gives the residual shift in this window and the sample median.

All 20 samples have a sample median of 0.02-0.07 um. The window of `Case_93_1` reads 25.2 um: that window is green only
(nuclei in Xenium, no nuclei in the target), so there is nothing to register, not a misalignment. Judge a sample by its
median, and a single odd window by whether both images have nuclei in it.

## 4. Xenium cell outlines on the target

![cell outlines](figures/qc_cell_outlines.jpg)

The final Xenium cell outlines drawn on the target (left) and on the Xenium DAPI (right) for the same window. Outlines
should wrap the nuclei in both images. Shown: three of the six panels (the best and worst samples are chosen from the
window QC).

## 5. Window shift: whole-slide residual

![window shift](figures/qc_window_shift.png)

800 random 60 um windows are compared at full resolution, after the transform. Left: residual shift, median 0.043 um,
p90 0.114 um, 1.4% above 1 um. Right: the few windows with a large shift all have low NCC, meaning there is little
nuclear signal in one of the images. With signal only (NCC >= 0.3, 791 windows) 0.4% are above 1 um and 0.1% above
2 um. Per-sample values are in `qc/window_qc_by_sample.csv`.

## The numbers behind the pictures

All from `qc/refinement_qc.json` of the same run.

| item | value |
|---|---|
| null control | ratio 2.21 (real pass rate 0.53, null 0.24; required >= 2.0): passed, shifts applied |
| proposed / accepted / applied / reverted | 488,088 / 25,142 / 24,749 / 393 cells |
| main rejection reasons | below minimum shift 373,754; no NCC gain 51,848; no match 38,855; no contrast gain 22,180 |
| outline contrast of applied cells | median 1.63 -> 2.29 |
| pixels identical to the registered masks | 99.9% |
| flags | 499 large area change, 371 multipart, 26,348 low contrast (bottom 5% by definition), 0 empty cells |
| transcripts outside their cell mask | 1.25% (stage 2) -> 1.37% (final) |

## Checklist for a new slide

1. `REPORT.html`: null control passed? If not, the masks stay as registered; look at the ROI panels to see why.
2. Overview: shift histogram not capped, area change centred on 0.
3. Nucleus overlay: every sample median below ~0.1 um; check odd windows for missing signal before blaming the fit.
4. Cell outlines: outlines follow nuclei in both panels.
5. Window shift: with-signal fraction above 1 um in the low single digits of percent.

For the registration step's own held-out checks see [registration.md](registration.md); `slidereg qc-images` redraws
the nucleus and outline pictures for any transform.
