> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use the default registration (no quality mask) instead. Kept for reference.

# Registering only where both images are usable (`--mask`)

> **Experimental.** Tested on one slide (F, the least precise of the six). It builds and applies correctly, but on that slide it
> **did not improve the alignment** (see [What it did on slide F](#what-it-did-on-slide-F)). It is off by default. Its useful
> by-product is a map of where the registration can be trusted.

Registering on regions where one image is empty glass or out of focus pulls the fit towards noise, and measuring the quality of
the result in such regions gives meaningless numbers. `slidereg register-samples --mask` therefore finds, **before registering**, the part of the
slide where **both** the Xenium DAPI and the H&E are on tissue and in focus, and uses only that part.

```bash
slidereg register-samples --fixed $X --moving $H --moving-px-um 0.25 --geojson $G --preset he_dapi \
                          --mask --out OUT/registration --cache-dir cache
slidereg qc --fixed $X --moving $H --moving-px-um 0.25 --transform OUT/registration --n 1500 --cases $G --nuclear-contrast 3000 \
            --out OUT/results/fine_qc.csv        # picks up OUT/registration/masks/quality_mask.npz by itself
```

## How the mask is made

For each image separately (the DAPI at about 0.85 µm per pixel, the H&E at about 1 µm per pixel):

1. **Tissue.** DAPI: above the background valley of its intensity histogram (the same rule as [`find-tissue`](find-tissue.md)).
   H&E: darker than the glass (Otsu on the luminance of 50 µm tiles; the black padding of the scanner is ignored).
2. **Sharpness per 50 µm tile.** The **Tenengrad** score: the mean Sobel gradient magnitude of the (slightly smoothed) image divided by its
   local standard deviation, so a dim but sharp region scores like a bright one. For the DAPI the square root of the intensity is used.
3. **Adaptive cut.** A tile is blurry when its score is below `--blur-frac` (default **0.7**) times the median score of the tissue tiles of
   that slide. Small specks are removed and small holes filled.

The two maps are then put on the Xenium grid (the H&E one through the whole-slide transform, 12.5 µm grid) and intersected. The result is
saved as `OUT/registration/masks/quality_mask.npz` and drawn in `quality_mask.png` (DAPI, H&E, the intersection with the percentage of each sample's
tissue that is kept, and the weight applied). Its numbers are in `transform.json → samples → quality_mask`.

How it is used:

| stage | effect |
|---|---|
| per-sample registration | both crops are multiplied by the mask with a 25 µm soft edge, so everything outside it is blank for the fit (in addition to the outside-the-polygon blanking). A sample with **less than 20%** of its tissue inside keeps the whole-slide transform (`--min-good-frac`) |
| acceptance check (nucleus contrast) | uses only nuclei inside the mask |
| global translation and local refinement | windows that are less than 50% inside the mask are not measured |
| whole-slide pre-alignment and affine | unchanged (they use silhouettes) |
| `slidereg qc` | adds the column `good_frac` to `fine_qc.csv` and reports the numbers **inside the mask**, **inside and with signal**, and **outside**. The windows are the same as without a mask, so two runs can be compared window by window |

Options of `register-samples`: `--mask`, `--mask-path` (reuse a saved mask), `--blur-frac`, `--he-detector tenengrad|laplacian|histoblur`,
`--histoblur-model`, `--min-good-frac`. Python: `register_samples(..., quality_mask=True, mask_kwargs={...})`, or build one with
`slidereg.masking.build_quality_mask(...)`.

## Choosing the H&E detector

Three H&E blur detectors were compared on the 1500 QC windows of slide F (a window is "bad" when the H&E and the DAPI do not agree
there, ncc < 0.3; "off" is a window with signal more than 1 µm off):

| detector | AUC for "bad" windows | AUC for "off" windows | share of the tissue removed | removes of the aligned windows |
|---|---|---|---|---|
| **tenengrad** (default) | **0.88** | **0.80** | 9% | 1.7% |
| laplacian (variance of the Laplacian: the family HistoQC's blur module uses) | 0.85 | 0.70 | 31% | 7.8% |
| histoblur (CNN, pretrained `HE_10X.pth`, 256 px tiles at 1 µm) | 0.54 | 0.51 | 1% | 0.2% |

(AUC 0.5 = no information, 1 = perfect.) The Laplacian is too texture-dependent and removes a third of the tissue. HistoBlur finds the slide almost entirely sharp
(it calls 1% of the tissue blurry and 7% of the "bad" windows), so the "bad" windows of this slide are mostly not blur in its sense
but acellular stroma and section edges, which a blur classifier is not meant to detect. Tenengrad is the default, the other two are
options. HistoBlur is used through its pretrained weights and torchvision's DenseNet (`torch` and `torchvision` needed, checkpoint from
https://github.com/choosehappy/HistoBlur); the package itself pins old versions of torch, scikit-image and others, so it is not installed. HistoQC is a pipeline
rather than a library; its blur step is the Laplacian family implemented here.

The same windows tell what cut-off to use. For `--blur-frac` of 0.35, 0.5, 0.7, 0.9 the share of all windows removed is 1, 2.5, 5.5 and 14%,
the share of the "bad" windows removed 17, 38, 58 and 77%, and the share of the well aligned windows removed 0.1, 0.4, 2.2 and 9%. The default 0.7 was chosen
there, **on this one slide**: check it on yours with the picture and the numbers below.

## What it did on slide F

Slide F registered twice (the same polygons, the same QC windows), without and with the mask. The mask removed 7% of the tissue that
both images show (96% of the DAPI tissue and 91% of the H&E tissue were in focus). Windows inside the mask (94% of all windows):

| windows | registration | median | p90 | over 1 µm | over 2 µm |
|---|---|---|---|---|---|
| inside the mask | without mask | 0.136 µm | 0.436 | 4.66% | 2.33% |
| inside the mask | with mask | 0.134 µm | 0.399 | 4.52% | 2.12% |
| inside the mask, with signal | without mask | 0.134 | 0.383 | 3.02% | 0.72% |
| inside the mask, with signal | with mask | 0.134 | 0.363 | 2.88% | 0.50% |
| outside the mask (84 windows) | without mask | 2.74 | 20.7 | 61.9% | 54.8% |
| outside the mask (84 windows) | with mask | 2.69 | 21.1 | 64.3% | 56.0% |

* **No real gain.** Window by window inside the mask, 23.6% got better by more than 0.05 µm and 23.5% got worse; the median change is 0.
  The independent nuclear contrast is unchanged (1.179 without, 1.176 with; inside the mask 1.194 and 1.199).
* **The mask is a good reliability flag.** The 5.6% of windows outside it contain **44%** of all windows that are more than 1 µm off (52 of 118).
  They stay badly registered because they are not fitted (and often cannot be: acellular stroma, section edges).
* **What is left inside the mask is not blur.** 43 of 1392 windows with signal are over 1 µm off (11 over 2 µm, the largest 8.2 µm, the median of those 2.3 µm), in sharp nuclei-rich tissue
  (for example epidermis), where the DAPI and the H&E nuclei are displaced by 2 to 8 µm: a local deformation between the two scans that
  the 80 µm local correction does not capture. Masking cannot fix that.
* **Cost.** Building the mask took 59 s. The registration was shorter (9.0 against 12.4 minutes), but the run without the mask shared
  the node with other jobs, so do not read that as a speed-up.
* No sample fell back to the whole-slide transform for lack of tissue (the lowest kept share was 80%).

The pictures are in `results/qc/` of the masked run (`HE_slideF_mask`): `quality_mask.png`, `mask_compare_maps.png`,
`mask_compare_cdf.png`, `mask_compare_cases.png`, `mask_compare_windows.png` (made by `examples/batch_he/qc_mask_compare.py`),
and the usual `qc_error_map.png`, `qc_figure.png`, `qc_nuclei_by_case.png`, `qc_cell_outlines_on_HE.png`.

**Use.** Keep the registration as it is, and use the mask to report where the alignment can be trusted (`slidereg qc --mask`).
Turn it on for registration only on slides where large regions of one image are really blurry or empty; it did not matter here.
