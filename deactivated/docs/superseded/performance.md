> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use the QC in each export's REPORT.html instead. Kept for reference.

# Performance: time, size and accuracy on real slides

Measured on six Xenium + H&E slides (SNP melanoma runs 3 to 5, 112 tissue samples, 20 to 24 samples per slide in most cases) with
`slidereg register-samples`, `qc`, `export-samples` and the QC pictures. Machine: one 12-CPU allocation. **Several jobs shared
it** (the next registration ran while the previous slide was being exported), so single-job times are shorter than these.
Use the numbers for planning and for spotting a step that is unusually slow, not as benchmarks.

The workflow that produced them is in the [batch tutorial](tutorial-batch.md); the scripts are in `examples/batch_he/`.

## The inputs

| slide | Xenium image (Y × X px at 0.2125 µm) | H&E (rows × cols, 0.25 µm) | H&E format | samples |
|---|---|---|---|---|
| A | 112 212 × 54 331 | 107 399 × 57 353 | one 18.6 GB TIFF, no lower levels (a pyramid cache is built once) | 20 |
| B | similar | 107 399 × 57 353 | same | 14 |
| C, D, E, F | about 112 000 × 54 000 | about 70 000 × 108 000 | pyramidal TIFF (9 levels), 1.2 to 1.5 GB | 20, 13, 24, 21 |

The H&E of runs 4 and 5 is rotated by 270° relative to the Xenium image (orientation `(False, 3)`); the 3 series is not rotated.
The pre-alignment found the right placement every time: peak ratio 1.9 to 3.9 (a ratio below about 1.3 is ambiguous).

## Time per step (minutes, wall clock)

| slide | H&E cache | whole-slide affine | per-sample registration (4 at a time) | local refinement | **registration total** | QC numbers | **export** (3 at a time) | QC pictures |
|---|---|---|---|---|---|---|---|---|
| A | earlier | ~1 | ~4 | ~6 | ~11 (idle node) | earlier | 24.5 | 1.5 |
| B | 1.5 | 2.2 | 4.4 | 8.7 | 15.3 | 3.4 | 43.2 | 1.1 |
| C | 0 | 1.1 | 5.2 | 13.2 | 19.6 | 3.5 | 27.5 | 1.1 |
| D | 0 | 1.6 | 4.2 | 13.3 | 19.1 | 6.1 | 19.6 | 1.0 |
| E | 0 | 1.9 | 8.5 | **53.7** | **64.2** | 6.3 | 24.0 | 4.9 |
| F | 0 | 1.5 | 4.9 | 6.0 | 12.4 | 1.2 | 11.8 | 0.9 |

What the steps are: *H&E cache*: one pass over a single-level H&E to build a mean-pooled pyramid (only for A and B; skipped
for a pyramidal TIFF). *Whole-slide affine*: silhouette pre-alignment, 8-orientation search, similarity then affine at 1.7 µm
per pixel. *Per-sample*: each sample is cropped, registered with affine then B-spline at 0.85 µm per pixel, composed and
stitched ([how](per-sample.md)). *Local refinement*: a translation measured on 300 windows, then the correction measured on
nuclei in about 12 000 windows of 60 µm, twice. *QC numbers*: `slidereg qc` on 1500 random windows and 3000 nuclei.
*Export*: [`export-samples`](sample-archives.md). *QC pictures*: `figure` and `qc-images`.

Where the time goes, and what to expect:

* **A normal slide registers in about 12 to 20 minutes**, of which the local refinement is the biggest part, and exports in
  12 to 45 minutes. Plan about **1 hour per slide** end to end, of which the export dominates when there are many large samples.
* **Slide E took 64 minutes** because its DAPI had to come from the z maximum projection of `morphology.ome.tif`
  (the `morphology_focus` DAPI file was empty): every window of the local refinement reads 16 z-planes instead of one. The
  per-sample step (8.5 min) was also slower for the same reason. If a slide is much slower than the others, check the log for
  "using the z maximum projection".
* **The export scales with the area of the exported crop**, not with the number of cells: over the 112 samples the time per
  sample correlates with the H&E crop area (r = 0.85) more than with the cell count (r = 0.76). A median sample took 134 s
  (0.76 s per megapixel of H&E crop). The slowest, 1566 s, was a 991-megapixel crop (`Case_108` of B, written next to a
  registration); the largest crop, 1175 megapixels, took 713 s.
* **The fallback to the whole-slide transform is cheap** (a sample that fails the contrast check is simply not stitched in).
  It happened for 1 of 20 samples in C and 3 of 24 in E, and none elsewhere.

## Size of the outputs

An archive holds the H&E crop (RGB uint8) and the Xenium morphology moved onto the same grid (4 channels, uint16), both at
the H&E pixel size and with 3 pyramid levels, plus cell shapes and the expression table.

| slide | samples | cells | archives (GB) |
|---|---|---|---|
| A | 20 | 532 584 | 18.2 |
| B | 14 | 678 487 | 20.5 |
| C | 20 | 875 429 | 23.7 |
| D | 13 | 963 657 | 22.6 |
| E | 24 | 533 007 | 22.7 |
| F | 21 | 480 024 | 17.4 |

The size is almost proportional to the crop area: **about 4.2 MB per megapixel** of H&E crop (r = 0.98 across the 112 archives);
the median archive is 0.9 GB (0.2 to 7.4 GB). A slide of six or so samples of 5 to 10 mm² takes about 20 GB. If that is too
much, `--morphology-px-um 0.85` stores the moved Xenium image at a coarser grid (the H&E is always stored at full resolution).

## Accuracy

Residual shift between the Xenium DAPI and the H&E hematoxylin in 1500 random 60 µm windows, **restricted to windows that
have signal** (the H&E and the DAPI agree at the best shift, ncc ≥ 0.3; the others are acellular stroma, section edges or tears,
where the measurement is noise of 20 to 40 µm):

| slide | windows without signal | median shift | p90 | over 1 µm | over 2 µm | nuclear contrast (independent check) |
|---|---|---|---|---|---|---|
| A | 1.4% | 0.095 µm | 0.22 | 0.8% | 0.3% | 1.37 (measured earlier) |
| B | 1.5% | 0.088 | 0.20 | 0.9% | 0.5% | 1.29 |
| C | 6.3% | 0.088 | 0.21 | 0.6% | 0.1% | 0.98 |
| D | 0.9% | 0.088 | 0.20 | 0.6% | 0.1% | 1.10 |
| E | 2.8% | 0.128 | 0.40 | 3.5% | 1.3% | 1.22 |
| F | 4.0% | 0.136 | 0.43 | 4.2% | 1.6% | 1.18 |

A nucleus is about 8 µm across, so a median of 0.1 µm and p90 of 0.2 to 0.4 µm is far below what matters for cell-level work. The
random windows are optimistic (the local step is fitted on similar windows); for the conservative, spatially held-out figures on
slide A see [H&E to Xenium](he-xenium.md#how-good-is-it) (median 0.14 µm, 5% of windows over 2 µm).
Slides E and F are a little less precise than 3 and 4 (p90 0.4 µm against 0.2 µm). The nuclear contrast is lower for slides 4
(0.98 to 1.10); it depends on the stain and the tissue (more acellular stroma lowers it) as well as on the registration, so compare
it between samples of one slide rather than between slides.

Flagged samples and what they turned out to be (pictures: `results/qc/problem_<case>.png`):

* C `Case_561_1`, `Case_561_2`: acellular collagen. 92 of the 101 windows more than 1 µm off had ncc < 0.3. Windows with nuclei
  and the cell outlines on the H&E are well aligned. **A QC artefact**, not a misregistration.
* C `Case_79_2` and E `Case_184`, `186`, `190`: fell back to the whole-slide transform; windows and outlines look aligned.
* F `Case_74`: a real local defect at a section edge (the tissue edge in the H&E is 15 to 25 µm from the DAPI; a lifted or
  folded edge). Cells at such edges are less reliable.

How to read these plots yourself: [Quality control](../qc.md#windows-without-signal) and the [tutorial](tutorial-batch.md#step-3-look-at-the-qc-pictures).

## Cell assignment

The hand-drawn polygons are loose. A cell goes to the first polygon containing its centroid; on slide A, 99.9% of the cells were
assigned (532 584 of 533 203), and the exported cell counts equal the assignment table exactly. Overlapping polygons are flagged in
`obs['n_polygons']`.

## Sample finding (experimental)

`find-tissue` was tested on seven of these slides against the hand-drawn polygons: the count of samples was right on 4 of 7
(20 of 20, 8 of 8, 13 of 13, 33 of 33), and one to three short on the others; see [Finding the tissue samples](find-tissue.md).
It took about a minute per slide. Prefer hand-drawn polygons.
