> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use the default registration (no cell-structure images) instead. Kept for reference.

# Cell-structure images (`--cell-mask`)

> **Experimental.** Tried on one slide (F). The effect on the alignment is **statistically detectable but tiny** (see
> [What it did on slide F](#what-it-did-on-slide-F)), and it does not touch the remaining tail of badly aligned windows.
> It is off by default.

Registering the raw H&E to the raw DAPI lets everything between the cells (autofluorescence of collagen, debris, fibres, empty glass)
take part in the fit, although it carries no nuclear structure that the two images share. With `--cell-mask`, the Xenium cell polygons
decide what the registration sees:

```
Xenium DAPI ──► keep the signal only around the cell polygons ──►  DAPI-cell image  ─┐
                                                                                    ├─► registration
H&E ──► hematoxylin (nuclear) channel ──► the same cell regions ──► H&E-nuclear image ─┘
```

```bash
slidereg register-samples --fixed $X --moving $H --moving-px-um 0.25 --geojson $G --preset he_dapi --cell-mask \
                          --out OUT/registration --cache-dir cache
```

## How it works

1. The polygons of `cell_boundaries.parquet` (or `nucleus_boundaries.parquet` with `--cell-mask-boundaries nucleus`) are rasterised once for the
   whole slide at 0.85 µm per pixel into a binary **cell mask** (about 50 s for 480 000 cells; the raster, 240 MB, is saved in
   `OUT/registration/masks/cell_mask_cell.npy`). Each polygon is **dilated by 2 µm** (`--cell-mask-dilate-um`) so the morphology around the
   segmentation boundary is kept.
2. In each per-sample registration (affine and B-spline at 0.85 µm per pixel) the mask is resampled onto the crop with a 1 µm soft edge
   (`--cell-mask-soft-um`) and multiplies **both** images: the DAPI (the DAPI-cell image) and the hematoxylin channel of the H&E, already pulled onto the
   Xenium grid by the whole-slide transform (the H&E-nuclear image). `--cell-mask-dapi-only` leaves the H&E unmasked.
3. It combines with the polygon blanking of `register-samples` and, if given, with the [quality mask](masking.md).

Not changed: the whole-slide pre-alignment and affine, the local refinement and the QC, which all use the raw images. The QC therefore
stays independent of the choice. `transform.json → samples → cell_mask` records the settings and the share of the slide covered; each
sample's `cell_mask_coverage` is the share of its polygon area that the mask keeps.

The picture `results/qc/cellmask_inputs.png` of the F run shows what the registration sees in four windows (raw DAPI, DAPI × mask, raw
hematoxylin, hematoxylin × mask, and the overlays): in nuclei-rich windows nothing is lost, and a window of collagen disappears entirely.

## What it did on slide F

Slide F was registered five times, same polygons, same 1500 QC windows (measured on the raw images). Windows inside the usable region
of the quality mask (1416 of 1500). "Better" and "worse" count the windows whose shift changed by more than 0.05 µm against the baseline:

| run | median | p90 | over 1 µm | over 2 µm | better / worse | sign-test p |
|---|---|---|---|---|---|---|
| baseline (raw images) | 0.136 µm | 0.436 | 4.66% | 2.33% | | |
| quality mask only | 0.134 | 0.399 | 4.52% | 2.12% | 334 / 333 | 1.0 |
| **cell mask** (cell polygons, +2 µm, DAPI and H&E) | **0.128** | **0.390** | 4.52% | 2.19% | **404 / 269** | 2e-7 |
| cell mask, nucleus polygons (+1.5 µm) | 0.134 | 0.436 | 4.94% | 2.33% | 380 / 376 | 0.9 |
| cell mask + quality mask | 0.134 | 0.425 | 4.45% | 2.26% | 373 / 343 | 0.3 |

* **The cell-polygon version is the only one that moves the numbers**: more windows got better than worse (404 against 269), the p90 fell
  by 0.046 µm (95% interval −0.098 to +0.002 µm, so it may be nothing), and the median window by 0.009 µm. The independent nuclear
  contrast did not change (1.179 raw, 1.182 with the cell mask). A sub-0.1 µm change is far below what matters for cell-level work (a nucleus is about 8 µm).
* **The tail is untouched.** Of the 33 windows that were more than 2 µm off in the baseline, 31 still are (median shift 4.0 µm). They are in sharp
  nuclei-rich tissue (epidermis), where the DAPI and the H&E nuclei are displaced by 2 to 8 µm: a local deformation between the two scans
  that the 80 µm local correction cannot follow, whatever the images are made of.
* Nucleus polygons (tighter mask) and the combination with the quality mask did not help.
* The registration took about 8 minutes (and the mask 50 s); the baseline was run while the node was busy, so no speed comparison is claimed.

**Use.** Leave it off unless you want to try it on a slide with a lot of cell-free texture; the evidence for a benefit is one slide and
a 0.05 µm effect. The pictures (`mask_compare_*.png`, `qc_error_map.png`, `cellmask_inputs.png`) are in `results/qc/` of
`HE_slideF_cellmask`, made with `examples/batch_he/qc_mask_compare.py <baseline> <run> <xenium> <he> <geojson> <out> <quality_mask.npz>`.
