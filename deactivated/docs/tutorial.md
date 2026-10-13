# Tutorial: from raw slides to the final registered export

One workflow for H&E and CODEX. A target image is registered to a Xenium run in four steps, and the result is written as
one SpatialData archive per slide (and per sample) with an HTML report:

```
affine (with orientation search)  ->  B-spline  ->  fine B-spline  ->  cell refinement
\________________________ register-nuclei ________________________/     \ export-final /
```

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving TARGET --out reg [--moving-px-um 0.25] [--geojson samples.geojson]
slidereg export-final --xenium XENIUM_DIR --target TARGET --stage2 reg/stage2 --out final --slide slide1 \
    [--target-px-um 0.25] [--samples-geojson samples.geojson]
```

`TARGET` is the H&E scan (colour; give its pixel size, often 0.25 um/px) or the CODEX `.qptiff`; the modality is taken from
the image. Ready-to-edit scripts: [`examples/he_xenium.sh`](../examples/he_xenium.sh),
[`examples/codex_xenium.sh`](../examples/codex_xenium.sh). Installation: [installation.md](installation.md)
(`pip install -e ".[final]"`).

---

## 1. Registration: `register-nuclei`

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 \
    --geojson SampleCoordinates.geojson --out out/registration --workers 12        # H&E
slidereg register-nuclei --fixed XENIUM_DIR --moving codex.qptiff --out out/registration --workers 12   # CODEX
```

What it does ([registration.md](registration.md)):

1. **Affine**: the 8 flips / rotations are tried and the best kept (H&E: on the tissue silhouettes; CODEX: on the DAPI),
   then an affine (H&E: similarity first, so a slightly wrong pixel size is absorbed) and a full-resolution sub-pixel shift.
   With `--geojson` every H&E sample polygon gets its own affine and the results are stitched.
2. **B-spline**: a smooth B-spline fitted to nuclei (H&E: offsets of 40 um patches around anchor nuclei, spacing chosen by
   cross-validation; CODEX: per-nucleus vectors, 100 um spacing).
3. **Fine B-spline**: every nucleus is matched again and a 20 um (H&E) or 30 um (CODEX) B-spline is fitted to the vectors.
   It repairs local deformations (folds, edges) that the first B-spline is too smooth for, and leaves good regions alone.
4. **QC** on nuclei the fits never saw.

`out/registration/stage2` is the transform used by the export.

![fine B-spline](figures/he_stage2_rois.jpg)

*The fine B-spline on H&E, 60 um windows. Columns: Xenium DAPI with nucleus outlines; the vector of every nucleus after
the first B-spline (x4); H&E with the outlines after the first B-spline; after the fine B-spline. Rows 1-2: tiles that were
several um off (held-out shift 8.9 -> 1.4 um and 7.2 -> 0.7 um); row 3: a good tile, unchanged (0.19 -> 0.21 um). Made with
`slidereg stage2-figure`.*

On six H&E slides (held-out nuclei, frozen parameters) the fine B-spline brought the median to 0.27-0.38 um, rescued the
bad tiles (median 1.6-1.9 -> 0.5-1.1 um), raised the outline contrast and never folded the tissue (Jacobian min >= 0.69).
On the CODEX test slide (held-out nuclei) the median went 0.42 um after the affine -> 0.21 um after the B-spline -> 0.16
um after the fine B-spline (p90 0.90 -> 0.64 -> 0.57 um).

---

## 2. Cell refinement and export: `export-final`

```bash
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 out/registration/stage2 \
    --samples-geojson SampleCoordinates.geojson --out out/final_export --slide slide1 --workers 12      # H&E
slidereg export-final --xenium XENIUM_DIR --target codex.qptiff --stage2 out/registration/stage2 \
    --samples-geojson sample_annotation.geojson --out out/final_export --slide slide1 --workers 12      # CODEX
```

What it does ([final-export.md](final-export.md)):

1. **Masks after registration**: the Xenium cell and nucleus label masks are resampled onto the target pixel grid through
   the transform. Label values are Xenium's own `label_id` (row + 1 of `cells.parquet`); nothing is renumbered.
2. **Per-cell proposals** ([cell-anchor.md](cell-anchor.md)): each nucleus is matched once more; a translation of that
   cell is accepted only by frozen gates (match quality, no competing peak, NCC and outline-contrast gain, 0.4-4 um,
   agreement with the neighbours).
3. **Null control**: the accepted shifts must pass the contrast gate at least twice as often as the same shifts rotated by
   a random angle. Otherwise no cell is moved, and the report says so.
4. **Topology-constrained relaxation**: shifted cells are re-sampled from the original Xenium mask at their new position.
   Where two cells now claim a pixel, a cell's own nucleus wins, then the cell the pixel lies deeper inside. Small gaps
   within 1 um go to the neighbouring cell; larger gaps stay background. A shift that breaks a cell (empty, nucleus lost,
   split) is undone. Single-claim pixels never change.
5. **Outputs**: label masks before and after cell refinement, polygons traced from the masks, every transcript (Xenium's
   cell assignment, moved with its cell), the cell table with QC flags, the unchanged target image and the Xenium DAPI on
   its grid; for CODEX also **every channel aggregated per cell** over the nucleus, the whole cell and the cytoplasm
   (pixel count, mean, sum, median). The whole slide goes in one `.zarr.tar.gz` and every sample polygon gets its own (a
   slide with one polygon is not split). Everything is built in `$TMPDIR` and only the archives are copied back.
6. **QC**: window QC of the registration (random 60 um windows, overall and per sample), one nucleus overlay per sample,
   cell outlines on the target in the worst and best samples, the cell-refinement ROIs below, and a self-contained
   `REPORT.html` with all of it.

![H&E cell refinement](figures/he_cell_refinement_rois.jpg)

*Cell refinement on H&E, 40 um ROIs. Columns: outlines after registration (cells yellow, nuclei cyan); final outlines with
the applied shift (red arrows, true scale); what changed (blue moved, red overlap resolved, green gap filled, yellow
vacated); Xenium DAPI (green) on the H&E hematoxylin (magenta); the shifted cells with their outline contrast before ->
after. Rows: the window with most shifted cells, the window with most overlap resolved, a random unchanged control.*

![H&E overview](figures/he_overview.jpg)

*Where the ROIs are, the applied shifts (median 0.82 um) and the area change of shifted or relaxed cells (median -0.6%).*

![CODEX cell refinement](figures/codex_cell_refinement_rois.jpg)

*The same on CODEX (the background is CODEX DAPI).*

![CODEX overview](figures/codex_overview.jpg)

Typical numbers on six H&E slides: null-control ratio 2.05-2.36, 3.8-7.4% of cells shifted (median shift 0.73-0.90 um),
median outline contrast of the shifted cells 1.22-1.63 -> 1.72-2.29, 1-3% of the accepted shifts reverted by the topology
checks, no cell or nucleus lost. On the CODEX slide: null-control ratio 2.68, 4.6% of cells shifted (median 1.03 um),
outline contrast of the shifted cells 1.48 -> 2.10, DAPI nuclear enrichment over all cells 1.205 -> 1.222.

---

## 3. Using the result

```python
import spatialdata as sd
from slidereg import open_zarr_targz

with open_zarr_targz("out/final_export/slide1.zarr.tar.gz") as arc:    # extracted once into $TMPDIR, reused
    sdata = sd.read_zarr(arc.path)
    cells = sdata.tables["table"].obs                    # one row per Xenium cell (cell_id, label_id, QC columns)
    good = cells[(cells.qc_contrast_status == "pass") & ~cells.flag_unresolved_topology]
    final_cells = sdata.labels["cell_final"]             # uint32, value = label_id
    tx = sdata.points["transcripts"]                     # x / y = final target pixels; Xenium's cell assignment
```

Columns worth knowing: `cell_shifted`, `anchor_shift_um`, `boundary_relaxed`, `cell_area_change`, `contrast_final`,
`qc_contrast_status` (fail = the lowest 5% of the slide's nucleus-outline contrast), `sample_id`, `n_tx_outside_final_mask`.
The masks are authoritative; the polygons are traced from them.

## 4. What to check in REPORT.html

* **Decision**: the null-control ratio (>= 2 to apply shifts).
* **Cell-level refinement**: shifted / reverted cells (reverts should be a few %), cells retained (no loss), unresolved
  topology (should be 0).
* **Cell quality**: the contrast threshold and the fraction failing per sample; a sample with a much higher fail rate
  deserves a look in the overlays.
* **Transcripts**: transcripts keep Xenium's cell assignment; for shifted cells a few % fall outside their final mask (the
  contact pixels they lost to a neighbour). This is recorded per cell.
* **Window QC**: median and p90 of the windows with signal, and the per-sample table; open the overlay of any sample
  near the top of that table.
* **Figures**: the control ROI must not change; in shifted ROIs the outlines should sit on the nuclei; in the per-sample
  overlays nuclei should be white (green and magenta on top of each other).
