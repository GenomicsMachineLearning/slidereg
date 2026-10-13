# Final export (`slidereg export-final`)

The last step of the workflow ([workflow.md](workflow.md)): the complete registered state of a slide as SpatialData
archives, built on the stored registration (`register-nuclei`: affine, B-spline, fine B-spline; nothing is
re-registered) plus the cell refinement: per-cell translations with a topology-constrained mask relaxation. In the
outputs, `stage2` means "as registered" and `final` means "after cell refinement".

```bash
# H&E
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 out/registration/stage2 \
    --samples-geojson samples.geojson --out out/final_export --slide slide1 --workers 12
# CODEX
slidereg export-final --xenium XENIUM_DIR --target codex.qptiff --stage2 out/registration/stage2 \
    --samples-geojson samples.geojson --out out/final_export --slide slide1 --workers 12
```

The cell-anchor proposals are made into `OUT/cell_anchor` unless `--anchor` points to an existing run on the same
transform. Every step writes its result under `OUT/work` and is skipped when that exists, so a stopped run resumes; once
the archives are written `OUT/work` can be deleted (a re-run rebuilds it).

## What happens

1. **Canonical masks**: the Xenium cell and nucleus label masks (native `cells.zarr.zip`, else polygons rasterised
   once), labelled with `label_id` = row + 1 of `cells.parquet` (Xenium's own mask numbering).
2. **Stage 2**: target pixel q takes the canonical label at T^-1(q) (nearest neighbour), and the Xenium DAPI
   (`morphology_focus` level 0, z-MIP fallback) is resampled bilinearly at the same positions.
3. **Proposals and decision**: per-cell translations t from `cellanchor` (frozen `CELL_ANCHOR` gates). They are used
   only if (a) t recomputed from the stored matcher shift with this stage-2 transform equals the stored t (the proposals
   belong to this transform) and (b) the null control passes: the contrast-gate pass rate of the real proposals is at
   least `null_ratio_min` (2) times that of the same proposals rotated by a random angle. Otherwise final = stage 2.
4. **Relaxation** (`relax_window`), in independent windows (a shifted cell plus every cell within its stage-2 and
   translated box + `r_allow`; overlapping boxes join):
   * a shifted cell claims the pixels q whose canonical label at T^-1(q - t) is its own: one resampling from the original
     mask (t = 0 gives stage 2 exactly); unshifted cells claim their stage-2 pixels;
   * one claimant: unchanged. Several: a claimant's own nucleus pixel is protected; else the claimant deepest inside its
     own translated mask (Euclidean distance to its edge) wins; ties go to the nearest nucleus centroid. So only the
     contact zone moves, not the whole cell;
   * gaps (stage-2 cell pixels no one claims after the shifts) within `min(r_gap_um, r_allow_um)` (1 um) of a final cell
     go to the nearest one (ties: nucleus distance); farther ones stay background; stage-2 background is never filled;
   * a cell that becomes empty, loses its nucleus or splits into more pieces than at stage 2 is repaired by reverting
     the shifted cell(s) responsible to stage 2; repeated up to `max_iter`; anything still broken is flagged, never dropped.
5. **Final masks** = stage 2 + the recorded pixel changes (`qc/changed_pixels.parquet`: row, col, stage-2 and final cell
   and nucleus label, kind 1 moved, 2 overlap resolved, 3 gap filled, 4 vacated).
6. **Polygons** traced from the four masks (`rasterio.features.shapes`, exact pixel edges, 4-connectivity); one feature
   per cell with `label_id`, `cell_id`, `state`, `n_parts` (MultiPolygon when > 1). The masks are authoritative.
7. **Transcripts**: all of them; stage 2 = T(x, y); final = stage 2 + the cell's t when its shift was applied. The cell
   assignment always follows Xenium (never re-derived from the moved masks); `in_stage2_mask` / `in_final_mask` tell whether a transcript lies in its own cell's mask).
8. **CODEX protein** (CODEX targets): every channel, per compartment (nucleus, cell, cytoplasm = cell minus own
   nucleus) on the final masks: pixel count, mean, sum, median. The same on stage 2 as QC.
9. **Cell quality**: the nucleus-outline contrast at the cell's final position (`contrast_final`; stage-2 value
   `contrast_stage2`) and its percentile among all measured cells; `qc_contrast_status` = `fail` for the lowest
   `contrast_fail_quantile` (5%) of all cells, `not_measured` without a nucleus / at the image edge, else `pass`
   (`flag_low_contrast`). A median / MAD fence or a two-component mixture flags nothing on the test slides (one skewed
   mode, no separate low population); the 5% cut lands at contrast ~ 0 (outline no darker inside than around).
10. **Samples** (`--samples-geojson`, polygons in Xenium pixels by default): `sample_id` / `n_polygons` per cell (first
   polygon containing the centroid) and, when there are two or more polygons, one `samples/<slide>__<sample>.zarr.tar.gz`
   per polygon (a slide with one sample is not split: the slide archive is the sample):
   all elements cropped to the polygon's box + `margin_um` (100 um), tables and cell polygons reduced to the sample's
   cells, plus `shapes/sample_polygon`; index `samples/<slide>__samples.csv`.
11. **Archives**: the whole-slide zarr is written in `$TMPDIR`, checksummed, the sample archives are cut from it, then it
    is packed (pigz) and only `<slide>.zarr.tar.gz` is copied to OUT; sample archives are built the same way
    (`--no-archive` writes `OUT/<slide>.zarr` instead). Open with `slidereg unpack` / `slidereg.open_zarr_targz`.
12. **Window QC and sample ROIs** (`window_qc`, part of every run): 800 random 60 um tissue windows at full resolution
    measure the shift still needed between the Xenium DAPI and the target's nuclear channel under the tissue transform,
    overall, with signal only (NCC >= 0.3) and per sample (`qc/window_qc.csv`, `qc/window_qc_by_sample.csv`); one
    nucleus overlay per sample (`figures/qc_nuclei_by_sample.png`) and Xenium cell outlines on the target in the worst
    and best samples (`figures/qc_cell_outlines.png`). Without sample polygons the whole slide is one sample. Examples and how to read them: [qc.md](qc.md).
13. **Tables, QC, figures, REPORT.html** (self-contained, figures embedded).

## Output

| path | content |
|---|---|
| `<slide>.zarr.tar.gz` `images/target` | the target image, level 0 pixel-identical to the file (sha256 in `qc/refinement_qc.json`), plus pyramid |
| `images/xenium_dapi_stage2` | Xenium DAPI through the stage-2 transform (uint16) |
| `labels/{cell,nucleus}_{stage2,final}` | uint32, value = `label_id` |
| `shapes/{cell,nucleus}_{stage2,final}_polygons` | mask-derived outlines |
| `points/transcripts` | all transcripts, x / y = final target px; original, stage-2 and final coordinates as columns |
| `tables/table` | Xenium counts (`layers['counts']`) + the cell table as `obs`, annotating `cell_final` by `label_id` |
| `tables/codex_protein` | CODEX: X = whole-cell mean, layers `<compartment>_<mean,sum,median>` |
| `tables/cells.parquet` | the canonical cell table (one row per Xenium cell) |
| `tables/shifted_cells.parquet` | only cells with an applied non-zero shift |
| `qc/` | `refinement_qc.json`, `window_qc.csv`, `window_qc_by_sample.csv`, `changed_pixels.parquet`, area-change lists, transcript QC, stage-2 protein |
| `figures/` | `roi_panels.png` (8 per-cell refinement ROIs, list in `rois.json`, redrawn from it), `overview.png`, `qc_nuclei_by_sample.png`, `qc_cell_outlines.png` |

Coordinate systems: `global` = target pixels (edge based), `um` = target um.

Key cell-table columns: `cell_anchor_proposed`, `cell_anchor_accepted`, `anchor_reason`, `anchor_dx_um`,
`anchor_dy_um`, `anchor_shift_um`, `anchor_confidence`, `shift_applied` (accepted and not reverted), `cell_shifted`
(its pixels changed), `boundary_relaxed`, `revert_reason`, `unresolved_reason`, `cell_{stage2,final}_{n_px,area_um2,x_px,
y_px,x_um,y_um}`, the same for the nucleus, `n_px_{lost_overlap,won_overlap,gap_gained}` (+ `area_um2_*`, `frac_*`),
`frac_source_px_kept`, `cell_area_change`, `contrast_stage2`, `contrast_final`, `contrast_percentile`,
`qc_contrast_status`, `sample_id`, `n_polygons`, `nucleus_area_change`, `n_tx_outside_{stage2,final}_mask`, `flag_*`,
`qc_flags`.

Parameters (`FINAL`): `r_gap_um` 1.0, `r_allow_um` 1.0, `max_iter` 10, `null_ratio_min` 2.0, `area_flag` 0.2,
`top_frac` 0.005, `contrast_fail_quantile` 0.05, `qc_windows` 800, `qc_win_um` 60, `qc_roi_um` 120, `in_px_um` 0.2125, `margin_um` 100, `roi_um` 40, `seed` 0.

Gap rules: a gap pixel is never refilled by the cell that vacated it, and gained gap pixels must be 4-connected to the
cell's body (islands stay background).

## Reading an archive

```bash
slidereg unpack slide1.zarr.tar.gz            # extracts once into $TMPDIR and prints the path
slidereg unpack slide1.zarr.tar.gz --clear    # removes all extracted copies
```

```python
import spatialdata as sd
import slidereg

with slidereg.open_zarr_targz("slide1.zarr.tar.gz", clean=True) as archive:   # extracted copy removed on exit
    sdata = sd.read_zarr(str(archive.path))
    cells = sdata.tables["table"]                                              # counts in layers["counts"], cell table in obs
```

`open_zarr_targz` reuses an extracted copy as long as the archive is unchanged. Sample archives (`samples/<slide>__<sample>.zarr.tar.gz`)
open the same way.
