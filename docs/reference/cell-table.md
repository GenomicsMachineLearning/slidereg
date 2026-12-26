# Cell table

`tables/cells.parquet` has one row per cell of the Xenium run, in the order of the run. The same columns are in `obs` of
`tables/table` in the archive.

Positions are on the target image: `_px` in pixels of the target, `_um` in µm, from the top left corner. `stage2` means as registered,
`final` after single cells were moved. NaN means not measured, for example nucleus columns of a cell without a nucleus.

## The columns you will need most

| column | |
|---|---|
| `cell_id` | the id of the Xenium run |
| `label_id` | the value of this cell in the masks (row number + 1) |
| `sample_id` | the sample polygon that contains the cell; empty outside all polygons (only with polygons) |
| `cell_final_x_um`, `cell_final_y_um` | centre of the cell on the target |
| `cell_final_area_um2`, `nucleus_final_area_um2` | areas |
| `qc_contrast_status` | `pass`, `fail` (the 5% of cells whose nucleus is least visible in the target) or `not_measured` |
| `cell_shifted` | the cell was moved |
| `qc_flags` | all flags of this cell as text, empty for most |

## From the Xenium run

`x_centroid`, `y_centroid` (µm in the Xenium frame), `transcript_counts`, `total_counts`, the control counts (`control_probe_counts`,
`genomic_control_counts`, `control_codeword_counts`, `unassigned_codeword_counts`, `deprecated_codeword_counts`), `cell_area`,
`nucleus_area`, `nucleus_count`, `segmentation_method`: copied from `cells.parquet` of the run. Which of them exist depends on the version of
the instrument's software.

## Masks

For each of `cell_stage2`, `nucleus_stage2`, `cell_final` and `nucleus_final`:

| column | |
|---|---|
| `<mask>_n_px`, `<mask>_area_um2` | size in target pixels and µm² |
| `<mask>_x_px`, `<mask>_y_px` | centre, target pixels |
| `<mask>_x_um`, `<mask>_y_um` | centre, µm |
| `n_parts_stage2`, `n_parts_final` | number of pieces of the cell mask (1 for almost all) |

## Moving single cells

| column | |
|---|---|
| `cell_anchor_proposed` | the nucleus was found in the target, so there is a proposed shift |
| `cell_anchor_accepted` | the proposal passed every test |
| `anchor_status`, `anchor_reason` | `accepted`, or `rejected` and the first test it failed (below); `not_run` without cell refinement |
| `anchor_dx_um`, `anchor_dy_um`, `anchor_shift_um` | the proposed shift on the target and its length; the first two also `_px` |
| `anchor_confidence` | similarity of the match: a correlation, at most 1, rarely below 0 |
| `anchor_contrast_before`, `anchor_contrast_after` | outline contrast as registered, and at the new position when the proposal was accepted; otherwise the first value again (the measured one is `contrast_prop` in `cell_anchor/cell_anchor.parquet`) |
| `shift_applied` | the cell was moved: accepted, allowed on this slide and not put back |
| `cell_shifted` | the same, and at least one pixel changed |
| `final_dx_um`, `final_dy_um` | the shift that was applied, 0 for all other cells |
| `tile_class` | how well the 250 µm around the cell fit as registered: `good` (median shift below 0.5 µm), `bad` (above 1 µm) or empty |

| `anchor_reason` | |
|---|---|
| `below_min_shift` | already in place: less than 0.4 µm off. The most frequent reason on a good slide. |
| `no_ncc_gain` | the match is hardly better at the new position |
| `no_contrast_gain`, `no_contrast` | the outline does not fit better at the new position, or could not be measured there |
| `low_score`, `no_match` | the nucleus was not found with certainty |
| `ambiguous_peak` | two places fit equally well |
| `shift_too_large` | more than 4 µm |
| `incoherent_neighbours` | disagrees with the cells around it |
| `no_nucleus` | the cell has none |

## Boundaries around moved cells

| column | |
|---|---|
| `boundary_relaxed` | pixels were exchanged with a neighbour, or a gap was filled |
| `n_px_lost_overlap`, `n_px_won_overlap`, `n_px_gap_gained` | such pixels; the same as `area_um2_...` |
| `n_px_source` | pixels before that: of the moved mask, or as registered |
| `frac_px_reassigned_overlap`, `frac_px_won_overlap`, `frac_px_gap_gained` | the same as shares of the cell |
| `frac_source_px_kept`, `frac_final_px_from_source` | share of the pixels that the cell kept, and of the final cell that was its own before |
| `cell_area_change`, `nucleus_area_change` | final area / area as registered - 1 |
| `cluster_size` | moved cells in the group that was settled together; 0 for cells that no exchange of pixels touched |
| `revert_reason` | why a move was put back: it split the cell (`self_split`), left nothing of the cell or its nucleus (`self_empty_cell`, `self_lost_nucleus`), or did one of these to a neighbour (`broke_neighbour`) |
| `unresolved_reason` | a problem that putting back did not solve |

## Quality

| column | |
|---|---|
| `contrast_stage2`, `contrast_final` | outline contrast: how much darker (H&E) or brighter (fluorescence) the target is inside the nucleus outline than around it. About 0 means that the outline does not mark a nucleus. |
| `contrast_percentile` | rank of `contrast_final` among the cells of the slide, 0-1 |
| `n_transcripts` | transcripts that Xenium assigned to the cell |
| `n_tx_outside_stage2_mask`, `n_tx_outside_final_mask` | those that lie outside the cell mask on the target |
| `n_polygons` | sample polygons that contain the cell; more than 1 means that polygons overlap |

| flag | |
|---|---|
| `flag_low_contrast` | `qc_contrast_status` is `fail` |
| `flag_large_area_change` | the cell or its nucleus became more than 20% larger or smaller |
| `flag_multipart_final` | the mask has more than one piece |
| `flag_reverted` | a move was put back |
| `flag_empty_cell_final` | the cell has no pixel, for example outside the target image |
| `flag_empty_nucleus_final` | the nucleus lost its last pixel when cells were moved. A nucleus outside the target image has `nucleus_final_n_px` 0, but not this flag. |
| `flag_unresolved_topology` | `unresolved_reason` is not empty |

## Transcripts

`points/transcripts` in the archive keeps all columns of `transcripts.parquet` of the run and adds:

| column | |
|---|---|
| `x`, `y` | final position in target pixels |
| `x_final_um`, `y_final_um`, `x_stage2_um`, `y_stage2_um` | final position, and as registered; also `_px` |
| `label_id` | cell, 0 = none |
| `in_final_mask`, `in_stage2_mask` | whether it lies inside the mask of its own cell |

A transcript keeps the cell that Xenium gave it. Cells are never filled again from the moved masks.
