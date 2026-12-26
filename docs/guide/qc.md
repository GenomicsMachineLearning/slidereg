# Checking a result

Look at every slide before you analyse it. It takes two minutes: one picture after `register`, one report after `export-final`. This page
shows what good looks like and what to do when something looks different.

## After `register`

1. **The verdict**, printed at the end and stored in `registration.json`: `good`, `check` or `failed` for each image
   ([what it means](register.md#is-it-good)).
2. **`qc/all_images.png`.** Each row is one place on the slide, each column one image. The outlines are the same nuclei in every
   column. They should sit on the nuclei in all of them. A place that does not fit is shown first.
3. **`qc/window_map.png`.** The windows on the slide: blue ones are in place, orange ones are more than 2 µm off, red ones do not show
   the same nuclei. A few red ones are normal; many next to each other are a piece of tissue that lies wrong or is damaged.

![windows of a registered slide](../figures/registered_he.jpg)

*Good: the outlines come from the Xenium run (right) and sit on the same nuclei in the H&E (left).*

| what you see | what it means |
|---|---|
| outlines on the nuclei in every row | go on |
| outlines on the nuclei in most rows, beside them in one | a local problem (fold, tear, missing tissue). Look at the numbers of that place in `qc/windows_<name>.csv`. |
| outlines beside the nuclei everywhere, by the same distance | wrong pixel size, or a failed first alignment |
| completely different tissue left and right | wrong file, or the wrong orientation was chosen |

What to do in the last three cases: [troubleshooting](troubleshooting.md#the-verdict-is-failed).

`qc/windows_<name>.csv` has one row per window: its centre on the fixed image (`x_um`, `y_um`), the shift that is left (`dx_um`, `dy_um`,
`shift_um`) and how similar the two images are there, as they are (`ncc`) and after removing the shift (`ncc_aligned`). With
`ncc_aligned` below 0.3 the images do not show the same nuclei there (`same_nuclei`), and the shift means nothing. `in_place` is the
result for the window, `area_in_place` the share of windows in place among it and its nearest seven.

## After `export-final`

Open `REPORT.html`. It contains the numbers and up to five pictures, which are also in `figures/`.

| picture | the question it answers |
|---|---|
| `all_images.png` | do all images and stains fit in the same windows? (when stains or further images were moved) |
| `qc_nuclei_by_sample.png` | is every sample aligned? |
| `qc_cell_outlines.png` | do the cell outlines, as registered, fit the target image? |
| `overview.png` | how many cells were moved, how far, and where? |
| `roi_panels.png` | what happened to single cells? (when cells were moved) |

With the Xenium run itself as the target there is nothing to compare: only `overview.png` and, with further images, `all_images.png`. A line in bold at the top of the report says
when the registration does not seem to fit.

The examples below come from an H&E slide with 20 samples and 875,911 cells.

### Every sample aligned?

![nuclei per sample](../figures/qc_nuclei_by_sample.jpg)

*One window of 120 µm per sample. Xenium DAPI in green, hematoxylin in magenta, white where both are. The title gives the shift in this
window and the median of the sample.*

Samples 1 to 19 have medians of 0.02-0.07 µm (number 6 is so small that none of the random windows lies in it). Sample 20 has one of 1.33 µm although its window fits. Half of its windows lie on torn connective tissue with
hardly any nuclei, partly out of focus, where there is nothing to compare; the other half is in place. So when the median of a sample is high, look where its bad windows are
and whether both images show nuclei there: `qc/window_qc.csv` has the position and `ncc` of each, `qc/window_qc_by_sample.csv` the numbers per sample.

### The whole slide

![shift that is left in 800 windows](../figures/qc_window_shift.png)

*800 random windows of 60 µm at full resolution, after the registration. Left: the shift that is left. Right: the same against the
similarity of the two images.*

The median is 0.030 µm, 90% are below 0.109 µm. The few windows with a large shift have a low similarity: one of the images has hardly any
nuclei there. Among the 767 windows with nuclei in both, 0.4% are above 1 µm. A complete CODEX slide gave the same median.

These windows are spread over the tissue, those of the verdict after `register` over the nuclei. That is why this slide has 4% of windows without a match here and 2% there.

### Outlines on the target

![cell outlines](../figures/qc_cell_outlines.jpg)

*The cell outlines, as registered, on the H&E (left) and on the Xenium DAPI (right), each in its own orientation. The report shows the samples with the worst and the
best medians among those with at least 20 windows; these are the three worst of them. The outlines should follow the nuclei in both images.*

### Single cells that were moved

![overview of the moved cells](../figures/qc_overview.jpg)

*Left: where the windows of the next picture are. Middle: how far cells were moved. Right: change of the cell area.*

Here 41,630 cells (4.8%) were moved, by 0.81 µm in the median and 4 µm at most, which is the limit. The change of the area is centred on 0.

![single cells before and after](../figures/qc_roi_panels.jpg)

*Four of the eight windows of 40 µm in the report: two with many moved cells, two with resolved overlaps. The others show filled gaps, a cell that was put back,
and a random place that should not change. Columns: as registered; final, with arrows for the moves; the changed pixels (blue moved, red overlap, green gap,
yellow left); the two nuclear stains (white where they agree).*

| warning sign | what it can mean |
|---|---|
| many moves at the limit of 4 µm | the registration itself is off there |
| the change of the area is not centred on 0 | report it, this should not happen |
| arrows that disagree with their neighbours | wrong matches; leave out cells with low contrast (below) |
| "Per-cell shifts applied: False" | on this slide, real moves were not clearly better than random ones. All cells stay as registered. This is the safe outcome, not an error. |

## Cells to leave out

`tables/cells.parquet` says for every cell how well it fits:

```python
import pandas as pd

cells = pd.read_parquet("export/tables/cells.parquet")
good = cells[cells.qc_contrast_status != "fail"]
```

- `qc_contrast_status == "fail"`: the nucleus stands out least from its surroundings in the target image. By definition these are the lowest 5% of the cells of a slide, so
  some of them can be fine. On the two complete slides tested, all of them had a contrast below 0: there the outline does not mark a nucleus of the target.
- `contrast_percentile`: the same as a number from 0 to 1, for a cut of your own.
- `flag_large_area_change`, `flag_multipart_final`: cells whose shape changed a lot, or that consist of several pieces.

Every column: [cell table](../reference/cell-table.md).

## The numbers behind the pictures

`qc/refinement_qc.json` holds everything the report shows. For the slide above:

| | |
|---|---|
| test on random moves | real moves pass 2.21 times as often as random ones (needed: 2), so they were used |
| proposed, accepted, moved, put back | 865,174, 42,679, 41,630, 1,049 cells |
| main reasons against a move | shift below 0.4 µm (641,126), match not better (100,063), outline not better (53,368), no good match (23,582) |
| outline contrast of moved cells | 1.32 before, 1.83 after (median) |
| mask pixels identical to the registered ones | 99.9% |
| transcripts outside the mask of their cell | 1.27% as registered, 1.43% final |

How accurate the registration itself is, on nuclei it never used: [validation](../methods/validation.md).
