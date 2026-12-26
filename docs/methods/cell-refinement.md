# Moving single cells

After the registration some cells are still a little beside their nucleus in the target image, in directions that differ from neighbour to neighbour.
No smooth transform can follow that. `export-final` therefore looks at every cell once more, and moves a cell only if the image clearly supports it. On
eight whole slides 4-11% of the cells were moved, by 0.7-1.0 µm in the median.

`--no-cell-refinement` switches this step off. Then `final` equals `stage2` everywhere.

## Which cells are moved

For each cell:

1. Its nucleus is searched within 6 µm in the target image. The best place gives a proposed shift.
2. The *outline contrast* is measured at the present and at the proposed position: how much the target differs between the inside of the nucleus outline
   and a ring of 1.5-4 µm around it. This measure does not use the matching of step 1.
3. The proposal must pass every test. The first one it fails is stored in `anchor_reason`:

| test | limit |
|---|---|
| the nucleus is found with certainty | similarity at least 0.6, and no second place nearly as good (0.03) |
| the shift is neither too long nor too short | 0.4-4 µm |
| the match becomes better | similarity +0.05 |
| the outline fits better | contrast +0.10 |
| the neighbours agree | at most 3 µm from the median of the cells within 15 µm |

## Whether the slide allows it

A test on single cells can be passed by chance. So every slide has to show that its shifts are better than chance: each proposed shift is turned by a random
angle and put through the same test of the outline. **Cells are moved only if the real shifts pass at least twice as often as the turned ones.** On
eight whole slides the ratio was 2.05-2.68.

If a slide does not pass, all cells stay as registered. The report says so.

A second check compares a larger surrounding of the nucleus (7 µm instead of 3 µm) at the accepted position. The match became better for 68-85% of the
accepted shifts on seven H&E slides and for 90% on a CODEX slide; for the turned shifts it did so in 26-38%, and became worse on average.

![where, how far, and what it does to the area](../figures/he_overview.jpg)

*An H&E slide with 36,007 moved cells: the places shown in the next picture, how far the cells were moved, and how much the area of the cells changed.*

![the same for a CODEX slide](../figures/codex_overview.jpg)

*The same for a CODEX slide with 56,396 moved cells.*

## What happens to the masks

A moved cell can end up on top of its neighbour, or leave a gap. Only the contact zone is settled:

- **A moved cell** is taken once more from the original Xenium mask at its new place, not from the mask that was already brought to the target. So
  a mask is resampled only once.
- **Overlap**: a pixel that belongs to a cell's own nucleus stays with that cell. Otherwise it goes to the cell in which it lies deeper.
- **Gap**: pixels that belonged to a cell before and now to none go to the nearest cell within 1 µm. Others become background. What was background before is
  never filled.
- **Broken cells**: if a cell would vanish, lose its nucleus or fall into more pieces than before, the move responsible is taken back.
  Anything that is still not right gets a flag. No cell is ever dropped.

Cells that were not moved and do not touch a moved one keep every pixel. On an H&E slide with 533,203 cells, 99.9% of all mask pixels stayed the same.

![single cells before and after](../figures/he_cell_refinement_rois.jpg)

*The H&E slide of the overview above. From left to right: as registered; final, with arrows for the moves; the changed pixels; both nuclear stains, white where they agree.*

![single cells on CODEX](../figures/codex_cell_refinement_rois.jpg)

*The same on a CODEX slide.*

## Transcripts

Transcripts move with their cell. They keep the cell that Xenium gave them, also when a pixel changed hands. How many now lie outside the mask of
their cell is in the cell table and in the report (1.25% before and 1.37% after on the slide with 533,203 cells).

## Settings

The limits above (`refine/cell_anchor.py`, `CELL_ANCHOR`) were fixed before the results were looked at. The settings of the masks can be changed in Python
([list](../reference/config.md#settings-of-the-export)).

An own run of the matching can be handed over with `--anchor DIR`. slidereg checks that it belongs to the same transform.
