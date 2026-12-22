# Example: 79 tissue pieces on one Xenium slide

A real run of the [workflow for slides with many tissues](mapping.md), step by step with its pictures. The slide holds 79 skin
pieces, 16 x 40 mm, many of them touching. The input is the DAPI morphology image (`ch0000_dapi.ome.tif`, 75,483 x 188,496 px)
and a photo of the drawing made when the slide was prepared.

| step | time (8 threads) | result |
|---|---|---|
| 1. outline | 40 s | 77 polygons, 14 marked as doubtful |
| 2. correct | 7 s | 2 polygons cut in two: 79 pieces |
| 3. sample ids | 75 s + your check | 78 of 79 ids right, the wrong one marked `check` |

## 1. Outline the pieces

```bash
slidereg segment-tissues ch0000_dapi.ome.tif --out tissues.geojson --figure tissues.png
```

![numbered outlines, doubtful pieces in pink](figures/tissues_step1_outlines.jpg)

*`tissues.png`: pieces are numbered from top to bottom; pink = `review: true`.*

Pink means "look here", not "wrong". Of the 14, two hold two tissues each (003 and 069). The other 12 are single pieces, for
example 048, which has deep folds. 018 has a square bump on its right side; it does no harm and was left.

## 2. Correct them

```bash
slidereg edit-tissues tissues.geojson --tiff ch0000_dapi.ome.tif --split 003=2 069=2 \
    --out tissues_final.geojson --figure tissues_final.png
```

![003 and 069 before and after the cut](figures/tissues_step2_split.jpg)

*Top: 003 and 069 each hold two tissues that touch. Bottom: after the cut. The program finds the line; you only say how many
tissues there are.*

All pieces are numbered again, so old 004 is now 005, and old 069 is 070 and 071. That is why the sample ids come last.

## 3. Sample ids

![the hand drawing](figures/tissues_drawing.jpg)

*The drawing. Only the sketch is shown here; crop names and project titles from the photo before you use it.*

```bash
slidereg map-tissues tissues_final.geojson --tiff ch0000_dapi.ome.tif --drawing drawing.jpg --out mapping
```

![AI proposal with the pieces to check in pink](figures/tissues_step3_proposal.jpg)

*`mapping/mapping_review.png`: pink = check, yellow = the readers agree but the writing is partly unclear, blue = all three
readers are sure. The small number is the piece.*

All 79 pieces were matched to the right box, including ids written outside the box (472, 476, 471.2) and the hatched box that
the legend explains (458). What remains is handwriting. Some rows of `mapping.csv` (long notes shortened):

| piece | sample_id | check | verified | other_readings | votes | note |
|---|---|---|---|---|---|---|
| 001 | 476 | ok | | | 3/3 | |
| 022 | 428.2 | check | | | 3/3 | id used by 022+023 |
| 026 | 380 | look | | 390 360 330 | 3/3 | Small vertical writing. |
| 027 | 379 | check | | 378 329 328 376 | 3/3 | Last digit touches the box edge and could be an 8. |

- **027** is the one error: it is 378. All three readers read 379, so agreement alone does not make an id right. The row was
  marked because the readers said that the digit is unclear.
- **022 and 023** carry the same id in the drawing. That can be right (two pieces of one sample) or a slip; only you can know.

**Correct it.** In `mapping.csv`, change 379 to 378 and fill in `verified` for the 15 `check` rows:

| piece | sample_id | check | verified |
|---|---|---|---|
| 022 | 428.2 | check | AB |
| 027 | **378** | check | AB |

Run the same command again to see the result:

![after the correction](figures/tissues_step3_corrected.jpg)

*Green = verified by a person. Nothing is left to check, so the registration accepts the file.*

**With a list of the expected ids** (`--sample-ids ids.txt`), 027 is proposed as 378 straight away: 379 is not on the list, 329
already belongs to another piece, and 378 is the only other reading left. It is still marked `check`.

## 4. Register and export

```bash
slidereg register-nuclei --fixed XENIUM_DIR --moving he.tif --moving-px-um 0.25 \
    --geojson tissues_final.geojson --mapping mapping/mapping.csv --out reg
slidereg export-final --xenium XENIUM_DIR --target he.tif --target-px-um 0.25 --stage2 reg/stage2 \
    --samples-geojson tissues_final.geojson --mapping mapping/mapping.csv --out final --slide slide1
```

The 79 pieces become 78 samples: 022 and 023 are both 428.2, so they are registered separately and exported together, as
`slide1__428.2.zarr.tar.gz`. This step has not been run for this slide yet, so there is no picture of it; for the pictures of
a registration see [qc.md](qc.md).

## What to take from it

- The outline rules, the cuts and the use of the id list were developed on this slide. Expect more corrections on others.
- Your time goes into two decisions: which outlines to split or merge, and the `check` rows.
- The photo was only 352 x 539 px. A sharper one is the easiest improvement.
