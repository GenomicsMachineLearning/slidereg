# From a slide with many tissues to named samples

For a Xenium slide that carries many tissue pieces: outline them, correct the outlines, give each piece its sample id, and
register and export per sample. Steps 1, 2 and 4 are for everyone; step 3 can use AI or be filled in by hand.

```
1 segment-tissues -> 2 edit-tissues -> 3 map-tissues -> 4 register-nuclei / export-final
  tissues.geojson    you: split, merge   you: correct mapping.csv    --mapping mapping.csv
```

[`examples/multi_tissue_slide.sh`](../examples/multi_tissue_slide.sh) has all the commands;
[example-multi-tissue.md](example-multi-tissue.md) shows every step on a real slide with 79 pieces.

## 1. Outline the pieces

```bash
slidereg segment-tissues $TIFF --out tissues.geojson --figure tissues.png
```

`TIFF` is the DAPI morphology image. Look at `tissues.png` (pieces in pink are doubtful) or open `tissues.geojson` in Xenium
Explorer. How it works and its limits: [tissues.md](tissues.md).

## 2. Correct them

```bash
slidereg edit-tissues tissues.geojson --tiff $TIFF --split 003=2 069=2 --merge 010,011 \
    --out tissues_final.geojson --figure tissues_final.png
```

Give the number of tissues in a polygon (`--split`) or the pieces that belong together (`--merge`). Repeat on the new file
until the figure is right. **Finish this before step 3**: the pieces are numbered again after every edit.

## 3. Sample ids

```bash
slidereg map-tissues tissues_final.geojson --tiff $TIFF --drawing drawing.jpg --out mapping      # AI proposal
slidereg map-tissues tissues_final.geojson --tiff $TIFF --out mapping                            # empty table to fill in
```

| file in `mapping/` | |
|---|---|
| `mapping.csv` | **the file you correct** |
| `mapping_review.png` | drawing, slide with the ids, and the list of rows to check |
| `input/` | what the AI readers see: numbered slide, enlarged tiles of the drawing, `PROMPT.md` |
| `readings/` | the answer of each reader |

**How the proposal is made.** Three AI readers (`--readers`) compare the drawing with the numbered slide independently of each
other. Each is a new Claude Code session (`claude` must be installed and signed in) that can only read `input/`; it gets no
memory, settings or earlier messages. The most frequent id is proposed.

| `check` | meaning | what to do |
|---|---|---|
| `check` | the readers disagree, a character is unclear, the box is in doubt, or the id is used by several pieces | compare with the drawing |
| `look` | the readers agree, the writing is partly unclear | glance at it |
| `ok` | all readers are sure | |

**Correct it.** Edit `sample_id` where it is wrong, and write anything (e.g. your initials) in `verified` for every `check` row;
the registration refuses the file until that is done. An empty `sample_id` leaves a piece out. Run the same command again to
redraw the figure from your corrections; `mapping.csv` is never overwritten (delete it to start again).

> **Excel** turns `008` into `8` and `13.10` into `13.1`. Use a text editor, or import every column as text. A proposed
> mapping that lost its leading zeros is refused; in a file you wrote yourself it only gives a warning.

**Better results.** Use a sharp photo. If you know which ids are on the slide, put them in a text file, one per line, and add
`--sample-ids ids.txt`: a reading that is not on the list is marked `check`, and replaced when exactly one of the other
readings is on the list and not yet used by another piece. This is the only protection against a character that every reader misreads.

**Your own prompt or another AI.** `--no-run` only writes `input/`. Edit `input/PROMPT.md` and run again without `--no-run`,
or give the folder to another AI, save each answer as `readings/<name>.json` and run again with `--no-run`.

**Privacy.** The readers send the drawing (with everything written on that page) and the slide image to the AI service. Crop
names or patient details from the photo first, or fill in the table by hand.

**How good is it?** One slide, 79 pieces, a 352 x 539 px photo: each of the three readers had 78 ids right. All three read 378
as 379; that row was marked `check`. No wrong id was marked `ok` or `look`. An earlier test with a similar prompt gave 75-77 of
78. One slide is not much: look at every row on your first slides.

## The mapping file

Any CSV (comma, semicolon or tab) with this header works, whoever made it:

```
piece,sample_id
001,476
002,466.1
003,
```

- One row for every piece of the GeoJSON. Empty `sample_id` = left out. Pieces with the same `sample_id` are one sample.
- Optional: `check` and `verified` (above), `x_px` and `y_px` (a point inside the piece, in full-resolution pixels). With the
  point, a mapping made before the pieces were renumbered is recognised and refused.
- Sample ids become file names, so `/ \ : * ? " < > |` are not possible.

## 4. Register and export

Give the same GeoJSON and mapping to both commands:

```bash
slidereg register-nuclei --fixed $XENIUM --moving $HE --geojson tissues_final.geojson --mapping mapping/mapping.csv --out reg
slidereg export-final --xenium $XENIUM --target $HE --stage2 reg/stage2 --samples-geojson tissues_final.geojson \
    --mapping mapping/mapping.csv --out final --slide slide1
```

- The named polygons are written to `reg/samples.geojson` and `final/samples.geojson` (sample id as the name, the old number as
  `piece`). `qc-images` takes `--mapping` as well.
- Separate pieces of one sample are registered separately (`<id>_part1`, `<id>_part2`) and exported as one sample. Its archive
  is the box around all its pieces, which is large when they are far apart; the tables hold only the cells of the sample.
- `export-final` refuses a changed mapping in a folder that already holds an export, because finished steps are not repeated.
- `--allow-unverified` accepts `check` rows that nobody has verified.

In Python: `segment_tissues`, `edit_tissues`, `map_tissues`, `apply_mapping`, and `mapping=` in `register_nuclei` and
`export_final`.
