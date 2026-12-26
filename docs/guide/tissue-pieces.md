# A slide with many tissue pieces

Some slides carry dozens of small pieces of tissue. Drawing and naming a polygon for each by hand takes an hour and invites mistakes.
Three commands do the drawing, and you decide:

```text
1 segment-tissues  ->  2 edit-tissues  ->  3 map-tissues  ->  4 register, export-final
  outline, number      you: split, merge   you: check ids     --samples ... --mapping ...
```

Every step on a real slide, with pictures: [example with 79 pieces](example-79-tissues.md). Steps 1 and 2 need the `final` extra. The steps read one
morphology TIFF; no H&E or CODEX image is involved yet.

## 1. Outline the pieces

```bash
slidereg segment-tissues ch0000_dapi.ome.tif --out tissues.geojson --figure tissues.png
```

**Use the DAPI file** of the run (`morphology_focus/ch0000_dapi.ome.tif` or `morphology_focus_0000.ome.tif`). In the other stains part
of the tissue can be too dark.

Look at `tissues.png`, or open `tissues.geojson` in Xenium Explorer. Pieces are numbered from top to bottom. Pink ones are doubtful
(`review: true` in the file): mostly one outline that may hold two pieces.

| option | |
|---|---|
| `--margin-um` | margin around the tissue (default 20) |
| `--min-area-um2` | smaller fragments join the piece within 20 µm, or are ignored (default 250,000 = 0.25 mm²). Lower it for small biopsies. |
| `--max-hole-um2` | gaps inside the tissue up to this size are filled (default 250,000) |
| `--threshold` | the intensity from which on a pixel is tissue (default: from the background of the image) |

## 2. Correct them

```bash
slidereg edit-tissues tissues.geojson --tiff ch0000_dapi.ome.tif --split 003=2 069=2 --merge 010,011 \
    --out tissues_final.geojson --figure tissues_final.png
```

- `--split 003=2`: polygon 003 holds two tissues. You give the number; the program finds the line, from notch to notch along the darkest
  way.
- `--merge 010,011`: these belong together. Polygons that do not touch stay separate polygons with one number.
- The numbers are those of the input file. In the new file **all pieces are numbered again** from top to bottom; `--keep-ids` prevents
  this.

Repeat on the new file until the figure is right. Finish this step before the next one, because sample ids belong to the numbers.

## 3. Sample ids

Fill in a table yourself:

```bash
slidereg map-tissues tissues_final.geojson --tiff ch0000_dapi.ome.tif --out mapping
```

or let AI readers propose the ids from a photo of the drawing that was made when the slide was prepared:

```bash
slidereg map-tissues tissues_final.geojson --tiff ch0000_dapi.ome.tif --drawing drawing.jpg --out mapping
```

> **Privacy.** With `--drawing`, the photo (with everything written on that page) and the picture of the slide are sent to the AI service
> behind Claude Code. Crop names and patient details from the photo first, or fill in the table by hand.

| file in `mapping/` | |
|---|---|
| `mapping.csv` | **the file you correct** |
| `mapping_review.png` | drawing, slide with the ids, and the list of rows to check |
| `input/` | what the readers see: the numbered slide, enlarged tiles of the drawing, `PROMPT.md` |
| `readings/` | the answer of each reader |

**How the proposal is made.** Three readers (`--readers`) compare the drawing with the numbered slide, independently of each other. Each is
a new session of [Claude Code](https://code.claude.com/docs) (`claude` must be installed and signed in) that can read `input/` only. The
most frequent id is proposed.

| `check` | meaning | what to do |
|---|---|---|
| `check` | the readers disagree, a character is unclear, the box is in doubt, or several pieces have this id | compare with the drawing |
| `look` | the readers agree, the writing is partly unclear | glance at it |
| `ok` | all readers are sure | |

**Correct it.** Change `sample_id` where it is wrong and write anything, such as your initials, into `verified` for every `check` row.
Until that is done, the registration refuses the file (`--allow-unverified` overrides this). An empty `sample_id` leaves a piece out. Run
the same command again to redraw the figure; your `mapping.csv` is never overwritten.

> **Excel** turns `008` into `8` and `13.10` into `13.1`. Use a text editor, or import every column as text. A proposed mapping that has
> lost its leading zeros is refused; in a file you wrote yourself there is only a warning.

**Better proposals.** Use a sharp photo. If you know which ids are on the slide, put them into a text file, one per line, and add
`--sample-ids ids.txt`. A reading that is not on the list is marked `check`, and replaced if exactly one of the other readings is on the
list and still free. Only this protects against a character that every reader misreads.

**Another AI, or your own prompt.** `--no-run` writes `input/` and starts no reader. Change `input/PROMPT.md` and run again without
`--no-run`, or give the folder to another AI, save its answers as `readings/<name>.json` and run again with `--no-run`.

**How good is it?** On one slide with 79 pieces and a photo of 352 x 539 px, each reader had 78 ids right. All three misread the same digit,
and that row was marked `check`. No wrong id was marked `ok` or `look`. An earlier test with a similar prompt had 75 to 77 of 78 ids right. One slide is not much:
look at every row on your first slides.

### The mapping file

Any CSV (comma, semicolon or tab) with this header works, whoever made it:

```text
piece,sample_id
001,476
002,466.1
003,
```

- One row for every piece. An empty `sample_id` leaves the piece out. Pieces with the same `sample_id` are one sample.
- Optional: `check` and `verified` (above); `x_px` and `y_px`, a point inside the piece in full-resolution pixels. With the point, a mapping
  made before the pieces were numbered again is recognised and refused.
- Sample ids become file names, so they cannot contain `/ \ : * ? " < > |`.

## 4. Register and export

```bash
slidereg register --image xenium=/data/run1 he=/data/he.tif --px-um he=0.25 --fixed he \
    --samples tissues_final.geojson --mapping mapping/mapping.csv --out reg
slidereg export-final --registration reg --out export --slide slide1
```

The polygons with their sample ids are written to `reg/samples.geojson` (the old number stays as `piece`), and the export takes them from
there. Separate pieces of one sample are registered one by one and exported together; its archive is the box around all its pieces, which
is large when they are far apart.

After a change in the mapping, run `register` again with the new file. When samples only get other names, nothing is computed. When a piece goes to another sample or is
left out, the outline of a sample has changed: `register` stops and says which `pairs/<name>` to delete, and the images are registered again. A finished export keeps its
sample ids, so give it a new output folder.

## How the outlines are found

1. **Tissue.** At about 4 µm per pixel, everything clearly brighter than the background is tissue. The threshold is relative to the
   background, because the usual Otsu threshold loses dim dermis.
2. **Pieces.** Wherever two parts might touch (dark lines, necks, gaps up to 20 µm), the contact is looked at again at 0.85 µm per pixel.
   Two pieces are separated by a dark line, or if the tissue between them is a narrow bridge, shorter than 0.27 times the width of the
   smaller piece. Otherwise they stay together.
3. **Margin and file.** All pieces grow by the margin at the same time, so that neighbours share an edge. The written polygons are checked:
   valid, inside the image, without overlap, all tissue covered. Otherwise nothing is written.

Compared with 78 pieces marked by hand on one skin slide, many of them touching:

| input | outlines with exactly one marked piece | with two marked pieces | extra outlines |
|---|---|---|---|
| DAPI, 2D | 74 of 78 | 2 (both pink) | 1 (a real piece that was not marked) |
| DAPI, 3D stack | 70 of 78 | 4 (2 pink) | 1 (the same) |
| 18S | 76 of 78 | 1 (pink) | 32 (broken dermis) |

The rules were developed on this slide, so expect somewhat worse results on others. On the same slide, both joined pairs were cut correctly;
of 24 groups of 2-3 neighbours that were merged and cut again, 22 came back with more than 95% overlap and 2 with 93-95%.

**Limits.** Pieces that touch over a wide front without a dark line look like one in DAPI and stay together. Bright debris is outlined as
tissue.

## In Python

```python
from slidereg import edit_tissues, map_tissues, segment_tissues

tiff = "ch0000_dapi.ome.tif"
segment_tissues(tiff, "tissues.geojson")
edit_tissues("tissues.geojson", tiff, split={"003": 2, "069": 2}, merge=[("010", "011")], out="tissues_final.geojson")
map_tissues("tissues_final.geojson", tiff, "mapping")
```
