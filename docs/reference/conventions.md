# Conventions

Coordinates, transforms, and a few facts about image files that slidereg takes care of. You need this page only when you use the files in your
own code or another program.

## Fixed, moving, and the direction of a transform

- **fixed**: the image that stays. Its pixel grid is the grid of the results.
- **moving**: an image that is brought onto it.
- A transform **T leads from the fixed to the moving image**: for a point `p` on the fixed image, `T(p)` is the same place in the moving one.

This direction may look backwards, but it is what both uses need: to bring a *point* from the fixed to the moving image, compute `T(p)`; to
bring the moving *image* onto the fixed one, look up the colour at `T(p)` for every fixed pixel.

For the other direction ask for the transform between the two images the other way round: `reg.transform("codex", "he")`.

## Units

- Positions are **micrometres from the outer corner** of the top left pixel. The first pixel covers 0 to `px`, its centre is at `px / 2`.
  Xenium outlines and SpatialData use the same convention.
- `x` runs along columns to the right, `y` along rows downwards.
- Pixel positions in the results follow the same rule: pixel (0, 0) covers [0, 1).
- With ITK or SimpleITK use the pixel size as spacing and **half a pixel as origin**, because ITK counts from pixel centres.

## Orientation

Scanners store the same section turned or mirrored. There are 8 ways to turn and mirror an image by right angles, written as
`op = (transpose, k)`:

```text
oriented = numpy.rot90(image.T if transpose else image, k)
```

The first alignment tries all 8. `T` includes the result, so everything you get from slidereg refers to the image as it is in your file. Only the numbers inside
`field.npz` refer to the turned image (below).

## The transform files

A `transform/` folder holds one transform:

| file | content |
|---|---|
| `field.npz` | the displacement `D` on a regular grid, linear in between. **This is the transform**, which everything reads: `p + D(p)` is the place on the moving image *after* it was turned by `op`. |
| `transform.json` | the orientation `op`, sizes, pixel sizes, what was run, times |
| `elastix/TransformParameters.*.txt` | parameter files of the elastix steps, only for the first alignment. Do not use them with transformix: the B-splines and the per-sample alignment are in `field.npz` only. |

The grid of `field.npz` is 20 µm or finer, much finer than the bends it describes. `load_result("reg/transforms/codex").to_moving_um(x, y)` does all of it; the
same without slidereg:

```python
import json
import numpy as np
from scipy.ndimage import map_coordinates

folder = "reg/transforms/codex/transform"
z, meta = np.load(f"{folder}/field.npz"), json.load(open(f"{folder}/transform.json"))
x, y = 300.0, 200.0                                         # a point on the fixed image, in µm

at = [[(y - z["origin_um"][1]) / z["spacing_um"]], [(x - z["origin_um"][0]) / z["spacing_um"]]]
dx, dy = (map_coordinates(z[k], at, order=1, mode="nearest")[0] for k in ("dx", "dy"))
x, y = x + dx, y + dy                                       # on the turned moving image

(mirrored, turns), (height, width) = meta["op"], meta["moving_extent_um"]
if mirrored:
    height, width = width, height
for i in range(turns):                                      # turn it back, 90 degrees at a time
    x, y = (width, height)[(turns - 1 - i) % 2] - y, x
if mirrored:
    x, y = y, x
print(x, y)                                                 # on the moving image as it is in the file
```

## Cells and masks

- `label_id` is the row number in the Xenium `cells.parquet` + 1. This is also the number of the cell in Xenium's own masks. It is never
  changed. Every mask, outline, transcript and table has it, next to the text id `cell_id`.
- A nucleus mask has the number of its cell. A cell with two nuclei has one nucleus label.
- Cytoplasm is the cell mask without its nucleus.
- Outlines are traced along the pixel edges of the masks. Where both differ, the mask is right.
- Transcripts keep the cell that Xenium gave them.

## Pyramid levels

Large images hold smaller copies of themselves. slidereg uses them for the coarse steps, and two properties of such copies would spoil a
registration without anyone noticing:

**The grid can be shifted.** If a copy is made by taking every fourth pixel instead of the mean of four by four, its content sits up to half a
coarse pixel off. Some programs shift the copies by several pixels. Two examples:

| copy | Xenium: µm per pixel | shift in x and y | H&E files of one scanner: µm per pixel | shift in x and y |
|---|---|---|---|---|
| 1 | 0.425 | -0.1 µm | 0.5 | +1.1 µm |
| 2 | 0.85 | -0.3 µm | 1 | +3.3 µm |
| 3 | 1.7 | -0.7 µm | 2 | +6.8 µm |

slidereg measures the shift of every copy it uses, by comparing it with the full resolution in about 12 windows of tissue, and corrects for it. Up to a third of
the windows may disagree with the others, for example because they show no clear pattern. The log shows the result:
`level 2 (0.850 um/px) grid shift vs level 0: ...`.

**The pixel size can be off.** Dividing the widths of two copies does not give the exact factor, because widths are rounded and some programs cut
the edge. One H&E had 99,842 pixels in full resolution and 24,954 in the copy that is four times smaller, not 24,960. The ratio of the widths is
0.03-0.06% wrong, which is 6-14 µm across a slide of 2 cm: samples far from the corner failed to register. slidereg takes the whole number (4),
warns once per file, and checks it against the image content.

## Images without smaller copies

Some H&E scans are one huge image (for example 108,147 x 57,347 pixels, 18.6 GB). slidereg reads such a file once from start to end, writes copies of
1, 2, 4 and 8 µm per pixel (about 1.5 GB), and uses them from then on. `register` keeps them in `reg/pairs/<name>/cache/`, `export-final` makes its own in
`work/pyramid_cache/`, so the file is read once by each. The copies belong to one file with one size, date and pixel size; if the file changes, they are made again.

## Archives

`.zarr.tar.gz` is a zarr folder packed into one file, because clusters limit the number of files. It is built in `$TMPDIR` and only the finished
archive is copied to the output folder.

`open_zarr_targz` unpacks an archive into `$TMPDIR/slidereg_zarr_cache` and uses that copy again as long as the archive is the same file (path,
size, date). Copies stay until you remove them: `archive.clean()`, `slidereg unpack --clear`, or the end of the job if your cluster empties
`$TMPDIR`.
