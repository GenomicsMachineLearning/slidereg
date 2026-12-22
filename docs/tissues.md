# Tissue pieces (`slidereg segment-tissues`)

Outlines and numbers every tissue piece of a Xenium slide from one morphology TIFF, for manual review in Xenium Explorer.
The whole path from here to named samples: [mapping.md](mapping.md), with pictures in the
[example](example-multi-tissue.md).

```bash
slidereg segment-tissues morphology_2d/ch0000_dapi.ome.tif --out tissues.geojson
```
```python
from slidereg import segment_tissues
fc = segment_tissues("morphology.ome.tif")          # writes tissues.geojson, returns the FeatureCollection
```

Only the given file is read (not the channel files named in its OME-XML) and only the GeoJSON is written (and a numbered
picture with `--figure FILE.png`). Needs the
`final` extra (rasterio). **Use the DAPI file**: 18S and the other stains can leave the dermis below the threshold.

## What happens

1. **Detect.** The pyramid level nearest below 4 um/px (z maximum projection), smoothed, thresholded just above the
   background. Like sopa's `staining` mode, but relative to the background, because Otsu loses dim dermis. `--threshold`
   (image counts) overrides it. Enclosed gaps up to `--max-hole-um2` are filled.
2. **Separate.** Possible contacts (dark lines, necks, gaps up to 20 um) are checked at ~0.85 um/px. Two pieces are
   separated by a dark seam, or where the tissue that bridges them (the contact without gaps and dark seam) is shorter
   than 0.27 x the width (square root of the area) of the smaller piece. Otherwise they stay together. A fragment below
   `--min-area-um2` (0.25 mm2) joins the piece within 20 um of it, or is ignored. Lower it for small biopsies.
3. **Margin.** 20 um, all pieces grown together (nearest piece wins), clipped to the image. Without a pixel size in the
   TIFF: two working pixels.
4. **Export and checks.** Shared pixel edges, simplified by about one working pixel. The written geometry is checked for
   simple valid polygons, positive area, image bounds, coverage of the detected tissue and zero overlap. If the simplified
   outlines fail, the pixel edges are used; if those fail, nothing is written.

## The file

Full-resolution morphology pixels, x right, y down. Per feature: a unique `id`, `objectType: "annotation"`, `name` and
`classification.name` (`001`, `002`, ... by the top of the piece, then its left) and `review`. A piece that surrounds
another piece or a large gap is cut into several polygons with the same number.

`review: true` marks a doubtful contact (bridge 0.2-0.5 x the width, or much open gap) or a long narrow cleft. Mostly this is
one polygon that may hold two pieces; it can also be a piece that was split at a borderline bridge.

## Check against hand-marked pieces

One skin slide with 78 marked pieces, many of them touching:

| input | one polygon = one marked piece | polygons with two marked pieces | extra polygons |
|---|---|---|---|
| DAPI, 2D | 74 / 78 | 2 (both flagged) | 1 (a real piece without a mark) |
| DAPI, 3D stack | 70 / 78 | 4 (2 flagged) | 1 (the same) |
| 18S | 76 / 78 | 1 (flagged) | 32 (broken dermis) |

The contact rule was calibrated on this slide, so expect somewhat worse results on others.

## Correcting the result (`slidereg edit-tissues`)

```bash
slidereg edit-tissues tissues.geojson --tiff morphology_2d/ch0000_dapi.ome.tif --split 003=2 069=2 --merge 010,011
```
```python
edit_tissues("tissues.geojson", "morphology.ome.tif", split={"003": 2, "069": 2}, merge=[("010", "011")])
```

- `--split ID=N`: the polygon holds N tissues. Touching pieces leave a notch in the outline at both ends of the contact;
  the cut joins two notches along the darkest way. Without notches the cheapest cut is used and the parts get
  `review: true`. No part is smaller than `--min-area-um2`.
- `--merge ID,ID,...`: one piece. Polygons that do not touch stay separate polygons with the same number.
- All numbers are those of the input file. The result goes to `<input>_edited.geojson` (or `--out`); the other outlines are
  unchanged, but all pieces are **numbered again** from top to bottom. `--keep-ids` keeps the numbers (parts: `003-1`,
  `003-2`), for example for polygons renamed in Xenium Explorer.
- Look at every cut. On the slide above (DAPI) both joined pairs were cut correctly, and of 24 groups of 2-3 neighbours
  that were merged and cut again, 22 came back with > 95% overlap and 2 with 93-95%. The method was developed on this slide.

## Limits

- Pieces that touch over a wide front without a dark line look like one piece in DAPI. They stay together.
- Unstained margins are outside the outline. Bright out-of-focus debris is outlined as tissue.
