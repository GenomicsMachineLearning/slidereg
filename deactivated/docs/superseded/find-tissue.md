> **Deprecated.** This page describes a feature or workflow that is no longer part of the current pipeline; the code still runs but warns. Use hand-drawn sample polygons (export-final --samples-geojson) instead. Kept for reference.

# Finding the tissue samples automatically (`find-tissue`)

> **Experimental.** `find-tissue` and `split-tissue` are a first version. The defaults were chosen on a few slides, the
> sample count is right on only some of them (see "How well does it work?"), and the options may change. Check the
> `--plot` picture every time, and use hand-drawn polygons (for example `SampleCoordinates.geojson`) when you have them.
> The functions log a warning once per run to say so.

`slidereg register-samples` needs one polygon per tissue sample. If you do not have them (nobody drew
`SampleCoordinates.geojson`), `slidereg find-tissue` draws them from the **DAPI image** of the Xenium run:

```bash
slidereg find-tissue --image $XENIUM_DIR --out samples.geojson --plot samples.png --expect 8
slidereg register-samples --fixed $XENIUM_DIR --moving he.tif --moving-px-um 0.25 --geojson samples.geojson ...
```

The GeoJSON is written in Xenium pixels (`--out-px-um 0.2125`), which is what `register-samples` expects by
default. Always **look at `--plot`** (numbered polygons on the DAPI) before you use the result.
It takes about a minute for a whole slide.

## How it works

Every length below is in µm, so the settings do not depend on the image resolution.

1. **Read the DAPI channel at about 4 µm per pixel** (mean of finer pixels, so sparse nuclei average out) and
   smooth it (`--smooth-um 8`).
2. **Find the background threshold from the intensity histogram.** On a log scale the pixel intensities of a slide have
   roughly three populations: *background* (glass: dark), *tissue* (dim, diffuse DAPI signal) and *nuclei* (bright).
   The threshold is the lowest point (the valley) between the first peak and the next one. Two close bumps with no
   clear valley between them count as one population (the gaps between sections often have two). With only one
   peak it falls back to Otsu's threshold. `--threshold` overrides it. `--valley first` instead takes the lowest point right after the dark mass at the very start of
   the histogram; see "Which valley" below. The `--plot` figure shows the histogram, the
   peaks and the threshold.
3. **Cut at the threshold**, remove specks smaller than `--min-speck-um2` (20 000 µm², debris and dust), and **fill
   the holes** (lumens, tears, empty spaces inside a section).
4. **Split samples that touch.**
   - *Thin bridge:* an opening with a disc of diameter `--bridge-um` (200 µm) removes anything narrower than that, so
     two samples joined by a thin strip become two pieces; a watershed then gives the strip back to the nearest piece.
   - *Dim seam:* two sections can lie edge to edge with a gap that is dim rather than dark, above the background
     threshold. The same split is therefore also tried on the brighter **core** of the tissue (threshold
     `--core-frac` = 0.6 of the way, on a log scale, from the background threshold to the tissue peak).
     A split made this way is kept only if the pixels along the border are clearly dimmer than the tissue
     on both sides (median border intensity below `--seam-ratio` = 0.65 times the dimmer piece's median);
     otherwise the cut was inside one section and is undone.
5. **Merge small pieces.** A piece smaller than the minimum sample size is joined to the piece it touches the most,
   or to the nearest one within `--merge-gap-um` (400 µm). A small piece with no neighbour that close is dropped
   as debris. The minimum is **adaptive** unless you set `--min-sample-um2` yourself: `--min-sample-frac` (0.2) times
   the median area of the clear samples (pieces of at least 5 × the floor), but never below `--min-sample-floor-um2`
   (0.2 mm²). So on a slide of 5 mm² samples the limit is 1 mm², on a slide of 25 mm² samples it is 5 mm², and a 0.5 mm²
   crescent between large samples is not removed by a fixed number.
6. **Outlines.** Each piece is closed over gaps up to `--merge-gap-um` (a sparse region inside a section does not
   leave a notch), holes are filled again and the outline is simplified (`--simplify-um` 10 µm) into a polygon.
   Pixels of another piece are never taken.

Polygons are numbered `tissue_1 ...` from left to right. Output properties: `name`, `area_mm2`.

## Settings to tune

| option | default | raise it when | lower it when |
|---|---|---|---|
| `--bridge-um` | 200 | two samples are still joined by a strip wider than this | a real sample is thin (narrower than this) and gets absorbed or split |
| `--seam-ratio` | 0.65 | touching samples are not split (the seam is only a little dimmer than the tissue) | one sample is cut in two at a dim fold |
| `--core-frac` | 0.6 | (higher: only the brightest tissue forms the cores) | `0` turns the dim-seam split off |
| `--min-sample-frac` | 0.2 | small fragments remain as extra polygons | a genuinely small sample is merged into its neighbour or dropped |
| `--min-sample-floor-um2` | 200 000 (0.2 mm²) | debris above the floor survives on a slide with small samples | small real samples disappear |
| `--min-sample-um2` | adaptive | (sets the minimum directly, replacing the two lines above) | |
| `--merge-gap-um` | 400 | one sample has several pieces separated by gaps | two samples closer than this get merged |
| `--min-speck-um2` | 20 000 | dust and debris survive | small real samples disappear |
| `--threshold` | from the histogram | the polygons are too large (halo, glow) | tissue edges are lost |
| `--smooth-um` | 8 | the mask is speckled | thin structures are lost |

`--expect N` only prints a warning if the count differs. It does not change the result.

## How well does it work?

Tested on two slides that were used to choose the defaults (so this is a check of robustness, not of
generalisation to a third kind of slide):

| slide | expected | found | notes |
|---|---|---|---|
| Xenium skin slide (20 sections; `SampleCoordinates.geojson` drawn by hand) | 20 | **20** | each hand-drawn polygon contains exactly one found polygon and no found polygon is outside them; two sections lying close together (a dim, narrow gap) are split by the dim-seam rule |
| CODEX primary breast cancer Xenium (8 sections, 2 columns × 4) | 8 | **8** | the threshold is 17 (histogram valley between the background and the nuclei peak); two sections of one column touch without a visible gap, and are split by the dim seam between them |

Five more slides (SNP melanoma Xenium runs 4 to 6) were run with the same defaults and compared with their hand-drawn
`SampleCoordinates.geojson` (these were not used to choose the defaults, apart from a fix to the peak detection
that run 4 slide 1 exposed, and the adaptive minimum size that run 6 slide 1 motivated). "Not matched" counts hand-drawn
polygons that do not contain exactly one found polygon:

| slide | hand-drawn | found | not matched |
|---|---|---|---|
| run 4, slide 1 (SLIDE) | 20 | 19 | 1 |
| run 4, slide 2 (SLIDE) | 13 | **13** | 0 |
| run 5, slide 1 (SLIDE) | not run: the DAPI file is empty (0 bytes) | | |
| run 5, slide 2 (SLIDE) | 21 | 20 | 2 |
| run 6, slide 1 (SLIDE) | 33 | **33** | 0 |
| run 6, slide 2 (SLIDE) | 24 | 22 | 7 |

Together with the two slides above, 4 of the 7 readable slides give the right count (skin 20/20, CODEX 8/8, run 4
slide 2 13/13, run 6 slide 1 33/33); run 4 slide 1 and run 5 slide 2 are one short, run 6 slide 2 two short. The remaining errors are **samples that touch** with no dim line between them (one polygon for
two samples), and a dim sample that falls under the threshold. Use `split-tissue` (below) for those.

**The minimum size matters.** With the adaptive default (floor 0.2 mm², fraction 0.2) the counts above result. The
earlier fixed 1 mm² limit removed the thin crescents on run 6 slide 1 (31 of 33), and a fraction of 0.3 removes real small
samples (18 of 20 on the skin slide, 15 of 21 on run 5 slide 2). Keep the fraction at 0.2 or below.

The hand-drawn polygons are looser than the tissue outline (they have margins), so the comparison is a count
and a containment check, not an overlap score.

**Sensitivity.** Number of samples found when one setting is changed and the others stay at their defaults
(expected: 20 and 8; measured before the adaptive minimum size was introduced, except the last row):

| change | skin (20) | CODEX (8) |
|---|---|---|
| defaults | 20 | 8 |
| `--seam-ratio` 0.5 / 0.8 | 20 / 20 | 7 / 10 |
| `--bridge-um` 100 / 400 | 20 / 20 | 8 / 8 |
| `--core-frac` 0.4 / 0.8 | 19 / 20 | 8 / 7 |
| `--smooth-um` 16 | 19 | 8 |
| `--merge-gap-um` 200 / 800 | 20 / 20 | 8 / 8 |
| `--min-sample-frac` 0.1 / 0.3 (floor 0.2 mm²) | 20 / 18 | 9 / 8 |

The skin slide is stable. The CODEX count depends on the dim-seam rule (`--seam-ratio`, `--core-frac`): only
values around the defaults (0.6 to 0.7) give 8. On a new kind of slide, expect to check the plot and adjust
those two first.

### Which valley

The histogram starts with a large mass of dark pixels (intensity below about 0.7) and, on both test slides, a small
bump just above it (about 1 on the skin slide, 2 to 3 on CODEX). `--valley first` puts the threshold in the
valley right next to the dark mass (0.6 on the skin slide, 0.64 on CODEX); the default puts it in the
valley after the bump (1.6 and 17). Measured on the two slides:

| `--valley` | threshold skin / CODEX | samples found skin (20) / CODEX (8) |
|---|---|---|
| `tissue` (default) | 1.6 / 17 | 20 / 8 |
| `first` | 0.6 / 0.64 | 19 / 5 |

On CODEX the bump at 2 to 3 is the dim glow of the gaps between sections, and `first` counts it as tissue: the
polygons then include the gaps and neighbouring samples are joined into 5 polygons. Use `first` if your gaps are
truly dark.

## Revising the result: `split-tissue`

When one polygon is really two or three samples, split just that polygon instead of re-tuning the whole slide:

```bash
slidereg split-tissue --image $XENIUM_DIR --geojson samples.geojson --split tissue_5=2 tissue_9=3 \
                      --out samples_fixed.geojson --plot samples_fixed.png
```

`--split NAME=N` splits the sample `NAME` (as in the GeoJSON, or its 1-based position in the file) into `N` samples.
The splits are applied in order. The new pieces are named `NAME_1, NAME_2 ...` from left to right; every other polygon is
unchanged. The part is segmented again with the same principle as `find-tissue`, applied to that part only:

1. the threshold comes from the histogram around that sample (and, as a second candidate, the slide's threshold);
2. the split settings are tried in order of increasing force: the current `bridge_um`, `seam_ratio`, `core_frac` first,
   then a wider bridge (300, 500, 800, 1200, 2000 µm) and a higher seam ratio / brighter core (0.8 / 0.8, then 0.95 / 0.9);
   the first setting that gives exactly `N` pieces wins (pieces under `--min-piece-frac` = 20% of the expected size, area / N,
   are merged away);
3. if the unforced rule already gives more than `N` pieces, the smallest are merged into their neighbours until `N` are left;
4. if no setting separates it (no visible seam or bridge), the sample is cut into `N` compact parts by k-means of the pixel
   positions: straight cuts, roughly equal sizes. The command prints which method was used (`split`, `split+merged` or
   `kmeans`). Treat `kmeans` as a guess and check the plot, or draw the cut yourself.

```python
polys, diag = sr.find_tissue(xenium_dir)
polys, info = sr.split_sample(polys, "tissue_5", 2, diag, names=[f"tissue_{i+1}" for i in range(len(polys))])
info["method"], info["names"], info["areas_mm2"]
```

`image` can be the Xenium dir, a 2D array (with `pixel_size_um=`) or the `diag` from `find_tissue` (reuses its smoothed
image: no re-reading). Tested on real slides: CODEX with the seam rule weakened (7 samples) and `split_sample(.., 1, 2)`
recovers the 8th sample (the two pieces overlap 83% and 87% with the default segmentation); on run 5 slide 2 it separates
the two samples joined at the bottom; on run 6 slide 2 splitting three joined samples into 3 separates the long bottom
sample correctly but puts the cut between the two upper ones about 1 mm from the true boundary (they are joined by a dim,
stitched region).

### Known limits

- **Sections that touch with no dimmer line between them cannot be separated from DAPI alone.** The CODEX pair above
  is separated by a seam only about 30% dimmer than the tissue (the seam also follows a tile boundary); the split line
  there is somewhat jagged. Check the plot and, if needed, draw that boundary yourself.
- Tissue regions with few nuclei (fat, cystic spaces) can fall below the threshold and be left out of the
  outline, apart from gaps smaller than `--merge-gap-um`.
- The polygons follow the DAPI signal, not the physical edge of the section, so they usually are a little tighter
  than hand-drawn ones. `register-samples` crops with a 300 µm margin and blends over 150 µm, which
  absorbs that.
- Fluorescent debris, bubbles and scan-edge artefacts that are larger than `--min-sample-um2` become polygons.
  Delete them from the GeoJSON or raise `--min-sample-um2`.

## Python

```python
import slidereg as sr
from slidereg.tissue import plot_tissue
polys, diag = sr.find_tissue(xenium_dir, expect=8)       # shapely polygons in um, sorted left to right
sr.polygons_to_geojson(polys, "samples.geojson", px_um=0.2125)
plot_tissue(polys, diag, "samples.png")
diag["threshold"], diag["peaks"], diag["n_merged"], diag["areas_mm2"]
```

`find_tissue(image, kind=None, channel=0, expect=None, **settings)` also accepts a 2D array together with
`pixel_size_um=`. The settings have the same names as the options, with underscores (`bridge_um`, `seam_ratio`, ...);
`slidereg.tissue.DEFAULTS` lists the defaults.
