# Without a Xenium run

Two or more images can be registered without a Xenium run, for example CODEX and H&E of the same section, or two rounds of
immunofluorescence. The command is the same:

```bash
slidereg register --image codex=/data/scan.qptiff he=/data/he.tif --px-um he=0.25 --fixed codex --out reg
slidereg export-images reg --out images
```

slidereg needs nuclei to match. A Xenium run brings them; otherwise they are segmented in the **fixed** image, with classical image
processing (blobs of nucleus size, then a watershed); nothing has to be trained or downloaded. They are used as landmarks only, and kept in `reg/nuclei`.

![segmented nuclei](../figures/segmented_nuclei.jpg)

*Nuclei found in an H&E (left) and in the DAPI of a CODEX image (right); real slides, 100 µm wide.*

## How good is it?

Two parts of real slides (2 x 2 mm) and a complete one were registered twice, once with the nuclei of the Xenium run on the whole slide and once from the
two images alone. The transforms differ by:

| | nuclei | median | 90% below | 99% below |
|---|---|---|---|---|
| Xenium DAPI and CODEX | 69,047 | 0.031 µm | 0.058 µm | 0.103 µm |
| Xenium DAPI and H&E | 25,395 | 0.073 µm | 0.222 µm | 0.464 µm |
| the same, a complete slide | 875,911 | 0.063 µm | 0.149 µm | 0.698 µm |

The second row leaves out the 300 µm next to the left border of the slide, where the older transform it is compared with is off ([details](../methods/validation.md#3-two-registrations-of-the-same-tissue)).

So the landmarks do not have to be a perfect segmentation. They are not meant as masks for analysis: compared with the nuclei of two
Xenium runs, F1 at half of the area in common was 0.7 in a tumour and 0.5 in dense lymphoid tissue, where touching nuclei are joined.

## Fluorescence first

**If one of the images is fluorescence, keep that one fixed in the first run.** Nuclei are found more reliably in a nuclear dye than in an H&E, where the fibres
of connective tissue take up some of the blue and can look like nuclei. Another image can be fixed afterwards, with the same `--out`.

If all you have is H&E, read the [verdict](qc.md) with this in mind. Two complete H&E slides, both with a registration known to be right, were checked with
nuclei found in the H&E alone:

| | nuclei found | windows that fit | verdict |
|---|---|---|---|
| slide 1 | 810,830 | 913 of 986 (93%) | `good` |
| slide 2, with more tissue that has few cells | 567,302 | 830 of 989 (84%) | `check` |

Of the windows with more than ten cells over 99% fit on both slides, of those with two cells or fewer about a third. So a `check` can come from tissue that has hardly any
nuclei. Look at `reg/qc/all_images.png` and at the place that the message names. Nuclei of your own, from a program trained on H&E, avoid this.

## Your own nuclei

Nuclei from another program can be used instead. `--nuclei` takes

- a **label image** as TIFF (Cellpose, StarDist): one number per nucleus, 0 for background, on the full-resolution pixels of the
  fixed image, or
- a **GeoJSON** with outlines and nothing else (QuPath: *File > Export objects as GeoJSON*, of the detections), in the same pixels, or
- a folder made by `slidereg segment-nuclei`.

```bash
slidereg register --image codex=scan.qptiff he=he.tif --px-um he=0.25 --fixed codex --nuclei nuclei.tif --out reg
```

To segment first and look at the result:

```bash
slidereg segment-nuclei scan.qptiff --out nuclei --figure nuclei.png
```

`--diameter-um` is the typical diameter of a nucleus in the section (default 5). A smaller value splits dense nuclei better, a larger
one keeps big nuclei in one piece. A folder with nuclei can also be given to `register-nuclei`.

## What is different

- `export-final` needs a Xenium run, because cells, transcripts and counts come from it. Without one the results are the registered
  images ([`export-images`](images.md)) and the transforms ([Python](python.md)).
- Sample polygons are drawn on the image whose nuclei are used: the one that was fixed in the first run.
- Another image can be fixed later, as always (`--fixed he` with the same `--out`). The nuclei stay those of the first one.
- The fixed image needs a channel with a nuclear stain or hematoxylin.

A Xenium run that came without `nucleus_boundaries.parquet` is registered in the same way: its nuclei are segmented in the DAPI, or taken from `--nuclei`. `export-final` cannot use such a run,
because it needs the nuclei that belong to the cells; get the missing file from the complete output of the instrument.
