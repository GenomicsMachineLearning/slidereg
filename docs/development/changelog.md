# Changes

## 0.4.0

What this means for existing scripts and results: [from version 0.3 to 0.4](migration.md).

**New**

- `register`: three or more images at once. Name the image that stays; everything else is brought onto it. The images can be of any kind, and none of
  them has to be a Xenium run. Images can be added later, and another image can become the fixed one, in the same folder.
- `export-final --registration`: the export for any image of a registration, with further images carried along (`--images`).
- `--xenium-stains`: the protein stains of a Xenium run on the target grid, and their intensity per cell. The protein values of gene and protein runs get their own
  table.
- `export-images`: registered images as OME-TIFF.
- `segment-nuclei`: outlines of all nuclei of an image, used when there is no Xenium run.
- `example-data`: a small made-up slide with a known answer.
- `qc-images`, `export-explorer` and `export-final` know the new channels and images.
- `slidereg --version`.
- New documentation, with guides, methods and complete references.

**Changed**

- The code is sorted into packages for registration, export, cell refinement, tissue pieces, checks and file formats. A test watches that they stay apart. The
  import paths of 0.3 still work.
- Nuclei near the border of an image are matched too. Version 0.3 left out up to 0.7 mm there, and the transform was off by a few µm in that strip.
- `register-nuclei --geojson` gives a CODEX image one affine per sample.
- The first alignment is compared with the density of nuclei. Where it does not fit, it is repeated from the position of the tissue, so images whose tissue is
  not in the middle register, and images that show only a part of the tissue.
- Every registration ends with a check of every image and a verdict; an alignment that failed is reported and not only written to a file.
- The areas that a slide scanner leaves out and fills with black no longer count as tissue or as stain.
- Every folder remembers what it was made from. Repeating a command goes on where it stopped. When an input has changed, only what depends on it is made again, or
  the command stops and says what differs. `register` and `export-final` never mix two results. `register-nuclei` uses finished steps of version 0.3 as they are, with a warning.
- `export-final` refuses a transform that belongs to other images, and says in the log and at the top of the report when the target does not show the nuclei of the run.
- A finished export can be given sample polygons, stains and further images later.
- `register-nuclei` prints the result of the fine B-spline for an H&E as well, as it did for CODEX.
- Mistakes in the input (names of channels and files, missing pixel sizes, missing packages, unknown settings) are reported before the work starts, in one line.
- `export-final` writes `REPORT.md` next to `REPORT.html`.
- Python 3.11, pandas 2.1 and tifffile 2025.5.21 are the oldest versions supported.

**Fixed**

- `export-final` stopped with a `KeyError` when no cell needed to be moved, and when cells lay outside the target.
- A file that was copied only in part was read without an error, with black in place of what was missing. It is refused now.
- `export-explorer` ignored a misspelt `--groupings` column and an annotation with the ids of another slide, and stopped at an archive without transcripts.
- Sample polygons in the wrong unit went unnoticed: every sample silently kept the alignment of the whole slide.
- Uncompressed TIFF files could not be read with zarr 3.5.
- A resolution of 72 dpi was taken as the pixel size, and an OME pixel size in nm as µm.
- Xenium runs with `dapi*.ome.tif` files could not be opened.
- An OME-TIFF with a channel without a name gave all later channels the name of their neighbour.
- Sample polygons whose name is stored only as `classification.name` had no name.
- One sample polygon without cells stopped the export at the end.
- H&E images with an alpha channel, and channels chosen by number, work everywhere.
- The smaller copies in an image file can lie a little beside the full image, by more than 1 µm in the H&E files of one scanner. slidereg measures this in twelve
  places and corrects it, but one place without a clear pattern was enough to leave the shift in, with a warning. Now up to a third of the places may be unclear. In a file with
  more than 30% black it was not measured at all.
- In a sample archive, images could lie one pixel beside the masks. Protein medians were wrong for images of floating-point numbers.
- Two runs with one `--cache-dir` could read each other's image when the files had the same name.
- `export-final` held both cell masks of a slide in memory while it assigned the transcripts: 60 GB for an H&E at 0.25 µm per pixel.
- `export-explorer` did not come to an end with the archive of a complete slide (1.2 million cells). It also writes the images several
  times faster, and says before it starts when the transcripts will need much memory.

## 0.3.0

- The first version in this repository: `register-nuclei` (an affine that finds the orientation, two B-splines, a check on nuclei that were left out),
  `export-final` with the cell refinement, `qc-images`.
- Later: `export-explorer`; `segment-tissues`, `edit-tissues` and `map-tissues`, which outline, correct and name the tissue pieces of a slide, and `--mapping`,
  which uses the names.
- The pixel size of the smaller copies of an image is taken from whole factors. Copies with a cut edge gave a wrong scale before. Registrations made without this
  fix can be off by up to 0.4 µm at the far end of the slide when the Xenium image is an odd number of pixels wide. Their own window check does not show it, because it used the same
  wrong scale; registering again removes it.
