# Troubleshooting

Find the message or the symptom, then what to do. Every command prints what it is doing. An error in the input is one line; `slidereg -v COMMAND ...` prints
more, with the full traceback of an error.

## The verdict is `failed`

The fixed and the moved image hardly show the same nuclei in the same place. Open `reg/qc/all_images.png` and go through this list:

1. **Is it the same section?** Neighbouring ("serial") sections contain different cells, so their nuclei can never fit.
2. **Is the pixel size right?** An H&E without one needs `--px-um`. 0.25 is usual for 40x, 0.5 for 20x, but scanners differ. If the outlines
   fit in one corner and drift away from it, the pixel size is wrong.
3. **Is it the right channel?** The log says which channel and which recipe each image gets (`registering codex (DAPI) to xenium (DAPI) with the codex recipe`).
   `--channel codex=DAPI-01` names the nuclear stain when the wrong one was found.
4. **Is an H&E in colour?** A bright-field image that was stored in greyscale is taken for fluorescence, where nuclei are bright. Export it in colour.
5. **Several samples on the slide?** If one of them moved separately, give polygons ([samples](samples.md)).

Then delete `reg/pairs/<name>` and register that image again with the corrected setting. The other images of the folder stay as they are.

**When every image is called `failed` and the fixed one is not the Xenium run, the fixed one is the likely cause**, because all are compared with it. Delete `reg/pairs/<fixed image>` then and
give the fixed image again with the right pixel size or channel. Without any Xenium run the nuclei come from the fixed image itself: register into a new output folder then.

## The verdict is `check`

Look at the place that the log names (`look_at_um` in `registration.json`) and at `qc/window_map.png`. When one area does not fit, tissue has often come off the
glass, folded or gone out of focus there; the rest of the slide is fine. When it is a separate piece of tissue, polygons help ([samples](samples.md)).
[How to judge it](qc.md).

## Messages of `register`

| message | what to do |
|---|---|
| `the file does not tell its pixel size` | add `--px-um NAME=0.25` (for `register-nuclei`: `--moving-px-um 0.25`, for `export-final`: `--target-px-um 0.25`) |
| `cannot infer the image kind from the name` | add `--kind NAME=xenium`, `qptiff` or `tiff` |
| `a folder without experiment.xenium is no Xenium run` | give the folder that the instrument wrote, not one inside or above it |
| `no channel is named like a nuclear stain`, `channel ... not found` | add `--channel NAME=CHANNEL` with one of the listed names |
| `... is incomplete` | the file ends before its images do: a copy that broke off. Copy it again. In a Xenium run every file of `morphology_focus/` is checked. |
| `unsupported TIFF axes` | the image has more than channels, height and width, for example several z planes: save one plane per channel as an OME-TIFF. A colour image must not be stored as three separate planes. |
| `too big to load` | a large image without smaller copies in the file. For an H&E add `--cache-dir FOLDER`, and slidereg makes them. Save a fluorescence image as an OME-TIFF with a pyramid. |
| `is in use for something else` | `--out` holds a folder `nuclei/`, `qc/` or `transforms/` that `register` did not write, or it is the Xenium run. Give a folder of its own, so that nothing of yours is replaced. |
| `states a pixel size of ... um, but ... um was given and is used` | a warning: `--px-um` and the file do not agree. Leave out `--px-um`, unless you know that the file is wrong. |
| `no nucleus lies in any of the sample polygons` | the polygons were drawn on another image, or their unit is not a pixel (`in_px_um` in the settings file, 1.0 for micrometres) |
| `FALLBACK to global` | a note only: this sample fits better with the alignment of the whole slide than with one of its own. When it stands behind every sample, check the polygons. |
| `are no nuclei` (`--nuclei`) | a label image needs a number of its own for every nucleus; a GeoJSON must be in full-resolution pixels of the image |
| `made with ...`, `made from another file`, `made with other sample polygons` | the image was registered in this folder with something else. Use a new folder, or delete `pairs/<name>` as the message says. |
| `cannot name an image here` | choose another name: letters, digits, `_`, `.` and `-`; not one that an export uses itself |
| `is read as fluorescence with that many channels` | an H&E must be an 8-bit colour image. Convert it; for real fluorescence it is a note only. |
| `the images do not fit yet ...; starting again from the position of the tissue` | a note only: the tissue is not in the middle of its image, and slidereg looks for it |
| `hardly any anchor offset is reliable`, `elastix found no alignment of the two images` | see [the verdict is failed](#the-verdict-is-failed) |
| `orientation ... wins by only ...` | two orientations looked similar. Look at the picture. |
| `no nucleus_boundaries.parquet` | the Xenium run came without nucleus outlines, or they were not copied. Give your own with `--nuclei`, or let `register` find the nuclei. `export-final` needs the file itself. |
| `holds a registration made with slidereg ...` (`register-nuclei`) | a warning: the finished steps in this folder come from version 0.3 and are used as they are. To register again, give a new folder. |
| `the DAPI file of morphology_focus is missing or empty; using the z maximum projection` | a note only: the DAPI is made from `morphology.ome.tif` |
| `are whole-number downsamples cropped at the edge` | a note only: the scanner software cut the smaller copies; slidereg uses the right pixel size ([why](../reference/conventions.md#pyramid-levels)) |
| `stated pixel size is off by ...` | the same |
| `grid shift measurements disagree`, `usable windows, grid shift not calibrated` | a smaller copy inside the file could not be compared with the full image. If it is shifted, the result is off by as much. For an H&E, leave the copies out: save the image as a TIFF of one resolution, and slidereg makes its own. |

## Messages of `export-final`

| message | what to do |
|---|---|
| `the registration of ... is not good` | the verdict of `register`. Look at its pictures before you use the export. |
| `the morphology image has no channel besides DAPI` | this run has no other stains. Leave out `--xenium-stains`. |
| `no Xenium stain named ...` | use one of the names in the message, with quotes if it has spaces |
| `already holds an export ...` | the folder was made from something else, as the message says: use a new output folder. Samples, stains and further images can be added. |
| `holds an unfinished export of slidereg 0.3` | what it was made from is not known: use a new output folder, or delete this one |
| `the transform in ... does not belong to ...` | the transform was made for another image, or `--target-px-um` (`qc-images`: `--moving-px-um`) is not the one of the registration |
| `no transform here` | name the folder of the last step, for example `reg/pairs/he/stage2`. The folder of `register` itself goes to `--registration`. |
| `the transform in ... was made with another file` | a warning: the image has the right size, but not the content of the one that was registered. If it is only a converted copy, go on. Transforms of version 0.3 do not name their files, so this warning cannot come for them. |
| `holds two transforms` | `--stage2` is the folder above: add `/stage2` |
| `windows show the same nuclei in the target` | a warning: the registration does not seem to fit this image. Look at `figures/qc_nuclei_by_sample.png` before you use the export. |
| `also holds ..., and its archives have to be made again, but work/ is gone` | name these images again, too (`--images`) |
| `no cell lies in any of the sample polygons` | the polygons belong to another image, or their unit is not a Xenium pixel (`--in-px-um`) |
| `no cell lies in the polygon of ...` | that sample gets no archive. Is the polygon in the right place? |
| `files are named after it, so it cannot be empty` | rename the sample: no `/ \ : * ? " < > \|` in its name |
| `not installed: ...` | run the command in the message |
| `... million transcripts: sopa keeps all of them in memory` (`export-explorer`) | ask for that much memory, leave the transcripts out (`--no-transcripts`), or export one sample at a time |
| `none of its cell ids is in the archive` (`export-explorer`) | the annotation belongs to another slide, or its ids have a prefix; the message shows one id of each |

`Per-cell shifts applied: False` in the report is not an error: cells stay as registered ([why](qc.md#single-cells-that-were-moved)).

## Messages about sample ids

| message | what to do |
|---|---|
| `rows marked 'check' are not verified` | compare them with the drawing and write your initials in the column `verified` |
| `no row for piece ...` | every piece needs a row; leave `sample_id` empty to leave the piece out |
| `was made on another version of ...` | the pieces were numbered again after the mapping was made. Run `map-tissues` on the new file. |
| `was saved by a spreadsheet that removed leading zeros` | the file went through Excel. Use a text editor on the original. |

## Out of memory, or very slow

- **Memory.** Use fewer threads (`--workers 6`); most steps hold one piece of the image per thread. Numbers for whole slides:
  [on a cluster](cluster.md#memory).
- **All cores are busy but little happens.** On a shared computer slidereg may see more cores than you may use. Set `--workers`.
  Under Slurm the number of the job is used.
- **An H&E without a pyramid** is read from start to end and stored in smaller versions (about 1.5 GB), once by `register` and once by `export-final`. Give several
  registrations the same `--cache-dir` to do that only once.
- **The temporary folder is full.** Archives are built and unpacked in `$TMPDIR`. Point it to a disk with space:
  `export TMPDIR=/scratch/me/tmp`. `slidereg unpack --clear` removes all unpacked archives. An export that was stopped while it packed leaves a folder
  `slidereg_build_...` there; delete it by hand.
- **Network drives** make many small reads slow. Copy the images to a local or scratch disk first.

## A run was interrupted

Repeat the same command. Finished steps are kept, in `register` per image and in `export-final` per step, and a file that was being written is made again. To start
again from zero, use a new output folder.

## Something else

Please open an [issue](https://github.com/YibiChen/slidereg/issues) with the command, the complete output, `slidereg --version`, and if
possible `registration.json` and `qc/all_images.png`. Check first that these contain no names of patients.
