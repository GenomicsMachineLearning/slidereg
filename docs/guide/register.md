# Register any number of images

`slidereg register` takes all images of one tissue section and the name of the one that stays. That is all it needs.

```bash
slidereg register \
    --image xenium=/data/run1 he=/data/he.tif codex=/data/scan.qptiff \
    --px-um he=0.25 \
    --fixed he \
    --out reg
```

- `--image NAME=PATH`: as many as you like, two or more. The names are yours; they become file names and column names, so keep
  them short (`he`, `codex`, `ihc_cd8`): letters, digits, `_`, `.` and `-`. Call only the Xenium run `xenium`.
- `--fixed NAME`: the image that stays as it is. All others are moved onto it.
- `--px-um NAME=UM`: the pixel size of an image whose file does not state it. Most H&E files do not.
- `--out`: a folder of its own for the results, or one from an earlier run to go on in.

What each image can be, and how its nuclear channel is found: [inputs](inputs.md).

## With a settings file

The same in a YAML file, which is easier to keep with the project:

```yaml
# slide1.yaml       (paths count from the folder of this file)
images:
  xenium: /data/run1
  he: {path: /data/he.tif, px_um: 0.25}
  codex: {path: /data/scan.qptiff, channel: DAPI-01}
fixed: he
out: reg
samples: samples.geojson
```

```bash
slidereg register --config slide1.yaml
```

Options on the command line win over the file. Every key: [settings file](../reference/config.md).

## Which image should be fixed?

The one you want to look at and work in. The result is equally accurate whichever you choose, because the images are matched in the same
way behind the scenes ([the hub](../getting-started/concepts.md#the-hub)).

| fixed | a good choice when |
|---|---|
| H&E | a pathologist annotated it, or it is the image you show. It is never resampled, so it stays sharp. |
| Xenium run | you go on in Xenium tools; transcripts and cells stay where they are |
| CODEX | the protein image is the main one, with the Xenium genes added |

You can change your mind later. Name another image, and nothing else:

```bash
slidereg register --fixed codex --out reg
```

The matched pairs are used again; only the transforms between the images and the check are new. For a slide of 1.2 million cells that
took 71 seconds.

## Go on in the same folder

The folder remembers its images, so a later run names only what is new. `--fixed` and `--out` are always given.

| you want to | do this |
|---|---|
| go on after an interruption | repeat the command; finished steps are kept |
| add an image | `slidereg register --image ihc=/data/cd8.tif --px-um ihc=0.25 --fixed he --out reg` |
| tell where a file is now | name the image once with its new path and, as the first time, its pixel size and channel; it is recognised by its content |
| register one image again | delete `reg/pairs/<name>`, then name the image again, with its pixel size and settings |
| take an image out | delete `reg/pairs/<name>` and run without naming it |

Results are never mixed. When an image that is finished is given with another file, channel, setting or other sample polygons, the
command stops and says what differs.

## When an image shows only a part of the tissue

That is fine, also for the fixed image. The part that both images show is registered; the log says how much of the
tissue lies outside, for a moved image also `tissue_outside` in `registration.json`. As a test, a real H&E and a real CODEX image (2 x 2 mm of tissue) were cut
to a third and to a half and registered to the complete Xenium run again: 99% of the cells came out within 0.13 µm of where the complete
image had put them.

## What comes out

```text
reg/
  registration.json          the images, the fixed one, the transforms, the check: input of the export commands
  qc/all_images.png          the same windows in every image: look at this first
  qc/window_map.png          where on the tissue the images fit
  qc/windows_<name>.csv      the shift that is left in 800 or more windows
  transforms/<name>/         the transform fixed -> <name>
  pairs/<name>/              everything about matching <name> to the hub, step by step
  nuclei/                    outlines of the nuclei, when no Xenium run brings them
  samples.geojson            the sample polygons with their names, when there are any
```

## Is it good?

Every image gets a verdict, printed at the end and stored in `registration.json` ([all its numbers](../reference/output-files.md#the-check-in-registrationjson)). It comes from random windows of 60 µm, evenly spread over the area that
has nuclei (8 per mm², at least 800 if there are enough nuclei), in which the moved image is compared with the fixed one. A window is *in place* when both images show
the same nuclei in it, at most 2 µm apart:

| verdict | meaning | what to do |
|---|---|---|
| `good` | At least 90% of the windows are in place, everywhere on the tissue; the median shift that is left is below 0.5 µm and 90% are below 1.5 µm. | look at one picture, go on |
| `check` | in between, or one area of about 1 mm² does not fit. The log and `look_at_um` in `registration.json` say where. | look at `qc/window_map.png` and at that place |
| `failed` | Fewer than 20% of the windows show the same nuclei, or the median is above 3 µm. | [what to do](troubleshooting.md#the-verdict-is-failed) |

A `check` is not always an error: tissue that came off the glass or has hardly any nuclei cannot be compared either.

Then open `qc/all_images.png`. Each row is one place on the slide, each column one image; the outlines are the same nuclei in
every column.

![windows of a registered slide](../figures/registered_he.jpg)

*Two windows of a real slide (a 2 x 2 mm part of it), H&E fixed. The outlines come from the Xenium run; they sit on the nuclei in both images.*

## Then

- Cells, transcripts, protein and images on the grid of the fixed image: [`export-final`](export.md).
- Only the images: [`export-images`](images.md).
- Your own points or polygons: [in Python](python.md).

## In Python

```python
from slidereg import register_images

reg = register_images({"xenium": "/data/run1", "he": dict(path="/data/he.tif", px_um=0.25), "codex": "/data/scan.qptiff"},
                      fixed="he", out_dir="reg")
reg.qc["codex"]["verdict"]                  # 'good'
t = reg.transform("he", "codex")            # um in the H&E -> um in the CODEX image, for any two images
x, y = t.to_moving_um([1000.0], [2000.0])
```

## How it works

Internally each image is matched to the *hub* with the recipe that fits the two stains, `register-nuclei`
([one pair of images](register-pair.md)). Transforms between other images are composed from these. The method step by step:
[registration](../methods/registration.md).
