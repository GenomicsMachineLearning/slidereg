# Quality control: is the alignment good enough?

Registration always produces *an* answer. This page is about how to tell whether it is a *good* one,
in micrometres, at the level that matters for you (usually: do cell nuclei coincide?).

## QC built into the current workflow

You get most of it without running anything extra:

| where | what it tells you |
|---|---|
| `register-nuclei` `nucleus_registration.json`, `nucleus_qc.parquet` | the B-spline on nuclei the fit never saw (H&E: blocked cross-fitting, a 10% permanent holdout): residual shift and nucleus-outline contrast per nucleus |
| `register-nuclei` `stage2/stage2.json` (CODEX also `stage1/stage2.json`) | the fine B-spline on interleaved held-out nuclei: all / good / bad tiles, Jacobian, the pre-registered verdict |
| `export-final` `qc/window_qc*.csv`, `figures/qc_*.png` | the window measurement below (`slidereg qc`) on the final tissue transform, overall and per sample, with one nucleus overlay per sample and cell outlines on the target |
| `export-final` `REPORT.html` | the per-cell decision (null control), shifted / reverted / flagged cells, area changes, transcripts outside their cell, contrast QC per sample, CODEX nuclear enrichment, the target checksum, ROI figures |
| export cell table | per cell: `qc_contrast_status`, `contrast_final`, `flag_*` columns, `n_tx_outside_final_mask` |

The **nucleus-outline contrast** is the common currency: the Xenium nucleus outline is moved through the transform onto
the target's nuclear channel (hematoxylin or CODEX DAPI), and (mean inside - mean in a 1.5-4 um ring) / local standard
deviation is computed. It is positive when the outline sits on a nucleus and drops when it is displaced. It is not used by
the fits, so it is an independent check. In the export, cells in the lowest 5% of the slide's contrast distribution are
marked `fail` (on the test slides that cut is near contrast 0: no nuclear signal under the outline).

The tools below measure the alignment directly in windows: use them to check any transform by eye or to compare settings.

## Why a quick look is not enough

A whole-slide picture is tiny compared with the tissue (a slide can be 20 mm across; a nucleus is
0.008 mm). A registration that is 100 µm wrong can still look fine in a whole-slide overlay. And a
single global number such as "correlation" can look high while individual cells are misplaced. So
check at **cell scale**: cut out small windows, look at them, and measure them.

## Tool 1: look: `slidereg overlay`

```bash
slidereg overlay --fixed FIXED --moving MOVING --transform OUT --out check.png
slidereg overlay ... --seed 5                       # another random tissue position
slidereg overlay ... --x-um 3000 --y-um 8000 --size-um 150    # a place you choose
```

Writes a PNG of a small window: fixed image in **green**, moving image (after applying the transform) in
**magenta**. Where both are bright the colours add up to **white**.

| what you see | meaning |
|---|---|
| white nuclei, only a thin coloured rim | aligned |
| each nucleus has a green twin offset from a magenta twin | an offset; it is as big as the gap between twins |
| unrelated bright shapes in the two colours | the registration failed (or the wrong channel is used) |
| one colour only | one image has no signal there (outside the tissue, or the window left an image) |

Look at several windows, in the middle of the tissue **and** near its edges and any tears or folds.

## Tool 2: measure: `slidereg qc`

```bash
slidereg qc --fixed FIXED --moving MOVING --transform OUT --n 800 --win-um 60
```

The program picks `n` random windows of tissue (60 µm wide by default). In each it takes both images
at full resolution, applies the transform to the moving one, and measures **how far the moving window
would still have to slide to match the fixed window**. That slide distance, in µm, is the
**remaining error** for that window. It prints a summary and saves every window to
`OUT/fine_qc.csv`.

| number | plain meaning | what is good |
|---|---|---|
| `median_um` | the typical remaining error | well below the size of a nucleus (~8 µm); under 1 µm is very good |
| `p90_um` | 90% of windows are better than this (shows the worse cases) | a small multiple of the median |
| `frac_gt1um`, `frac_gt2um` | fraction of windows off by more than 1 or 2 µm | a few percent at most |
| `median_ncc` | how similar the two windows look (1 = identical, 0 = unrelated) | high; low can also mean the two stains simply look different |
| mean of `dy_um`, `dx_um` (in the CSV) | **average direction** of the error | close to 0. A clear non-zero average means one consistent sideways offset |

Reading the CSV: each row is a window with its position (`x_um`, `y_um`, in the fixed image), the
remaining shift (`dy_um`, `dx_um`, and its length `shift_um`), `ncc` and `content` (how much there is
to see in the window; near 0 means empty). To find the worst places:

```python
import pandas as pd
df = pd.read_csv("run1/fine_qc.csv")
df[df.shift_um > 2][["x_um", "y_um", "shift_um"]]
```

Then look at those places with `slidereg overlay --x-um ... --y-um ...`. A few bad windows at tears,
folds or the tissue edge are normal; many bad windows spread everywhere are not.

### What to do about a problem

| symptom | what it means | what to try |
|---|---|---|
| a clear non-zero average `dx`, `dy` (e.g. 0.5 µm) | one consistent small offset | `slidereg refine ...` removes it (the affine step of `register-nuclei` already does) |
| error is large and everywhere | the registration failed | force the orientation, increase `affine.coarsest_um`; see [Quickstart troubleshooting](quickstart.md#troubleshooting) |
| error is small overall but large in some regions | local distortion the settings did not capture | add or tune a `BSpline` stage (see [Parameters](parameters.md)) |
| error is large only at the edges of the tissue | little structure to align on there | usually acceptable; exclude those regions |

## Windows without signal

`slidereg qc` measures the shift between the two images in many windows. A window is only meaningful if the images
**agree at the best shift** (`ncc`, the correlation, is at least about 0.3). In acellular stroma (collagen), at the edge of a
section, in a tear or in a fold the Xenium DAPI is blurry autofluorescence and the H&E has no nuclei, so the correlation is near 0
and the "shift" is noise, typically 20 to 40 µm (the limit of the search). Such windows make a sample look badly registered when it
is not. Always read the table together with `ncc`:

```python
import pandas as pd
q = pd.read_csv("results/fine_qc.csv")
good = q[q.ncc >= 0.3]                       # windows with signal
print(len(q) - len(good), "windows without signal;", (good.shift_um > 1).mean(), "of the others are over 1 um")
```

On six H&E slides 1 to 6% of the windows had no signal, and the samples that looked worst were acellular collagen whose
windows with nuclei were aligned. The quick way to tell is a picture (`slidereg overlay` at the window position). A
region that is flagged *and* shows displaced nuclei (for example a lifted section edge) is a real local defect.

## About the quick check that `register` prints

`register` also prints `coarse_qc`. It does the same measurement but on large patches (a few hundred µm)
of a down-sized copy of the images, so it is fast and good for catching total failures. It averages
over big areas, so it **can say everything is fine when individual cells are not**. Trust
`slidereg qc` and the overlays for cell-level decisions.

## Comparing two settings fairly

Compare on the **same windows**, not just the summary numbers. In Python:

```python
from slidereg.qc import run_fine_qc, fine_summary
a = run_fine_qc(result_a, fixed_path, moving_path, "DAPI", "DAPI", n=800, seed=0)   # same seed =
b = run_fine_qc(result_b, fixed_path, moving_path, "DAPI", "DAPI", n=800, seed=0)   # same windows
merged = a.merge(b, on=["x_um", "y_um"], suffixes=("_a", "_b"))
(merged.shift_um_b - merged.shift_um_a).describe()      # negative = b is better in that window
```

If you measured a correction on some windows (e.g. `refine`), check it on **different** windows (a
different `seed`); otherwise you are only checking that the correction fits the windows it was
measured on.

## Limits of this check

- It measures the remaining error in windows of about 60 µm: it can tell you whether the average
  position is right, but not whether distortion *within* a window is right.
- It compares the images you gave it (e.g. DAPI vs DAPI). If one image's channel is a poor match for
  the other, the numbers get noisy.
- On a different tissue, check the overlays too.
