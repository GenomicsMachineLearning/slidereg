# Running on a cluster

slidereg runs on ordinary compute nodes. It uses threads on one node, no GPU and no display.

## An example job

For Slurm:

```bash
#!/bin/bash
#SBATCH --job-name=slidereg
#SBATCH --cpus-per-task=12
#SBATCH --mem=128G
#SBATCH --time=12:00:00

source /scratch/me/slidereg/.venv/bin/activate

slidereg register --config slide1.yaml
slidereg export-final --registration reg --xenium-stains --out export --slide slide1
```

The [examples](https://github.com/YibiChen/slidereg/tree/master/examples) hold this as a file. It is worth looking at `reg/qc/all_images.png` before the
export, so for the first slides run the two commands as two jobs.

## Threads

`--workers N` sets the number of threads. Without it slidereg takes what the scheduler gave the job (`SLURM_CPUS_PER_TASK`, `PBS_NCPUS` and similar), otherwise all
cores it may use. Not every step can use all of them: with 10 threads, `export-final` kept 3 to 4 cores busy on average and `export-images` 7.

## How long it takes

Two complete slides, measured with 10 threads on a node that many jobs shared:

| | CODEX image fixed | H&E fixed |
|---|---|---|
| cells, transcripts | 1.23 million, 528 million | 0.88 million, 484 million |
| the fixed image | 24,960 x 48,240 pixels of 0.5 µm, 23 channels | 108,032 x 69,120 pixels of 0.25 µm |
| samples | 1 | 20, one archive each |
| `register` | 56 min | 1 h 12 min |
| `export-final --xenium-stains` | 2 h 7 min | 2 h 36 min |
| `export-explorer` | 1 h 5 min (6 threads) | |

`export-images` depends on the grid it writes to: the 23 CODEX channels on the pixels of the Xenium run (5.9 gigapixels of 0.2125 µm, a file of 73 GB) took 1 h 12 min and
18 GB of memory.

What is done is not done again. To make the other image of the first slide the fixed one took 71 seconds. [Without a Xenium run](without-xenium.md) `register` also has
to find the nuclei, which takes 10 to 15 minutes for a complete H&E.

## Memory

The most that the same runs needed at any time:

| | CODEX image fixed | H&E fixed |
|---|---|---|
| `register` | 39 GB | 17 GB |
| `export-final --xenium-stains` | 32 GB | 38 GB |
| `export-explorer` | 141 GB | |

`export-explorer` stands out because sopa, which writes the files for Xenium Explorer, holds all transcripts in memory: about 27 GB for every 100 million.
With `--no-transcripts`, or for the archive of one sample, it needs far less.

## Disk

| | CODEX image fixed | H&E fixed |
|---|---|---|
| output of `register` | 0.2 GB | 0.2 GB |
| the archive of the slide | 65 GB | 55 GB |
| the archives of the samples, together | | 55 GB |
| `work/` of the export | 48 GB | 59 GB |

- **`work/`** lets an export go on where it stopped. Delete it when the archives are there.
- **Temporary files**: archives are built in `$TMPDIR` and then copied. It needs room for the unpacked result and the packed one at the same time, about twice the
  size of the archive: 120 to 140 GB for these slides, most of it transcripts. Point it at a large disk: `export TMPDIR=/scratch/me/tmp`. A job that was stopped
  while it packed leaves a folder `slidereg_build_...` there; delete it.
- **An H&E without smaller copies** is read once by `register` and once by `export-final`, which keep its smaller copies (about 1.5 GB) in their output folders.
  Another place for those of `register`: `--cache-dir`.
- **Slow network storage**: copying the images to a local disk first can save time, as every step reads them.

## Interrupted jobs

Send the same job again. Each step keeps its result when it is complete, and is skipped the next time. This holds for `register`, `register-nuclei` and
`export-final`. If an input has changed since, `register` and `export-final` stop and say what to delete, or ask for a new folder; `register-nuclei` makes the steps
again that depend on it and replaces their results.

## Many slides

One settings file and one job per slide, for example as a job array:

```bash
#!/bin/bash
#SBATCH --array=1-6
#SBATCH --cpus-per-task=12
#SBATCH --mem=128G
#SBATCH --time=12:00:00

source /scratch/me/slidereg/.venv/bin/activate
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" slides.txt)          # one name per line

slidereg register --config "$NAME.yaml" --out "$NAME/reg"
slidereg export-final --registration "$NAME/reg" --out "$NAME/export" --slide "$NAME"
```

To see all verdicts at once:

```python
from pathlib import Path
import slidereg

for folder in sorted(Path(".").glob("*/reg")):
    for image, qc in slidereg.load_registration(folder).qc.items():
        print(folder.parent, image, qc["verdict"], qc["median_um"], qc["p90_um"])
```
