# Installation

`slidereg` is a Python package. This page assumes you can open a terminal but have not necessarily
installed a Python package before.

## What you need

- **Python 3.10 or newer** (developed and tested with 3.12). Check: `python --version`.
- A few GB of free disk space, and enough memory for the images you register. Registration works on
  one reduced-resolution copy of each image (about 1 µm per pixel), so memory grows with slide size; if
  a job is killed for memory, request more. Later steps read small tiles or windows, never a whole slide.
- Internet access for the first install (the packages are downloaded).

Everything `slidereg` needs is installed automatically (`itk-elastix`, numpy, scipy, scikit-image,
tifffile, zarr, pandas, geopandas, shapely, pyarrow, SimpleITK, pyyaml). You do **not** need to install
elastix separately. The export needs the `final` extra (below); Xenium and CODEX files are read directly.

## Option A: pip with a virtual environment (recommended)

A *virtual environment* is a private folder of packages, so installing `slidereg` cannot disturb
anything else on your computer or cluster account.

```bash
git clone <this repository's URL> slidereg
cd slidereg
python -m venv .venv                 # create the private environment (once)
source .venv/bin/activate            # switch it on (every new terminal); Windows: .venv\Scripts\activate
pip install -e ".[final]"           # install slidereg with the export dependencies (-e = edit in place)
```

Check that it worked:

```bash
slidereg presets
```

You should see the two affine recipes (`dapi_affine`, `he_dapi_affine`). If the command is not found, make sure the environment is
switched on (`source .venv/bin/activate`) or run `python -m slidereg presets`.

## Option B: conda / mamba

```bash
mamba env create -f environment.yml    # creates an environment called "slidereg" and installs the package
mamba activate slidereg
slidereg presets
```

(`conda` works the same way if you do not have `mamba`.)

## The `final` extra

`slidereg export-final` writes SpatialData archives and traces polygons from label masks; it needs `spatialdata`,
`anndata`, `scanpy`, `h5py`, `rasterio` and `markdown` (for REPORT.html). Without the extra, `register-nuclei` still works.

## The `explorer` extra

`slidereg export-explorer` (an archive as a Xenium Explorer folder, [explorer.md](explorer.md)) writes the Explorer files
with `sopa`: `pip install -e ".[final,explorer]"`.

## Developers

```bash
pip install -e ".[dev,final,explorer]"
pytest -q
```

All tests should pass in a couple of minutes. They use small synthetic images and need no data. The tests that need the `final`
extra are skipped when it is not installed.

## Using a cluster (HPC / SLURM)

- **Request CPUs.** `slidereg` uses threads, and decides how many like this (first match wins):
  1. `--workers N` on the command line (or `workers=` / `slidereg.set_workers(N)` in Python),
  2. the environment variable `SLURM_CPUS_PER_TASK` (SLURM sets it when you ask for CPUs, e.g.
     `--cpus-per-task=12`),
  3. `PBS_CPUS` (also `PBS_NCPUS`, `NCPUS`, `PBS_NUM_PPN`) on PBS systems,
  4. otherwise the cores this process is allowed to run on (`os.sched_getaffinity`, which respects
     the CPU limits of a job or container; `os.cpu_count()` on systems without it).

  `os.cpu_count()` alone would be wrong on a shared node: it reports every core of the machine (512 on
  the test cluster, even inside a 12-CPU allocation), which makes ITK slow and wasteful. Even so, the
  best practice is to request CPUs from the scheduler or pass `--workers`. The startup log line
  `using N threads (...)` tells you what was chosen. The count controls both elastix's own
  threads and slidereg's thread pools (image tiles, QC windows, large point sets).
- **Slow network disks.** The first read of a region can be slow. The tool only reads the tiles it
  needs, so this is usually fine; for repeated work, copy the images to fast local/scratch storage.
- **Do not install into a shared environment** that other people or your other projects use; create
  a new one as above.

## If something goes wrong

| message | cause and fix |
|---|---|
| `slidereg: command not found` | the environment is not active. Run `source .venv/bin/activate` (or `mamba activate slidereg`), or use `python -m slidereg ...`. |
| `No matching distribution found for itk-elastix` | your Python is too old or unusual. Use Python 3.10–3.12. |
| `not a TIFF file: header=b'book'` | the path is a small alias/bookmark file, not the image. Use the real file. |
| `pixel size not found in the file; pass pixel_size_um=` | the image carries no pixel size (typical for H&E). Pass `--moving-px-um` (or `--fixed-px-um`) on the command line. |
| `channel 'DAPI' not found; available: [...]` | the message lists the real channel names; pass one with `--fixed-channel` / `--moving-channel`. |
| segmentation fault when setting threads | do not pass a thread count to elastix; use the environment variable described above. |
